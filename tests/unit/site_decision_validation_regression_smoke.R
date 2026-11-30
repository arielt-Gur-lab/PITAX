# Regression smoke for independent-validation customer positions (morph-v2.1).
# Uses packaged blinded trace/basecall CSVs (no sangerseqR required).
# Skips cleanly when the unpacked validation fixtures are absent.

get_this_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg)) return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE)))
  frames <- sys.frames()
  if (length(frames)) {
    for (i in rev(seq_along(frames))) {
      ofile <- frames[[i]]$ofile
      if (!is.null(ofile) && nzchar(ofile)) return(dirname(normalizePath(ofile, mustWork = TRUE)))
    }
  }
  normalizePath(getwd(), mustWork = TRUE)
}

test_dir <- get_this_script_dir()
app_dir <- normalizePath(file.path(test_dir, "..", ".."), mustWork = TRUE)
fixture_root <- file.path(
  app_dir, "tests", "validation", "output",
  "PITAX_independent_validation_unpacked", "01_blinded_evidence"
)
if (!dir.exists(fixture_root)) {
  cat("site_decision_validation_regression_smoke: SKIP (unpacked validation fixtures missing).\n")
  quit(save = "no", status = 0)
}

source(file.path(app_dir, "R", "domain", "sanger", "sequence_tools.R"), local = TRUE)
source(file.path(app_dir, "R", "domain", "sanger", "site_decision.R"), local = TRUE)

params <- pitax_site_decision_settings(list(engine = "v2"))

load_result_from_csv <- function(sample) {
  bc <- utils::read.csv(
    file.path(fixture_root, "basecalls", paste0(sample, "_basecalls.csv")),
    stringsAsFactors = FALSE
  )
  tr <- utils::read.csv(
    file.path(fixture_root, "trace_csv", paste0(sample, "_channels.csv")),
    stringsAsFactors = FALSE
  )
  trim_info <- file.path(fixture_root, "basecalls", paste0(sample, "_trim_and_quality.csv"))
  lo <- 1L; hi <- nrow(bc)
  if (file.exists(trim_info)) {
    ti <- utils::read.csv(trim_info, stringsAsFactors = FALSE)
    if ("Trim_start" %in% names(ti)) lo <- suppressWarnings(as.integer(ti$Trim_start[1]))
    if ("Trim_end" %in% names(ti)) hi <- suppressWarnings(as.integer(ti$Trim_end[1]))
  }
  if (!is.finite(lo)) lo <- 1L
  if (!is.finite(hi)) hi <- nrow(bc)
  raw_seq <- paste(as.character(bc$Original_basecall), collapse = "")
  peak_pos <- as.integer(bc$Peak_pos)
  q <- suppressWarnings(as.numeric(bc$Phred_PCON))
  signals <- as.matrix(tr[, c("A", "C", "G", "T"), drop = FALSE])
  list(
    raw_seq = raw_seq,
    seq = substr(raw_seq, lo, hi),
    peak_pos = peak_pos,
    channel_map = c(A = 1L, C = 2L, G = 3L, T = 4L),
    trace = signals,
    metrics = data.frame(
      called_signal = rep(NA_real_, nchar(raw_seq)),
      peak_ratio = rep(NA_real_, nchar(raw_seq))
    ),
    summary = data.frame(
      trim_start = lo, trim_end = hi, status = "OK",
      stringsAsFactors = FALSE
    ),
    ab1_evidence = list(detail = data.frame(Basecaller_quality = q)),
    curation = list(trim_start = lo, trim_end = hi),
    .pcon_values = q
  )
}

# Inject PCON via ab1 path used by pitax_extract_pcon_from_result when possible;
# fall back by attaching a helper attribute consumed only in this smoke.
decide_at <- function(result, position) {
  morph <- pitax_site_morphology_features(result, position, params)
  peak <- as.integer(result$peak_pos[position])
  raw_chars <- strsplit(sanitize_dna(result$raw_seq), "")[[1]]
  signals <- pitax_signals_matrix(result)
  signal <- pitax_trace_at_base(
    signals, peak, raw_chars[position], params$center_half_window, params$mismatch_ratio
  )
  q <- as.numeric(result$ab1_evidence$detail$Basecaller_quality)
  lo <- as.integer(result$curation$trim_start)[1]
  hi <- as.integer(result$curation$trim_end)[1]
  decision <- pitax_site_decision_v2(
    position, lo, hi, raw_chars, q, signal, morph, params,
    pcon_ok = TRUE, regional_noise = 0,
    read_quality_stratum = "moderate"
  )
  list(morph = morph, decision = decision)
}

expect_review <- function(sample, position, label) {
  path_bc <- file.path(fixture_root, "basecalls", paste0(sample, "_basecalls.csv"))
  if (!file.exists(path_bc)) {
    cat("SKIP missing fixture for ", sample, "\n", sep = "")
    return(invisible(NULL))
  }
  r <- load_result_from_csv(sample)
  ans <- decide_at(r, as.integer(position))
  if (!isTRUE(ans$decision$review) || !identical(ans$decision$state, "PENDING")) {
    stop(sprintf(
      "%s %s@%d expected PENDING/review; got state=%s rule=%s artifact=%s class=%s",
      label, sample, position, ans$decision$state, ans$decision$rule,
      ans$morph$artifact_class, ans$morph$primary_resolution_class
    ), call. = FALSE)
  }
  invisible(ans)
}

expect_retain <- function(sample, position, label) {
  path_bc <- file.path(fixture_root, "basecalls", paste0(sample, "_basecalls.csv"))
  if (!file.exists(path_bc)) {
    cat("SKIP missing fixture for ", sample, "\n", sep = "")
    return(invisible(NULL))
  }
  r <- load_result_from_csv(sample)
  ans <- decide_at(r, as.integer(position))
  if (isTRUE(ans$decision$review) || identical(ans$decision$state, "PENDING")) {
    stop(sprintf(
      "%s %s@%d expected retain; got state=%s rule=%s artifact=%s class=%s",
      label, sample, position, ans$decision$state, ans$decision$rule,
      ans$morph$artifact_class, ans$morph$primary_resolution_class
    ), call. = FALSE)
  }
  invisible(ans)
}

# 1) Genuine competition wrongly cleaned by FWHM gate in archived v3.11.0.
for (cs in list(
  list("265DMAA007_customer", 92L),
  list("265DMAA004_customer", 47L),
  list("265DMAA011_customer", 746L),
  list("265DMAA008_customer", 354L)
)) {
  ans <- expect_review(cs[[1]], cs[[2]], "competition")
  if (!is.null(ans)) {
    stopifnot(identical(ans$morph$artifact_class, "GENUINE_COMPETITION"))
    stopifnot(isTRUE(ans$morph$secondary_exists), isTRUE(ans$morph$secondary_aligned))
  }
}

# 2) Displacement retain vs review.
expect_retain("265DMAA007_customer", 30L, "clear-displaced")
expect_retain("265DMAA002_customer", 776L, "clear-displaced")
expect_review("265DMAA002_customer", 30L, "displaced-overlap-or-poor-sep")
expect_review("265DMAA010_customer", 30L, "poor-separation")
expect_review("265DMAA012_customer", 29L, "weak-or-displaced")

cat("site_decision_validation_regression_smoke: OK\n")
