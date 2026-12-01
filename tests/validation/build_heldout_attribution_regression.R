# Rerun the prior held-out AB1 set as REGRESSION evidence only (not independent
# validation) after morph-v2.2 attribution fix.
#
# Uses the unpacked three-engine package blinded CSVs (no AB1 re-trim).
#
# Usage:
#   Rscript tests/validation/build_heldout_attribution_regression.R [fixture_root] [out_zip]

args <- commandArgs(trailingOnly = TRUE)
get_this_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg)) return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE)))
  normalizePath(getwd(), mustWork = TRUE)
}
test_dir <- get_this_script_dir()
app_dir <- normalizePath(file.path(test_dir, "..", ".."), mustWork = TRUE)

default_root <- file.path(
  app_dir, "tests", "validation", "output",
  "PITAX_final_independent_validation_3engine_unpacked", "01_blinded_evidence"
)
fixture_root <- if (length(args) >= 1L) args[[1]] else default_root
out_zip <- if (length(args) >= 2L) args[[2]] else {
  file.path(app_dir, "tests", "validation", "output",
            paste0("PITAX_v", trimws(readLines(file.path(app_dir, "VERSION.txt"), warn = FALSE)[1]),
                   "_heldout_attribution_regression.zip"))
}

if (!dir.exists(fixture_root)) {
  cat("build_heldout_attribution_regression: SKIP (fixture_root missing).\n")
  quit(save = "no", status = 0)
}

source(file.path(app_dir, "R", "domain", "sanger", "sequence_tools.R"), local = TRUE)
source(file.path(app_dir, "R", "domain", "sanger", "site_decision.R"), local = TRUE)

# Archived v2.0 / morph-v2.1 for comparison labels
load_tag_env <- function(tag) {
  env <- new.env(parent = globalenv())
  sys.source(file.path(app_dir, "R", "domain", "sanger", "sequence_tools.R"), envir = env)
  raw <- system2("git", c("-C", app_dir, "show", paste0(tag, ":R/domain/sanger/site_decision.R")),
                 stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(raw, "status")) && attr(raw, "status") != 0) {
    stop("git show ", tag, " site_decision.R failed", call. = FALSE)
  }
  tmp <- tempfile(fileext = ".R")
  writeLines(raw, tmp, useBytes = TRUE)
  sys.source(tmp, envir = env)
  unlink(tmp)
  env
}
env_v20 <- tryCatch(load_tag_env("v3.11.0"), error = function(e) NULL)
env_v21 <- tryCatch(load_tag_env("v3.11.1"), error = function(e) NULL)

version <- trimws(readLines(file.path(app_dir, "VERSION.txt"), warn = FALSE)[1])
work <- file.path(tempdir(), paste0("pitax_heldout_regr_", format(Sys.time(), "%Y%m%d%H%M%S")))
dir.create(file.path(work, "site_decisions"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(work, "summaries"), recursive = TRUE, showWarnings = FALSE)
write_csv <- function(df, path) utils::write.csv(df, path, row.names = FALSE, na = "")

load_result <- function(sample) {
  bc <- utils::read.csv(
    file.path(fixture_root, "basecalls", paste0(sample, "_basecalls.csv")),
    stringsAsFactors = FALSE
  )
  tr <- utils::read.csv(
    file.path(fixture_root, "trace_csv", paste0(sample, "_channels.csv")),
    stringsAsFactors = FALSE
  )
  ti_path <- file.path(fixture_root, "basecalls", paste0(sample, "_trim_and_quality.csv"))
  lo <- 1L; hi <- nrow(bc)
  if (file.exists(ti_path)) {
    ti <- utils::read.csv(ti_path, stringsAsFactors = FALSE)
    if ("Trim_start" %in% names(ti)) lo <- suppressWarnings(as.integer(ti$Trim_start[1]))
    if ("Trim_end" %in% names(ti)) hi <- suppressWarnings(as.integer(ti$Trim_end[1]))
  }
  if (!is.finite(lo)) lo <- 1L
  if (!is.finite(hi)) hi <- nrow(bc)
  raw_seq <- paste(as.character(bc$Original_basecall), collapse = "")
  q <- suppressWarnings(as.numeric(bc$Phred_PCON))
  list(
    raw_seq = raw_seq,
    seq = substr(raw_seq, lo, hi),
    peak_pos = as.integer(bc$Peak_pos),
    channel_map = c(A = 1L, C = 2L, G = 3L, T = 4L),
    trace = as.matrix(tr[, c("A", "C", "G", "T"), drop = FALSE]),
    metrics = data.frame(
      called_signal = rep(NA_real_, nchar(raw_seq)),
      peak_ratio = rep(NA_real_, nchar(raw_seq))
    ),
    summary = data.frame(trim_start = lo, trim_end = hi, status = "OK", stringsAsFactors = FALSE),
    ab1_evidence = list(detail = data.frame(Basecaller_quality = q)),
    curation = list(trim_start = lo, trim_end = hi),
    quality = q
  )
}

bc_files <- list.files(file.path(fixture_root, "basecalls"), pattern = "_basecalls\\.csv$",
                       full.names = FALSE)
samples <- sub("_basecalls\\.csv$", "", bc_files)
samples <- samples[!grepl("_trim_and_quality", samples)]

count_state <- function(sr, st) {
  if (!is.data.frame(sr) || !nrow(sr)) return(0L)
  as.integer(sum(as.character(sr$Review_state) == st, na.rm = TRUE))
}

summary_rows <- list()
results_v22 <- list()
for (nm in samples) {
  base <- tryCatch(load_result(nm), error = function(e) NULL)
  if (is.null(base)) next
  # Failed / empty trim windows
  lo <- as.integer(base$curation$trim_start)[1]
  hi <- as.integer(base$curation$trim_end)[1]
  if (!is.finite(lo) || !is.finite(hi) || hi < lo) {
    base$summary$status <- "FAILED_TRIMMING"
  }
  qm <- pitax_read_quality_metrics(base)
  r_v1 <- pitax_apply_site_decisions(base, params = list(engine = "v1"), commit_audit = TRUE)
  r_v22 <- pitax_apply_site_decisions(base, params = list(engine = "v2"), commit_audit = TRUE)
  results_v22[[nm]] <- r_v22
  r_v20 <- if (!is.null(env_v20)) {
    env_v20$pitax_apply_site_decisions(base, params = list(engine = "v2"), commit_audit = TRUE)
  } else NULL
  r_v21 <- if (!is.null(env_v21)) {
    env_v21$pitax_apply_site_decisions(base, params = list(engine = "v2"), commit_audit = TRUE)
  } else NULL

  write_csv(r_v1$site_review, file.path(work, "site_decisions", paste0(nm, "_v1_site_review.csv")))
  write_csv(r_v22$site_review, file.path(work, "site_decisions", paste0(nm, "_v2.2_site_review.csv")))
  if (!is.null(r_v20)) {
    write_csv(r_v20$site_review, file.path(work, "site_decisions", paste0(nm, "_v2.0_site_review.csv")))
  }
  if (!is.null(r_v21)) {
    write_csv(r_v21$site_review, file.path(work, "site_decisions", paste0(nm, "_v2.1_site_review.csv")))
  }

  summary_rows[[length(summary_rows) + 1L]] <- data.frame(
    Sample = nm,
    Quality_stratum = qm$quality_stratum,
    Mean_Q = qm$mean_q,
    Retained_length = qm$retained_length,
    PENDING_v1 = count_state(r_v1$site_review, "PENDING"),
    PENDING_v2.0 = if (!is.null(r_v20)) count_state(r_v20$site_review, "PENDING") else NA_integer_,
    PENDING_v2.1 = if (!is.null(r_v21)) count_state(r_v21$site_review, "PENDING") else NA_integer_,
    PENDING_v2.2 = count_state(r_v22$site_review, "PENDING"),
    AUTO_RESOLVED_v2.2 = count_state(r_v22$site_review, "AUTO_RESOLVED"),
    DISPLACED_NEIGHBOR_OVERLAP_v2.2 = if ("Primary_resolution_class" %in% names(r_v22$site_review)) {
      as.integer(sum(as.character(r_v22$site_review$Primary_resolution_class) ==
                       "DISPLACED_NEIGHBOR_OVERLAP" &
                       as.character(r_v22$site_review$Review_state) == "PENDING", na.rm = TRUE))
    } else NA_integer_,
    stringsAsFactors = FALSE
  )
}

sum_df <- do.call(rbind, summary_rows)
write_csv(sum_df, file.path(work, "summaries", "per_sample_pending_counts.csv"))

high <- sum_df[as.character(sum_df$Quality_stratum) == "high", , drop = FALSE]
rollup <- data.frame(
  package_role = "heldout_attribution_regression_NOT_independent",
  pitax_version = version,
  morph_version = pitax_morphology_algorithm_version(),
  software_default_engine = pitax_site_decision_settings()$engine,
  n_samples = nrow(sum_df),
  n_high = nrow(high),
  PENDING_v1_total = sum(sum_df$PENDING_v1, na.rm = TRUE),
  PENDING_v2.0_total = sum(sum_df$PENDING_v2.0, na.rm = TRUE),
  PENDING_v2.1_total = sum(sum_df$PENDING_v2.1, na.rm = TRUE),
  PENDING_v2.2_total = sum(sum_df$PENDING_v2.2, na.rm = TRUE),
  PENDING_v2.2_high_median = if (nrow(high)) stats::median(high$PENDING_v2.2) else NA_real_,
  DISPLACED_NEIGHBOR_PENDING_v2.2 = sum(sum_df$DISPLACED_NEIGHBOR_OVERLAP_v2.2, na.rm = TRUE),
  stringsAsFactors = FALSE
)
write_csv(rollup, file.path(work, "summaries", "rollup.csv"))

# Targeted attribution cases
cases <- data.frame(
  Sample = c(
    "2789MAA000_customer", "2789MAA000_customer", "2789MAA003_customer",
    "2789MAA004_customer", "2789MAA005_customer",
    "2789MAA014_customer", "2789MAA014_customer"
  ),
  Position = c(62L, 375L, 217L, 161L, 553L, 378L, 494L),
  Expected = c("retain", "retain", "retain", "retain", "retain", "review", "review"),
  stringsAsFactors = FALSE
)
case_rows <- list()
for (i in seq_len(nrow(cases))) {
  nm <- cases$Sample[i]
  pos <- cases$Position[i]
  r <- results_v22[[nm]]
  if (is.null(r) || !is.data.frame(r$site_review)) next
  row <- r$site_review[as.integer(r$site_review$Position) == pos, , drop = FALSE]
  if (!nrow(row)) next
  state <- as.character(row$Review_state[1])
  ok <- if (identical(cases$Expected[i], "retain")) {
    state %in% c("RETAINED", "AUTO_RESOLVED")
  } else {
    identical(state, "PENDING")
  }
  case_rows[[length(case_rows) + 1L]] <- data.frame(
    Sample = nm, Position = pos, Expected = cases$Expected[i],
    State = state, Rule = as.character(row$Rule[1]),
    Primary_resolution_class = as.character(row$Primary_resolution_class[1]),
    Pass = ok, stringsAsFactors = FALSE
  )
}
case_df <- do.call(rbind, case_rows)
write_csv(case_df, file.path(work, "summaries", "targeted_attribution_cases.csv"))
if (any(!case_df$Pass)) {
  stop("Targeted attribution regression cases failed:\n",
       paste(utils::capture.output(print(case_df[!case_df$Pass, , drop = FALSE])), collapse = "\n"),
       call. = FALSE)
}

writeLines(c(
  paste0("# Held-out attribution regression (PITAX v", version, ")"),
  "",
  "NOT independent validation evidence.",
  "Re-runs the prior held-out blinded CSVs under morph-v2.2.",
  paste0("Morph pack: ", pitax_morphology_algorithm_version()),
  paste0("Default engine: ", pitax_site_decision_settings()$engine),
  "",
  "See summaries/rollup.csv and targeted_attribution_cases.csv."
), file.path(work, "README.md"))

dir.create(dirname(out_zip), recursive = TRUE, showWarnings = FALSE)
if (file.exists(out_zip)) file.remove(out_zip)
persist_dir <- file.path(dirname(out_zip), "PITAX_heldout_attribution_regression_unpacked")
if (dir.exists(persist_dir)) unlink(persist_dir, recursive = TRUE, force = TRUE)
dir.create(persist_dir, recursive = TRUE, showWarnings = FALSE)
for (f in list.files(work, recursive = TRUE, full.names = FALSE)) {
  src <- file.path(work, f)
  dst <- file.path(persist_dir, f)
  dir.create(dirname(dst), recursive = TRUE, showWarnings = FALSE)
  file.copy(src, dst, overwrite = TRUE)
}
zip_ok <- FALSE
if (.Platform$OS.type == "windows") {
  ps <- sprintf(
    "Compress-Archive -Path '%s\\*' -DestinationPath '%s' -Force",
    gsub("/", "\\\\", persist_dir),
    gsub("/", "\\\\", out_zip)
  )
  zip_ok <- isTRUE(tryCatch({
    system2("powershell", c("-NoProfile", "-Command", ps), stdout = TRUE, stderr = TRUE)
    file.exists(out_zip)
  }, error = function(e) FALSE))
}

cat("Samples: ", nrow(sum_df), "\n", sep = "")
print(rollup)
cat("Targeted cases: ", sum(case_df$Pass), "/", nrow(case_df), "\n", sep = "")
cat("Unpacked: ", normalizePath(persist_dir, winslash = "/", mustWork = FALSE), "\n", sep = "")
if (isTRUE(zip_ok)) {
  cat("ZIP: ", normalizePath(out_zip, winslash = "/", mustWork = FALSE), "\n", sep = "")
}
