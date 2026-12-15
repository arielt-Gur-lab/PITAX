# Build a blinded independent validation package for external review.
#
# Prefer an AB1 folder that was NOT used to tune morphology thresholds.
# Default independent source (if present):
#   .../ריצופים/FB_ITS- 22.6.26
#
# Usage:
#   Rscript tests/validation/build_independent_validation_package.R [ab1_dir] [out_zip]
#
# Does NOT tune thresholds. Runs frozen v1 and v2 engines for disclosure only
# inside 02_algorithm_decisions/. Blinded evidence lives in 01_blinded_evidence/.

args <- commandArgs(trailingOnly = TRUE)

get_this_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg)) return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE)))
  normalizePath(getwd(), mustWork = TRUE)
}

test_dir <- get_this_script_dir()
app_dir <- normalizePath(file.path(test_dir, "..", ".."), mustWork = TRUE)

default_indep <- file.path(
  "G:", ".shortcut-targets-by-id",
  "1dHDscKrgS7MdM3Jl6Mt4j0M0XZNlUcfr", "Gur_Team", "Ariel_Tetenboim",
  "5PITRIOT", "ריצופים", "FB_ITS- 22.6.26"
)
# Tuning set (must NOT be the primary source when the independent folder exists).
tuning_set <- file.path(
  "G:", ".shortcut-targets-by-id",
  "1dHDscKrgS7MdM3Jl6Mt4j0M0XZNlUcfr", "Gur_Team", "Ariel_Tetenboim",
  "5PITRIOT", "ריצופים", "15.11.26 -FB 314,308", "raw"
)

# Require an explicit path or env var. Do not auto-pick lab folders during
# run_tests.bat (those paths may exist on developer machines).
ab1_dir <- if (length(args) >= 1L) {
  args[[1]]
} else {
  env_dir <- Sys.getenv("PITAX_INDEPENDENT_AB1_DIR", "")
  if (nzchar(env_dir)) env_dir else ""
}
if (!nzchar(ab1_dir) && dir.exists(default_indep) &&
    identical(Sys.getenv("PITAX_ALLOW_DEFAULT_INDEP_AB1", ""), "1")) {
  ab1_dir <- default_indep
}
out_zip <- if (length(args) >= 2L) args[[2]] else {
  file.path(app_dir, "tests", "validation", "output",
            paste0("PITAX_v", trimws(readLines(file.path(app_dir, "VERSION.txt"), warn = FALSE)[1]),
                   "_independent_validation.zip"))
}

if (!nzchar(ab1_dir) || !dir.exists(ab1_dir)) {
  cat("build_independent_validation_package: SKIP (pass ab1_dir or set PITAX_INDEPENDENT_AB1_DIR).\n")
  quit(save = "no", status = 0)
}

if (!requireNamespace("sangerseqR", quietly = TRUE)) {
  cat("build_independent_validation_package: SKIP (sangerseqR not installed).\n")
  quit(save = "no", status = 0)
}
suppressPackageStartupMessages(library(sangerseqR))

source(file.path(app_dir, "R", "domain", "sanger", "ab1_evidence.R"), local = TRUE)
source(file.path(app_dir, "R", "domain", "sanger", "core_sanger.R"), local = TRUE)
source(file.path(app_dir, "R", "domain", "sanger", "sequence_tools.R"), local = TRUE)
source(file.path(app_dir, "R", "domain", "sanger", "site_decision.R"), local = TRUE)
source(file.path(app_dir, "R", "domain", "assay", "assay_profiles.R"), local = TRUE)

norm_path <- function(p) tryCatch(normalizePath(p, winslash = "/", mustWork = FALSE), error = function(e) p)
same_dir <- identical(tolower(norm_path(ab1_dir)), tolower(norm_path(tuning_set)))
if (isTRUE(same_dir)) {
  cat("WARNING: ab1_dir matches the morphology tuning set. Prefer an independent folder.\n")
}

version <- trimws(readLines(file.path(app_dir, "VERSION.txt"), warn = FALSE)[1])
work <- file.path(tempdir(), paste0("pitax_val_", format(Sys.time(), "%Y%m%d%H%M%S")))
blind <- file.path(work, "01_blinded_evidence")
algo <- file.path(work, "02_algorithm_decisions")
dir.create(file.path(blind, "ab1"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(blind, "trace_csv"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(blind, "basecalls"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(blind, "plots", "overview"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(blind, "plots", "local_windows"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(algo, "fasta"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(algo, "site_decisions"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(algo, "settings"), recursive = TRUE, showWarnings = FALSE)

ab1s <- list.files(ab1_dir, pattern = "\\.(ab1|AB1)$", full.names = TRUE, recursive = TRUE)
if (length(ab1s) < 5L) {
  cat("build_independent_validation_package: SKIP (need at least 5 AB1s, found ",
      length(ab1s), ").\n", sep = "")
  quit(save = "no", status = 0)
}

settings_base <- assay_project_defaults_from_legacy_settings()
settings_base$trim_method <- "signal_collapse"
settings_base$target <- "ITS"
settings_base$forward_primer <- "F"
settings_base$reverse_primer <- "R"
settings_base$expected_amplicon_len <- 650L
settings_base$absolute_max_base_index <- 900L

# First pass: trim with v2 to stratify and select ~15-20 reads.
cand <- list()
for (path in ab1s) {
  nm <- tools::file_path_sans_ext(basename(path))
  settings <- settings_base
  settings$site_decision_engine <- "v2"
  ans <- tryCatch(trim_one_ab1(path, nm, settings), error = function(e) e)
  if (inherits(ans, "error")) next
  if (isTRUE(pitax_is_failed_read(ans))) {
    cand[[length(cand) + 1L]] <- list(
      path = path, name = nm, result_v2 = ans, stratum = "failed",
      qm = list(quality_stratum = "failed", mean_q = NA_real_, retained_length = 0L)
    )
    next
  }
  qm <- pitax_read_quality_metrics(ans)
  cand[[length(cand) + 1L]] <- list(
    path = path, name = nm, result_v2 = ans, stratum = qm$quality_stratum, qm = qm
  )
}

pick_n <- function(items, n) {
  if (!length(items)) return(list())
  items[seq_len(min(n, length(items)))]
}

by_st <- split(cand, vapply(cand, function(x) x$stratum, character(1)))
selected <- c(
  pick_n(by_st$high, 8L),
  pick_n(by_st$moderate, 5L),
  pick_n(by_st$poor, 4L),
  pick_n(by_st$failed, 2L),
  pick_n(by_st$no_pcon, 2L)
)
# Unique by sample name (and path); dedupe within `extra` as well as against base.
uniq_append <- function(base, extra) {
  used_names <- if (length(base)) vapply(base, function(x) x$name, character(1)) else character()
  used_paths <- if (length(base)) {
    vapply(base, function(x) tolower(norm_path(x$path)), character(1))
  } else {
    character()
  }
  out <- base
  for (x in extra) {
    nm <- as.character(x$name)[1]
    pp <- tolower(norm_path(x$path))
    if (nm %in% used_names || pp %in% used_paths) next
    used_names <- c(used_names, nm)
    used_paths <- c(used_paths, pp)
    out[[length(out) + 1L]] <- x
  }
  out
}
selected <- uniq_append(list(), selected)
if (length(selected) < 15L) {
  selected <- uniq_append(selected, cand)
  if (length(selected) > 20L) selected <- selected[seq_len(20L)]
}
if (length(selected) > 20L) selected <- selected[seq_len(20L)]
# Final uniqueness guard for manifest / AB1 copy consistency.
selected <- uniq_append(list(), selected)
if (length(selected) < 10L) {
  cat("build_independent_validation_package: SKIP (could not select enough readable AB1s).\n")
  quit(save = "no", status = 0)
}

write_csv <- function(df, path) utils::write.csv(df, path, row.names = FALSE)

# Blinded chromatogram plot: NO review markers, rules, or PENDING labels.
plot_blind_overview <- function(result, outfile) {
  signals <- pitax_signals_matrix(result)
  if (is.null(signals) || !nrow(signals)) return(invisible(NULL))
  grDevices::png(outfile, width = 1400, height = 500, res = 120)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::matplot(seq_len(nrow(signals)), signals, type = "l", lty = 1, lwd = 1,
          col = c("#2ca02c", "#1f77b4", "#111111", "#d62728"),
          xlab = "Trace sample", ylab = "Signal",
          main = "Full trace (blinded; no algorithm decisions)")
  lo <- suppressWarnings(as.integer(result$curation$trim_start)[1])
  hi <- suppressWarnings(as.integer(result$curation$trim_end)[1])
  if (is.finite(lo) && is.finite(hi) && length(result$peak_pos) >= hi &&
      is.finite(result$peak_pos[lo]) && is.finite(result$peak_pos[hi])) {
    graphics::abline(v = result$peak_pos[lo], lty = 3, col = "grey50")
    graphics::abline(v = result$peak_pos[hi], lty = 3, col = "grey50")
  }
  graphics::legend("topright", legend = c("A", "C", "G", "T"),
         col = c("#2ca02c", "#1f77b4", "#111111", "#d62728"), lty = 1, bty = "n")
  invisible(NULL)
}

plot_blind_local <- function(result, position, outfile) {
  # Always use raw-signal matplot so plots never depend on review UI helpers
  # and never disclose PENDING/rules.
  signals <- pitax_signals_matrix(result)
  peak <- suppressWarnings(as.integer(result$peak_pos)[as.integer(position)[1]])
  if (is.null(signals) || !is.finite(peak)) return(invisible(NULL))
  grDevices::png(outfile, width = 900, height = 420, res = 120)
  on.exit(grDevices::dev.off(), add = TRUE)
  lo <- max(1L, peak - 40L)
  hi <- min(nrow(signals), peak + 40L)
  graphics::matplot(lo:hi, signals[lo:hi, , drop = FALSE], type = "l", lty = 1,
          col = c("#2ca02c", "#1f77b4", "#111111", "#d62728"),
          xlab = "Trace sample", ylab = "Signal",
          main = paste0("Local window @ base ", position, " (blinded)"))
  graphics::abline(v = peak, lty = 2)
  invisible(NULL)
}

manifest_rows <- list()
fasta_v1 <- character()
fasta_v2 <- character()
params_v2 <- pitax_site_decision_settings(list(engine = "v2"))
params_v1 <- pitax_site_decision_settings(list(engine = "v1"))

for (item in selected) {
  nm <- item$name
  path <- item$path
  # Copy AB1
  file.copy(path, file.path(blind, "ab1", basename(path)), overwrite = TRUE)

  # Ensure v2 result; build v1 on a fresh trim of same settings (same trim path).
  settings_v2 <- settings_base
  settings_v2$site_decision_engine <- "v2"
  r2 <- item$result_v2
  if (is.null(r2$site_review_meta) || !identical(as.character(r2$site_review_meta$engine)[1], "v2")) {
    r2 <- pitax_apply_site_decisions(r2, settings = settings_v2, params = list(engine = "v2"))
  }
  settings_v1 <- settings_base
  settings_v1$site_decision_engine <- "v1"
  r1 <- tryCatch(trim_one_ab1(path, nm, settings_v1), error = function(e) NULL)
  if (is.null(r1)) {
    r1 <- r2
    r1 <- pitax_apply_site_decisions(r1, settings = settings_v1, params = list(engine = "v1"))
  } else if (!identical(as.character(r1$site_review_meta$engine)[1], "v1")) {
    r1 <- pitax_apply_site_decisions(r1, settings = settings_v1, params = list(engine = "v1"))
  }

  signals <- pitax_signals_matrix(r2)
  if (!is.null(signals)) {
    write_csv(
      data.frame(trace_sample = seq_len(nrow(signals)), signals, check.names = FALSE),
      file.path(blind, "trace_csv", paste0(nm, "_channels.csv"))
    )
  }

  pcon <- pitax_extract_pcon_from_result(r2)
  n <- nchar(sanitize_dna(r2$raw_seq))
  basecalls <- data.frame(
    Position = seq_len(n),
    Original_basecall = strsplit(sanitize_dna(r2$raw_seq), "")[[1]],
    Peak_pos = if (length(r2$peak_pos) >= n) as.integer(r2$peak_pos[seq_len(n)]) else NA_integer_,
    Phred_PCON = if (isTRUE(pcon$ok)) as.numeric(pcon$values[seq_len(n)]) else NA_real_,
    stringsAsFactors = FALSE
  )
  write_csv(basecalls, file.path(blind, "basecalls", paste0(nm, "_basecalls.csv")))

  trim_info <- data.frame(
    Sample = nm,
    Trim_start = suppressWarnings(as.integer(r2$curation$trim_start)[1]),
    Trim_end = suppressWarnings(as.integer(r2$curation$trim_end)[1]),
    Status = if (is.data.frame(r2$summary) && "status" %in% names(r2$summary)) as.character(r2$summary$status[1]) else NA_character_,
    Mean_Q = item$qm$mean_q,
    Median_Q = item$qm$median_q,
    Q20_fraction = item$qm$q20_fraction,
    Q30_fraction = item$qm$q30_fraction,
    Quality_stratum = item$stratum,
    Retained_length = item$qm$retained_length,
    stringsAsFactors = FALSE
  )
  write_csv(trim_info, file.path(blind, "basecalls", paste0(nm, "_trim_and_quality.csv")))

  plot_blind_overview(r2, file.path(blind, "plots", "overview", paste0(nm, "_full.png")))
  # Local windows: evenly spaced positions in retained window (no PENDING disclosure).
  lo <- suppressWarnings(as.integer(r2$curation$trim_start)[1])
  hi <- suppressWarnings(as.integer(r2$curation$trim_end)[1])
  if (is.finite(lo) && is.finite(hi) && hi > lo) {
    targets <- unique(as.integer(round(seq(lo, hi, length.out = 5))))
    for (pos in targets) {
      plot_blind_local(r2, pos, file.path(
        blind, "plots", "local_windows", sprintf("%s_pos_%04d.png", nm, pos)
      ))
    }
  }

  # Algorithm disclosure (NOT blinded).
  if (is.data.frame(r1$site_review)) {
    write_csv(r1$site_review, file.path(algo, "site_decisions", paste0(nm, "_v1_site_review.csv")))
  }
  if (is.data.frame(r2$site_review)) {
    write_csv(r2$site_review, file.path(algo, "site_decisions", paste0(nm, "_v2_site_review.csv")))
  }
  seq1 <- if (!is.null(r1$seq)) as.character(r1$seq) else ""
  seq2 <- if (!is.null(r2$seq)) as.character(r2$seq) else ""
  fasta_v1 <- c(fasta_v1, paste0(">", nm, " engine=v1"), seq1)
  fasta_v2 <- c(fasta_v2, paste0(">", nm, " engine=v2"), seq2)

  manifest_rows[[length(manifest_rows) + 1L]] <- data.frame(
    Sample = nm,
    Source_AB1 = basename(path),
    Quality_stratum = item$stratum,
    Status = trim_info$Status,
    Mean_Q = trim_info$Mean_Q,
    Retained_length = trim_info$Retained_length,
    PENDING_v1 = if (is.data.frame(r1$site_review)) sum(r1$site_review$Review_state == "PENDING") else NA_integer_,
    PENDING_v2 = if (is.data.frame(r2$site_review)) sum(r2$site_review$Review_state == "PENDING") else NA_integer_,
    stringsAsFactors = FALSE
  )
}

writeLines(fasta_v1, file.path(algo, "fasta", "automated_v1.fasta"))
writeLines(fasta_v2, file.path(algo, "fasta", "automated_v2.fasta"))
manifest_df <- do.call(rbind, manifest_rows)
if (anyDuplicated(as.character(manifest_df$Sample)) ||
    anyDuplicated(as.character(manifest_df$Source_AB1))) {
  stop("read_manifest.csv would contain duplicate Sample/Source_AB1 rows", call. = FALSE)
}
write_csv(manifest_df, file.path(work, "read_manifest.csv"))

# Settings / version freeze — software_default_engine mirrors live settings().
software_default_engine <- as.character(pitax_site_decision_settings()$engine)[1]
if (!software_default_engine %in% c("sqc050", "v1", "v2")) software_default_engine <- "sqc050"
settings_txt <- c(
  paste0("PITAX_version=", version),
  paste0("built_at=", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste0("ab1_source=", norm_path(ab1_dir)),
  paste0("used_tuning_set=", isTRUE(same_dir)),
  "trim_method=signal_collapse",
  paste0("software_default_engine=", software_default_engine),
  "package_compare_engines=v1,v2",
  paste0("morphology_algorithm_version=", pitax_morphology_algorithm_version()),
  "NOTE=v2 is opt-in pending independent scientific validation; v3.11.0 remains archived.",
  "NOTE=Morphology numeric thresholds frozen; decision rules may carry morph-v2.x labels.",
  "NOTE=Scientific accuracy validation remains open (no sign-off claimed)."
)
writeLines(settings_txt, file.path(algo, "settings", "package_info.txt"))
utils::capture.output(str(params_v2), file = file.path(algo, "settings", "v2_frozen_thresholds.txt"))
utils::capture.output(str(params_v1), file = file.path(algo, "settings", "v1_legacy_thresholds.txt"))

readme <- c(
  paste0("# PITAX independent validation package (app v", version, ")"),
  "",
  "## Purpose",
  "Blinded external review of site-decision accuracy. Inspect original evidence first,",
  "record your base-level decisions, THEN open algorithm disclosures.",
  "",
  "## Folder layout",
  "- `01_blinded_evidence/` — AB1s, raw 4-channel traces, original basecalls/Phred,",
  "  peak coordinates, trim bounds, full and local chromatogram plots.",
  "  Plots intentionally omit algorithm PENDING/rules.",
  "- `02_algorithm_decisions/` — v1 and v2 automated FASTA, per-site decision tables,",
  "  frozen settings/thresholds. Open only after blinded review.",
  "- `read_manifest.csv` — selected reads and quality strata (PENDING counts are",
  "  algorithm outcomes; ignore until unblinded).",
  "",
  "## Reviewer workflow",
  "1. Open `01_blinded_evidence` only.",
  "2. For each read, inspect overview + local plots and basecall/Phred tables.",
  "3. Record RETAIN / MASK_N / REVIEW (and optional base) per position of interest.",
  "4. Only then compare to `02_algorithm_decisions/*_v2_site_review.csv`.",
  "",
  "## Reproduction",
  "```",
  "Rscript tests/validation/build_independent_validation_package.R <ab1_dir> <out.zip>",
  "```",
  "",
  "Do not retune thresholds against this package."
)
writeLines(readme, file.path(work, "README.md"))

# Human worksheet template (empty decisions)
ws <- data.frame(
  Sample = character(), Position = integer(), human_state = character(),
  human_base = character(), notes = character(), stringsAsFactors = FALSE
)
write_csv(ws, file.path(blind, "human_decision_worksheet_template.csv"))
writeLines(c(
  "human_state values: RETAIN | MASK_N | REVIEW",
  "Fill after inspecting blinded evidence; do not look at 02_algorithm_decisions first."
), file.path(blind, "WORKSHEET_README.txt"))

dir.create(dirname(out_zip), recursive = TRUE, showWarnings = FALSE)
if (file.exists(out_zip)) file.remove(out_zip)

# Persist package contents under output/ before zipping (Windows often lacks zip.exe).
persist_dir <- file.path(dirname(out_zip), "PITAX_independent_validation_unpacked")
if (dir.exists(persist_dir)) unlink(persist_dir, recursive = TRUE, force = TRUE)
dir.create(persist_dir, recursive = TRUE, showWarnings = FALSE)
ok_copy <- TRUE
for (f in list.files(work, recursive = TRUE, full.names = FALSE)) {
  src <- file.path(work, f)
  dst <- file.path(persist_dir, f)
  dir.create(dirname(dst), recursive = TRUE, showWarnings = FALSE)
  if (!file.copy(src, dst, overwrite = TRUE)) ok_copy <- FALSE
}

zip_ok <- FALSE
if (isTRUE(ok_copy)) {
  if (.Platform$OS.type == "windows") {
    ps <- sprintf(
      "Compress-Archive -Path '%s\\*' -DestinationPath '%s' -Force",
      gsub("/", "\\\\", persist_dir),
      gsub("/", "\\\\", out_zip)
    )
    zip_ok <- isTRUE(tryCatch({
      status <- system2("powershell", c("-NoProfile", "-Command", ps), stdout = TRUE, stderr = TRUE)
      file.exists(out_zip)
    }, error = function(e) FALSE))
  } else {
    old_wd <- getwd()
    setwd(persist_dir)
    zip_ok <- isTRUE(tryCatch({
      utils::zip(out_zip, files = list.files(persist_dir, recursive = TRUE), flags = "-r9X")
      file.exists(out_zip)
    }, error = function(e) FALSE))
    setwd(old_wd)
  }
}

cat("Selected reads: ", length(selected), "\n", sep = "")
cat("Source: ", norm_path(ab1_dir), "\n", sep = "")
cat("Tuning-set collision: ", isTRUE(same_dir), "\n", sep = "")
cat("Unpacked package: ", normalizePath(persist_dir, winslash = "/", mustWork = FALSE), "\n", sep = "")
if (isTRUE(zip_ok) && file.exists(out_zip)) {
  cat("Wrote ZIP: ", normalizePath(out_zip, winslash = "/", mustWork = FALSE), "\n", sep = "")
} else {
  cat("ZIP creation failed - use the unpacked folder above.\n")
}
