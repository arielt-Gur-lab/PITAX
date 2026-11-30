# Site-decision diagnostics harness (Phase 0 / regression).
# Exports pending burden summaries BEFORE promoting morphology v2 defaults.
#
# Usage:
#   Rscript tests/validation/site_decision_diagnostics_harness.R [ab1_dir] [out_dir] [engine]
#
# env:
#   PITAX_SANGERQC_AB1_DIR  - folder of AB1 files (required unless arg1 given)
#   PITAX_SITE_DIAG_OUT     - output directory (default: tempdir()/pitax_site_diag)
#
# engine: v1 (default) or v2
#
# Without AB1s the harness exits 0 with SKIP.

args <- commandArgs(trailingOnly = TRUE)
ab1_dir <- if (length(args) >= 1L) args[[1]] else Sys.getenv("PITAX_SANGERQC_AB1_DIR", "")
out_dir <- if (length(args) >= 2L) args[[2]] else Sys.getenv("PITAX_SITE_DIAG_OUT", "")
engine <- if (length(args) >= 3L) args[[3]] else "v1"
if (!nzchar(out_dir)) out_dir <- file.path(tempdir(), "pitax_site_diag")

get_this_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg)) return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE)))
  normalizePath(getwd(), mustWork = TRUE)
}

test_dir <- get_this_script_dir()
app_dir <- normalizePath(file.path(test_dir, "..", ".."), mustWork = TRUE)

if (!nzchar(ab1_dir) || !dir.exists(ab1_dir)) {
  cat("site_decision_diagnostics_harness: SKIP (set PITAX_SANGERQC_AB1_DIR or pass ab1_dir).\n")
  quit(save = "no", status = 0)
}

if (!requireNamespace("sangerseqR", quietly = TRUE)) {
  cat("site_decision_diagnostics_harness: SKIP (sangerseqR not installed).\n")
  quit(save = "no", status = 0)
}
suppressPackageStartupMessages(library(sangerseqR))

source(file.path(app_dir, "R", "domain", "sanger", "ab1_evidence.R"), local = TRUE)
source(file.path(app_dir, "R", "domain", "sanger", "core_sanger.R"), local = TRUE)
source(file.path(app_dir, "R", "domain", "sanger", "sequence_tools.R"), local = TRUE)
source(file.path(app_dir, "R", "domain", "sanger", "site_decision.R"), local = TRUE)
source(file.path(app_dir, "R", "domain", "assay", "assay_profiles.R"), local = TRUE)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
engine <- as.character(engine)[1]
if (!engine %in% c("v1", "v2")) engine <- "v1"

ab1s <- list.files(ab1_dir, pattern = "\\.(ab1|AB1)$", full.names = TRUE)
if (!length(ab1s)) {
  cat("site_decision_diagnostics_harness: SKIP (no AB1 files in ", ab1_dir, ").\n", sep = "")
  quit(save = "no", status = 0)
}

base_settings <- assay_project_defaults_from_legacy_settings()
base_settings$target <- "ITS"
base_settings$forward_primer <- "F"
base_settings$reverse_primer <- "R"
base_settings$expected_amplicon_len <- 650L
base_settings$absolute_max_base_index <- 900L
base_settings$site_decision_engine <- engine
base_settings$engine <- engine

run_trim_method <- function(trim_method) {
  results <- list()
  failures <- character()
  for (path in ab1s) {
    nm <- tools::file_path_sans_ext(basename(path))
    settings <- base_settings
    settings$trim_method <- trim_method
    ans <- tryCatch(
      trim_one_ab1(path, nm, settings),
      error = function(e) e
    )
    if (inherits(ans, "error")) {
      failures <- c(failures, paste0(nm, ": ", conditionMessage(ans)))
      next
    }
    # Ensure engine applied even if trim path did not pass engine via settings keys.
    if (is.list(ans) && (is.null(ans$site_review_meta) || !isTRUE(ans$site_review_meta$frozen))) {
      ans <- pitax_apply_site_decisions(ans, settings = settings, params = list(engine = engine))
    } else if (is.list(ans) && !identical(as.character(ans$site_review_meta$engine)[1], engine)) {
      ans <- pitax_apply_site_decisions(ans, settings = settings, params = list(engine = engine))
    }
    results[[nm]] <- ans
  }
  list(results = results, failures = failures)
}

collapse_run <- run_trim_method("signal_collapse")
mott_run <- run_trim_method("modified_mott")

diag_collapse <- pitax_site_decision_diagnostics(collapse_run$results)
diag_mott <- pitax_site_decision_diagnostics(mott_run$results)

write_csv <- function(df, path) {
  utils::write.csv(df, path, row.names = FALSE)
}

write_csv(diag_collapse$per_sample, file.path(out_dir, paste0("per_sample_collapse_", engine, ".csv")))
write_csv(diag_collapse$by_rule, file.path(out_dir, paste0("by_rule_collapse_", engine, ".csv")))
write_csv(diag_collapse$pending_quality, file.path(out_dir, paste0("pending_quality_collapse_", engine, ".csv")))
write_csv(diag_collapse$positions, file.path(out_dir, paste0("positions_collapse_", engine, ".csv")))
write_csv(diag_collapse$clusters, file.path(out_dir, paste0("clusters_collapse_", engine, ".csv")))

write_csv(diag_mott$per_sample, file.path(out_dir, paste0("per_sample_mott_", engine, ".csv")))
write_csv(diag_mott$by_rule, file.path(out_dir, paste0("by_rule_mott_", engine, ".csv")))

safe_cols <- function(df, cols) {
  if (!is.data.frame(df) || !nrow(df)) {
    out <- as.data.frame(setNames(replicate(length(cols), logical(0), simplify = FALSE), cols),
                         stringsAsFactors = FALSE)
    return(out)
  }
  miss <- setdiff(cols, names(df))
  for (m in miss) df[[m]] <- NA
  df[, cols, drop = FALSE]
}
compare <- merge(
  safe_cols(diag_collapse$per_sample, c("Sample", "PENDING", "PENDING_initial", "Clusters")),
  safe_cols(diag_mott$per_sample, c("Sample", "PENDING", "PENDING_initial", "Clusters")),
  by = "Sample", all = TRUE, suffixes = c("_collapse", "_mott")
)
write_csv(compare, file.path(out_dir, paste0("compare_collapse_vs_mott_", engine, ".csv")))

cat("site_decision_diagnostics_harness: engine=", engine, "\n", sep = "")
cat("AB1s=", length(ab1s), " collapse_ok=", length(collapse_run$results),
    " mott_ok=", length(mott_run$results), "\n", sep = "")
fmt_num <- function(x) {
  x <- suppressWarnings(as.numeric(x)[1])
  if (!is.finite(x)) "NA" else as.character(round(x, 2))
}
cat("Collapse pending total=", diag_collapse$rollup$pending_total,
    " mean/read=", fmt_num(diag_collapse$rollup$pending_per_sample_mean),
    " median/read=", fmt_num(diag_collapse$rollup$pending_per_sample_median), "\n", sep = "")
cat("Mott pending total=", diag_mott$rollup$pending_total,
    " mean/read=", fmt_num(diag_mott$rollup$pending_per_sample_mean),
    " median/read=", fmt_num(diag_mott$rollup$pending_per_sample_median), "\n", sep = "")
if (length(collapse_run$failures)) {
  cat("Collapse failures:\n")
  cat(paste0(" - ", collapse_run$failures), sep = "\n")
}
if (length(mott_run$failures)) {
  cat("Mott failures (often expected without valid PCON):\n")
  cat(paste0(" - ", mott_run$failures), sep = "\n")
}
cat("Wrote CSVs under: ", normalizePath(out_dir, winslash = "/", mustWork = FALSE), "\n", sep = "")
cat("Default engine remains v1 until manual chromatogram validation passes.\n")
