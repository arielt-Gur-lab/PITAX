# Site-decision diagnostics harness (quality-stratified validation).
# Global pending totals are NOT a standalone success metric: this dataset
# intentionally includes poor-quality reads with legitimate flags.
#
# Usage:
#   Rscript tests/validation/site_decision_diagnostics_harness.R [ab1_dir] [out_dir] [mode]
#
# mode:
#   compare  - run v1 and v2 (default; recommended)
#   v1 / v2  - single-engine export (legacy)
#
# env:
#   PITAX_SANGERQC_AB1_DIR
#   PITAX_SITE_DIAG_OUT
#
# Without AB1s the harness exits 0 with SKIP.

args <- commandArgs(trailingOnly = TRUE)
ab1_dir <- if (length(args) >= 1L) args[[1]] else Sys.getenv("PITAX_SANGERQC_AB1_DIR", "")
out_dir <- if (length(args) >= 2L) args[[2]] else Sys.getenv("PITAX_SITE_DIAG_OUT", "")
mode <- if (length(args) >= 3L) args[[3]] else "compare"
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
mode <- as.character(mode)[1]
if (!mode %in% c("compare", "v1", "v2")) mode <- "compare"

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
base_settings$trim_method <- "signal_collapse"

write_csv <- function(df, path) utils::write.csv(df, path, row.names = FALSE)

fmt_num <- function(x) {
  x <- suppressWarnings(as.numeric(x)[1])
  if (!is.finite(x)) "NA" else as.character(round(x, 2))
}

run_engine <- function(engine) {
  results <- list()
  failures <- character()
  for (path in ab1s) {
    nm <- tools::file_path_sans_ext(basename(path))
    settings <- base_settings
    settings$site_decision_engine <- engine
    settings$engine <- engine
    ans <- tryCatch(trim_one_ab1(path, nm, settings), error = function(e) e)
    if (inherits(ans, "error")) {
      failures <- c(failures, paste0(nm, ": ", conditionMessage(ans)))
      next
    }
    if (is.list(ans) && (is.null(ans$site_review_meta) ||
                         !identical(as.character(ans$site_review_meta$engine)[1], engine))) {
      ans <- pitax_apply_site_decisions(ans, settings = settings, params = list(engine = engine))
    }
    results[[nm]] <- ans
  }
  list(results = results, failures = failures, engine = engine)
}

export_engine <- function(run, tag) {
  diag <- pitax_site_decision_diagnostics(run$results)
  write_csv(diag$per_sample, file.path(out_dir, paste0("per_sample_collapse_", tag, ".csv")))
  write_csv(diag$by_rule, file.path(out_dir, paste0("by_rule_collapse_", tag, ".csv")))
  write_csv(diag$pending_quality, file.path(out_dir, paste0("pending_quality_collapse_", tag, ".csv")))
  write_csv(diag$positions, file.path(out_dir, paste0("positions_collapse_", tag, ".csv")))
  write_csv(diag$clusters, file.path(out_dir, paste0("clusters_collapse_", tag, ".csv")))
  write_csv(diag$by_stratum, file.path(out_dir, paste0("by_stratum_collapse_", tag, ".csv")))
  diag
}

print_stratum <- function(diag, label) {
  cat("--- ", label, " by quality stratum ---\n", sep = "")
  if (!is.data.frame(diag$by_stratum) || !nrow(diag$by_stratum)) {
    cat("(no stratum rows)\n")
    return(invisible(NULL))
  }
  for (i in seq_len(nrow(diag$by_stratum))) {
    row <- diag$by_stratum[i, ]
    cat(sprintf(
      "  %-10s n=%d pending_total=%d mean/read=%s median/read=%s pending_pct_mean=%s%% auto_resolved_mean=%s\n",
      row$Quality_stratum, row$N_reads, row$Pending_total,
      fmt_num(row$Pending_mean), fmt_num(row$Pending_median),
      fmt_num(row$Pending_pct_mean), fmt_num(row$Auto_resolved_mean)
    ))
  }
  invisible(NULL)
}

if (identical(mode, "compare")) {
  cat("site_decision_diagnostics_harness: mode=compare (signal_collapse; v1 vs v2)\n")
  cat("NOTE: Aggregate pending across mixed-quality reads is not a success metric.\n")
  cat("Focus false-positive reduction on high/moderate strata; poor-read flags may be legitimate.\n")
  run_v1 <- run_engine("v1")
  run_v2 <- run_engine("v2")
  diag_v1 <- export_engine(run_v1, "v1")
  diag_v2 <- export_engine(run_v2, "v2")

  # Per-read side-by-side with quality metrics from v1 trim (same AB1 / same trim).
  ps1 <- diag_v1$per_sample
  ps2 <- diag_v2$per_sample
  side <- merge(
    ps1[, intersect(names(ps1), c(
      "Sample", "Quality_stratum", "Mean_Q", "Median_Q", "Q20_fraction", "Q30_fraction",
      "Retained_length", "PENDING", "PENDING_pct", "AUTO_RESOLVED", "RETAINED", "Clusters"
    )), drop = FALSE],
    ps2[, c("Sample", "PENDING", "PENDING_pct", "AUTO_RESOLVED", "Clusters"), drop = FALSE],
    by = "Sample", all = TRUE, suffixes = c("_v1", "_v2")
  )
  if (nrow(side)) {
    side$PENDING_delta <- as.numeric(side$PENDING_v2) - as.numeric(side$PENDING_v1)
  }
  write_csv(side, file.path(out_dir, "per_sample_v1_vs_v2_stratified.csv"))

  site_cmp <- pitax_compare_site_decision_engines(run_v1$results, run_v2$results)
  # Attach stratum from per-sample table.
  if (nrow(site_cmp) && nrow(ps1)) {
    site_cmp <- merge(
      site_cmp,
      ps1[, c("Sample", "Quality_stratum", "Mean_Q"), drop = FALSE],
      by = "Sample", all.x = TRUE
    )
  }
  write_csv(site_cmp, file.path(out_dir, "site_level_v1_vs_v2.csv"))
  changed <- if (nrow(site_cmp)) site_cmp[site_cmp$Change != "unchanged", , drop = FALSE] else site_cmp
  write_csv(changed, file.path(out_dir, "site_level_v1_vs_v2_changes_only.csv"))

  # Change counts by stratum (false-positive proxy: PENDING->AUTO_RESOLVED / RETAINED on HQ).
  if (nrow(changed) && "Quality_stratum" %in% names(changed)) {
    ch_tab <- as.data.frame(table(
      Quality_stratum = changed$Quality_stratum,
      Change = changed$Change
    ), stringsAsFactors = FALSE)
    write_csv(ch_tab, file.path(out_dir, "change_counts_by_stratum.csv"))
  }

  # Pending-by-rule for high+moderate only (improvement focus).
  hq_rules <- function(diag, tag) {
    br <- diag$by_rule
    if (!is.data.frame(br) || !nrow(br) || !"Quality_stratum" %in% names(br)) return(invisible(NULL))
    sub <- br[br$Quality_stratum %in% c("high", "moderate"), , drop = FALSE]
    write_csv(sub, file.path(out_dir, paste0("by_rule_high_moderate_", tag, ".csv")))
  }
  hq_rules(diag_v1, "v1")
  hq_rules(diag_v2, "v2")

  cat("AB1s=", length(ab1s), " v1_ok=", length(run_v1$results),
      " v2_ok=", length(run_v2$results), "\n", sep = "")
  print_stratum(diag_v1, "v1")
  print_stratum(diag_v2, "v2")
  if (nrow(side)) {
    cat("--- per-read pending (aspirational <10 only for HIGH quality) ---\n")
    for (st in c("high", "moderate", "poor", "no_pcon")) {
      sub <- side[as.character(side$Quality_stratum) == st, , drop = FALSE]
      if (!nrow(sub)) next
      cat(sprintf(
        "  %s: n=%d | v1 median pending=%s | v2 median pending=%s | mean delta(v2-v1)=%s\n",
        st, nrow(sub),
        fmt_num(stats::median(sub$PENDING_v1, na.rm = TRUE)),
        fmt_num(stats::median(sub$PENDING_v2, na.rm = TRUE)),
        fmt_num(mean(sub$PENDING_delta, na.rm = TRUE))
      ))
    }
  }
  if (nrow(changed)) {
    cat("Site-level state changes: ", nrow(changed), " / ", nrow(site_cmp), "\n", sep = "")
    fp_proxy <- changed[changed$Change %in% c("PENDING->AUTO_RESOLVED", "PENDING->RETAINED") &
                          changed$Quality_stratum %in% c("high", "moderate"), , drop = FALSE]
    fn_proxy <- changed[changed$Change %in% c("RETAINED->PENDING", "AUTO_RESOLVED->PENDING") &
                          changed$Quality_stratum %in% c("high", "moderate"), , drop = FALSE]
    cat("  high/moderate PENDING demoted (FP-proxy): ", nrow(fp_proxy), "\n", sep = "")
    cat("  high/moderate newly PENDING (FN-proxy): ", nrow(fn_proxy), "\n", sep = "")
    cat("  (Proxies only — confirm with manual chromatogram inspection.)\n")
  }
  if (length(run_v1$failures)) {
    cat("v1 failures:\n"); cat(paste0(" - ", run_v1$failures), sep = "\n")
  }
  if (length(run_v2$failures)) {
    cat("v2 failures:\n"); cat(paste0(" - ", run_v2$failures), sep = "\n")
  }
  cat("Wrote CSVs under: ", normalizePath(out_dir, winslash = "/", mustWork = FALSE), "\n", sep = "")
  cat("Default engine remains v1 (opt-in v2) until stratified + manual validation passes.\n")
} else {
  engine <- mode
  cat("site_decision_diagnostics_harness: mode=single engine=", engine, "\n", sep = "")
  run <- run_engine(engine)
  # Also run mott for single-engine legacy compare.
  mott_settings_base <- base_settings
  mott_run <- list(results = list(), failures = character())
  for (path in ab1s) {
    nm <- tools::file_path_sans_ext(basename(path))
    settings <- mott_settings_base
    settings$trim_method <- "modified_mott"
    settings$site_decision_engine <- engine
    settings$engine <- engine
    ans <- tryCatch(trim_one_ab1(path, nm, settings), error = function(e) e)
    if (inherits(ans, "error")) {
      mott_run$failures <- c(mott_run$failures, paste0(nm, ": ", conditionMessage(ans)))
      next
    }
    if (is.list(ans) && (is.null(ans$site_review_meta) ||
                         !identical(as.character(ans$site_review_meta$engine)[1], engine))) {
      ans <- pitax_apply_site_decisions(ans, settings = settings, params = list(engine = engine))
    }
    mott_run$results[[nm]] <- ans
  }
  diag_collapse <- export_engine(run, engine)
  diag_mott <- pitax_site_decision_diagnostics(mott_run$results)
  write_csv(diag_mott$per_sample, file.path(out_dir, paste0("per_sample_mott_", engine, ".csv")))
  write_csv(diag_mott$by_rule, file.path(out_dir, paste0("by_rule_mott_", engine, ".csv")))
  write_csv(diag_mott$by_stratum, file.path(out_dir, paste0("by_stratum_mott_", engine, ".csv")))
  cat("AB1s=", length(ab1s), " collapse_ok=", length(run$results),
      " mott_ok=", length(mott_run$results), "\n", sep = "")
  print_stratum(diag_collapse, paste0(engine, " collapse"))
  print_stratum(diag_mott, paste0(engine, " mott"))
  cat("Wrote CSVs under: ", normalizePath(out_dir, winslash = "/", mustWork = FALSE), "\n", sep = "")
  cat("Default engine remains v1 until manual chromatogram validation passes.\n")
}
