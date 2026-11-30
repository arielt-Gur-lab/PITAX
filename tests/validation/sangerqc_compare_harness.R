# PITAX vs SangerQC comparison harness (optional real AB1s).
# Does NOT flip the default trim method.
#
# Usage:
#   Rscript tests/validation/sangerqc_compare_harness.R [ab1_dir] [sangerqc_R_path]
#
# If ab1_dir is omitted, the harness exits 0 with a skip message.
# Expects SangerQC.R to export qc_read_one / sanger_qc_settings when sourced.

args <- commandArgs(trailingOnly = TRUE)
ab1_dir <- if (length(args) >= 1L) args[[1]] else Sys.getenv("PITAX_SANGERQC_AB1_DIR", "")
sangerqc_path <- if (length(args) >= 2L) args[[2]] else Sys.getenv("PITAX_SANGERQC_R", "")

get_this_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg)) return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE)))
  normalizePath(getwd(), mustWork = TRUE)
}

test_dir <- get_this_script_dir()
app_dir <- normalizePath(file.path(test_dir, "..", ".."), mustWork = TRUE)

if (!nzchar(ab1_dir) || !dir.exists(ab1_dir)) {
  cat("sangerqc_compare_harness: SKIP (set PITAX_SANGERQC_AB1_DIR or pass ab1_dir).\n")
  quit(save = "no", status = 0)
}

files <- list.files(ab1_dir, pattern = "\\.(ab1|AB1)$", full.names = TRUE)
if (!length(files)) {
  cat("sangerqc_compare_harness: SKIP (no AB1 files in ", ab1_dir, ").\n", sep = "")
  quit(save = "no", status = 0)
}

if (!requireNamespace("sangerseqR", quietly = TRUE)) {
  cat("sangerqc_compare_harness: SKIP (sangerseqR not installed).\n")
  quit(save = "no", status = 0)
}
suppressPackageStartupMessages(library(sangerseqR))
source(file.path(app_dir, "R", "domain", "sanger", "ab1_evidence.R"), local = TRUE)
source(file.path(app_dir, "R", "domain", "sanger", "core_sanger.R"), local = TRUE)
source(file.path(app_dir, "R", "domain", "sanger", "sequence_tools.R"), local = TRUE)
source(file.path(app_dir, "R", "domain", "sanger", "site_decision.R"), local = TRUE)
source(file.path(app_dir, "R", "domain", "assay", "assay_profiles.R"), local = TRUE)

has_sangerqc <- nzchar(sangerqc_path) && file.exists(sangerqc_path)
if (has_sangerqc) {
  sys.source(sangerqc_path, envir = environment())
}

settings <- assay_project_defaults_from_legacy_settings()
settings$trim_method <- "signal_collapse"
settings$target <- "ITS"
settings$forward_primer <- "F"
settings$reverse_primer <- "R"
settings$expected_amplicon_len <- 650L
settings$absolute_max_base_index <- 800L

rows <- list()
for (f in files) {
  sid <- tools::file_path_sans_ext(basename(f))
  pitax <- tryCatch(trim_one_ab1(f, sid, settings), error = function(e) e)
  if (inherits(pitax, "error")) {
    rows[[length(rows) + 1L]] <- data.frame(
      file = basename(f), pitax_ok = FALSE, pitax_error = conditionMessage(pitax),
      stringsAsFactors = FALSE
    )
    next
  }
  st <- pitax_site_review_stats(pitax$site_review, pitax$site_review_meta)
  row <- data.frame(
    file = basename(f),
    pitax_ok = TRUE,
    pitax_trim_start = pitax$summary$trim_start[1],
    pitax_trim_end = pitax$summary$trim_end[1],
    pitax_retained = st$RETAINED,
    pitax_auto_resolved = st$AUTO_RESOLVED,
    pitax_pending_initial = st$PENDING_initial,
    pitax_seq_len = nchar(pitax$seq),
    stringsAsFactors = FALSE
  )
  if (has_sangerqc && exists("qc_read_one", mode = "function")) {
    sq <- tryCatch(qc_read_one(f, sid, sanger_qc_settings()), error = function(e) e)
    if (!inherits(sq, "error") && isTRUE(sq$ok)) {
      flagged <- sum(sq$bases$review_state == "PENDING", na.rm = TRUE)
      auto_r <- sum(sq$bases$review_state == "AUTO_RESOLVED", na.rm = TRUE)
      row$sanger_trim_start <- sq$trim[1]
      row$sanger_trim_end <- sq$trim[2]
      row$sanger_pending <- flagged
      row$sanger_auto_resolved <- auto_r
    } else {
      row$sanger_error <- if (inherits(sq, "error")) conditionMessage(sq) else "qc_read_one failed"
    }
  }
  rows[[length(rows) + 1L]] <- row
}

out <- do.call(rbind, rows)
out_dir <- file.path(app_dir, "tests", "validation", "output")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
out_path <- file.path(out_dir, paste0("sangerqc_compare_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"))
utils::write.csv(out, out_path, row.names = FALSE)
cat("sangerqc_compare_harness: wrote ", out_path, " (", nrow(out), " files).\n", sep = "")
cat("Default trim_method remains signal_collapse. Review PENDING/AUTO_RESOLVED deltas before any default change.\n")
