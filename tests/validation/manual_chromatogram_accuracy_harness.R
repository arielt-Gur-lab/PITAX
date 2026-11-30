# Manual-chromatogram accuracy harness.
# Compares automated RETAINED / AUTO_RESOLVED / PENDING labels against a human
# truth table so reduced intervention is not accepted at the expense of accuracy.
#
# Truth CSV columns (required):
#   file, position, human_state
# human_state in: RETAIN, MASK_N, REVIEW
# Optional: human_base (expected final base after review)
#
# Usage:
#   Rscript tests/validation/manual_chromatogram_accuracy_harness.R truth.csv [ab1_dir]
#
# Without truth.csv the harness exits 0 with SKIP.

args <- commandArgs(trailingOnly = TRUE)
truth_path <- if (length(args) >= 1L) args[[1]] else Sys.getenv("PITAX_MANUAL_TRUTH_CSV", "")
ab1_dir <- if (length(args) >= 2L) args[[2]] else Sys.getenv("PITAX_SANGERQC_AB1_DIR", "")

get_this_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg)) return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE)))
  normalizePath(getwd(), mustWork = TRUE)
}

test_dir <- get_this_script_dir()
app_dir <- normalizePath(file.path(test_dir, "..", ".."), mustWork = TRUE)

if (!nzchar(truth_path) || !file.exists(truth_path)) {
  cat("manual_chromatogram_accuracy_harness: SKIP (provide truth.csv or PITAX_MANUAL_TRUTH_CSV).\n")
  quit(save = "no", status = 0)
}

truth <- utils::read.csv(truth_path, stringsAsFactors = FALSE)
need <- c("file", "position", "human_state")
if (!all(need %in% names(truth))) {
  stop("truth.csv must include columns: file, position, human_state")
}

# Source domain pieces without full Shiny bootstrap when possible.
source(file.path(app_dir, "R", "domain", "sanger", "ab1_evidence.R"), local = TRUE)
source(file.path(app_dir, "R", "domain", "sanger", "core_sanger.R"), local = TRUE)
source(file.path(app_dir, "R", "domain", "sanger", "sequence_tools.R"), local = TRUE)
source(file.path(app_dir, "R", "domain", "sanger", "site_decision.R"), local = TRUE)
source(file.path(app_dir, "R", "domain", "assay", "assay_profiles.R"), local = TRUE)

if (!requireNamespace("sangerseqR", quietly = TRUE)) {
  cat("manual_chromatogram_accuracy_harness: SKIP (sangerseqR not installed).\n")
  quit(save = "no", status = 0)
}

settings <- assay_project_defaults_from_legacy_settings()
settings$trim_method <- "signal_collapse"
settings$target <- "ITS"
settings$forward_primer <- "F"
settings$reverse_primer <- "R"
settings$expected_amplicon_len <- 650L
settings$absolute_max_base_index <- 800L

map_auto <- function(state) {
  if (identical(state, "PENDING")) return("MASK_N")
  if (identical(state, "AUTO_RESOLVED")) return("RETAIN")
  if (identical(state, "RETAINED")) return("RETAIN")
  "OTHER"
}

# False AUTO_RESOLVED / RETAIN = machine kept a base a human said should be MASK_N or REVIEW.
# False PENDING = machine masked a base a human said RETAIN.
false_keep <- 0L
false_mask <- 0L
compared <- 0L
detail <- list()

files <- unique(as.character(truth$file))
for (fn in files) {
  path <- if (nzchar(ab1_dir)) file.path(ab1_dir, fn) else fn
  if (!file.exists(path)) {
    detail[[length(detail) + 1L]] <- data.frame(file = fn, note = "AB1 missing", stringsAsFactors = FALSE)
    next
  }
  sid <- tools::file_path_sans_ext(basename(fn))
  res <- tryCatch(trim_one_ab1(path, sid, settings), error = function(e) e)
  if (inherits(res, "error")) {
    detail[[length(detail) + 1L]] <- data.frame(file = fn, note = conditionMessage(res), stringsAsFactors = FALSE)
    next
  }
  sr <- res$site_review
  sub <- truth[truth$file == fn, , drop = FALSE]
  for (i in seq_len(nrow(sub))) {
    pos <- as.integer(sub$position[i])
    human <- toupper(as.character(sub$human_state[i]))
    row <- sr[sr$Position == pos, , drop = FALSE]
    if (!nrow(row)) {
      detail[[length(detail) + 1L]] <- data.frame(
        file = fn, position = pos, human = human, auto = "OUT_OF_TRIM",
        false_keep = FALSE, false_mask = FALSE, stringsAsFactors = FALSE
      )
      next
    }
    auto <- map_auto(as.character(row$Review_state[1]))
    compared <- compared + 1L
    fk <- auto %in% c("RETAIN") && human %in% c("MASK_N", "REVIEW")
    fm <- identical(auto, "MASK_N") && identical(human, "RETAIN")
    if (fk) false_keep <- false_keep + 1L
    if (fm) false_mask <- false_mask + 1L
    detail[[length(detail) + 1L]] <- data.frame(
      file = fn, position = pos, human = human, auto = auto,
      review_state = row$Review_state[1], rule = row$Rule[1],
      false_keep = fk, false_mask = fm, stringsAsFactors = FALSE
    )
  }
}

out <- if (length(detail)) do.call(rbind, detail) else data.frame()
out_dir <- file.path(app_dir, "tests", "validation", "output")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
out_path <- file.path(out_dir, paste0("manual_accuracy_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"))
utils::write.csv(out, out_path, row.names = FALSE)

cat("manual_chromatogram_accuracy_harness: compared=", compared,
    " false_keep(false AUTO_RESOLVED/RETAIN)=", false_keep,
    " false_mask(false PENDING)=", false_mask, "\n", sep = "")
cat("Wrote ", out_path, "\n", sep = "")
cat("Do not increase automation rate when false_keep rises. Default trim remains signal_collapse.\n")
if (false_keep > 0L) {
  cat("WARNING: accuracy regressions detected (false keep). Investigate before expanding AUTO_RESOLVED.\n")
}
