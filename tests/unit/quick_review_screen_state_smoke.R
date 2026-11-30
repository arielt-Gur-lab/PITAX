# Quick Review screen states: empty project ≠ complete; queue_empty ≠ completed.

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
source(file.path(app_dir, "R", "domain", "sanger", "sequence_tools.R"), local = TRUE)
source(file.path(app_dir, "R", "domain", "sanger", "site_decision.R"), local = TRUE)
source(file.path(app_dir, "R", "domain", "sanger", "retrim_saved.R"), local = TRUE)

st0 <- pitax_quick_review_screen_state(list(), complete_flag = FALSE)
stopifnot(identical(st0$state, "trimming_not_started"))

st_bad_complete <- pitax_quick_review_screen_state(list(), complete_flag = TRUE)
stopifnot(identical(st_bad_complete$state, "trimming_not_started"))

st_progress <- pitax_quick_review_screen_state(list(), trimming_active = TRUE)
stopifnot(identical(st_progress$state, "trimming_in_progress"))

# Results without frozen site_review
bare <- list(S1 = list(seq = "ACGT"))
st_bare <- pitax_quick_review_screen_state(bare, complete_flag = FALSE)
stopifnot(identical(st_bare$state, "processed_no_reviewable"))

make_result <- function(id, seq = "ACGT", pending_pos = NA_integer_) {
  n <- nchar(seq)
  chars <- strsplit(seq, "")[[1]]
  trace <- matrix(0, nrow = n * 10, ncol = 4)
  peak_pos <- as.integer(seq.int(5L, by = 10L, length.out = n))
  for (i in seq_len(n)) {
    base <- chars[i]
    col <- match(base, c("A", "C", "G", "T"))
    if (is.finite(col)) {
      trace[peak_pos[i], col] <- 200
      if (is.finite(pending_pos) && i == pending_pos) {
        trace[peak_pos[i], if (col == 1) 2 else 1] <- 160
      }
    }
  }
  list(
    sample_id = id, raw_seq = seq, seq = seq,
    trace = trace, peak_pos = peak_pos,
    channel_map = c(A = 1L, C = 2L, G = 3L, T = 4L),
    metrics = data.frame(called_signal = rep(200, n), peak_ratio = rep(20, n)),
    summary = data.frame(trim_start = 1L, trim_end = n, status = "OK", stringsAsFactors = FALSE),
    ab1_evidence = list(detail = data.frame(Basecaller_quality = rep(30, n)))
  )
}

# Clean triage → queue_empty, never completed unless flagged
r_clean <- pitax_apply_site_decisions(make_result("CLEAN"), commit_audit = TRUE)
st_clean <- pitax_quick_review_screen_state(list(CLEAN = r_clean), complete_flag = FALSE)
stopifnot(identical(st_clean$state, "queue_empty"))
st_clean_done <- pitax_quick_review_screen_state(list(CLEAN = r_clean), complete_flag = TRUE)
stopifnot(identical(st_clean_done$state, "completed"))

r_pending <- pitax_apply_site_decisions(make_result("P1", pending_pos = 2L), commit_audit = TRUE)
q <- pitax_build_pending_queue(list(P1 = r_pending))
stopifnot(nrow(q) >= 1L)
st_active <- pitax_quick_review_screen_state(list(P1 = r_pending), complete_flag = FALSE)
stopifnot(identical(st_active$state, "active"))

# Re-trim eligibility uses chromatogram requirements
elig_ok <- pitax_retrim_eligibility(list(CLEAN = r_clean))
# clean result from apply_site_decisions may lack processing_settings → not eligible
# Build a settings-bearing read for positive case
r_ready <- r_clean
r_ready$processing_settings <- list(
  window = 10, min_peak_ratio = 0.1, min_len_before_collapse = 20,
  min_relative_signal = 0.05, bad_run_windows = 3, absolute_max_base_index = 1000,
  min_usable_len = 20, trim_method = "signal_collapse"
)
# raw_seq/trace/peak from make_result path
r_ready$raw_seq <- "ACGTACGTACGTACGTACGTACGT"
r_ready$peak_pos <- as.integer(seq.int(5L, by = 10L, length.out = nchar(r_ready$raw_seq)))
r_ready$trace <- matrix(1, nrow = max(r_ready$peak_pos) + 5L, ncol = 4)
r_ready$channel_map <- c(A = 1L, C = 2L, G = 3L, T = 4L)
r_ready$summary <- data.frame(trim_start = 1L, trim_end = 20L, status = "OK", stringsAsFactors = FALSE)
elig_ready <- pitax_retrim_eligibility(list(R1 = r_ready))
stopifnot(isTRUE(elig_ready$ok))

elig_empty <- pitax_retrim_eligibility(list())
stopifnot(!isTRUE(elig_empty$ok))

cat("quick_review_screen_state_smoke tests passed.\n")
