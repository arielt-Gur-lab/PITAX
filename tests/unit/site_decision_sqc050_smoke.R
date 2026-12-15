# Unit tests for SangerQC 0.5.0 site-decision engine (sqc050).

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

params <- pitax_site_decision_settings(list(engine = "sqc050"))
stopifnot(identical(params$engine, "sqc050"))
stopifnot(identical(pitax_sangerqc_algorithm_version(), "sangerqc-0.5.0"))

# Port of SangerQC TEST_RULES.R decision cases.
site <- function(qv, ratio, supported, dominance = TRUE, base = "A", main = 800, nbr = 35L) {
  q <- rep(as.numeric(nbr), 15L)
  q[8L] <- qv
  raw <- rep("A", 15L)
  raw[8L] <- base
  sig <- list(
    main = main, ratio = ratio, old_ratio = ratio, peak_offset = 0L,
    secondary_peak_supported = supported, primary_dominance = dominance,
    secondary_base = "C", secondary = main * ratio, mismatch = FALSE,
    alternate_apex_offset = 0L, alternate_prominence = 1.5,
    attributable_to_neighbor = FALSE
  )
  pitax_site_decision_sqc050(8L, 1L, 15L, raw, q, sig, params, pcon_ok = TRUE)
}

stopifnot(!isTRUE(site(24, 0.45, FALSE)$review))
stopifnot(!isTRUE(site(15, 0.55, FALSE)$review))
stopifnot(isTRUE(site(15, 0.55, TRUE)$review))
stopifnot(!isTRUE(site(40, 0.70, TRUE)$review))
stopifnot(isTRUE(site(40, 0.85, TRUE)$review))
stopifnot(isTRUE(site(6, 0.30, FALSE, FALSE, nbr = 9L)$review))
stopifnot(identical(site(20, 0.40, FALSE)$reason, "AUTO_RESOLVED_NEIGHBOR_SHOULDER"))
stopifnot(isTRUE(site(12, 0.30, FALSE, base = "N")$review))
stopifnot(isTRUE(site(12, 0.30, FALSE, main = 15)$review))
stopifnot(!isTRUE(site(34, 0.06, FALSE)$review))

# Independent apex detector: C summit closer to a neighboring called-C peak
# is attributed to the neighbor (not a co-centered competing peak).
signals <- matrix(0, nrow = 41, ncol = 4, dimnames = list(NULL, c("A", "C", "G", "T")))
signals[20, "A"] <- 200
# Rising shoulder toward neighbor peak at sample 23; local C max at 22.
signals[18:23, "C"] <- c(5, 10, 20, 35, 80, 160)
signals[23, "A"] <- 10
sig_shoulder <- pitax_trace_at_base_sqc050(
  signals, 20L, "A", params = params,
  neighbor_peaks = 23L, neighbor_bases = "C"
)
stopifnot(isTRUE(sig_shoulder$attributable_to_neighbor))
stopifnot(!isTRUE(sig_shoulder$secondary_peak_supported))

# True co-centered alternate apex with both flanks lower.
signals2 <- matrix(0, nrow = 41, ncol = 4, dimnames = list(NULL, c("A", "C", "G", "T")))
signals2[20, "A"] <- 200
signals2[19:21, "C"] <- c(40, 120, 40)
sig_comp <- pitax_trace_at_base_sqc050(signals2, 20L, "A", params = params)
stopifnot(isTRUE(sig_comp$secondary_peak_supported))
stopifnot(sig_comp$ratio >= 0.5)

# Apply + FAIL_COMPLEX_TRACE quarantine removes read from Quick Review queue.
# Keep length >= SangerQC min_length (100) so FAIL_LENGTH does not mask the case.
make_read <- function(n_pending, n = 120L) {
  n <- as.integer(n)[1]
  peak_pos <- as.integer(seq(10L, by = 10L, length.out = n))
  trace <- matrix(0, nrow = max(peak_pos) + 5L, ncol = 4)
  channel_map <- c(A = 1L, C = 2L, G = 3L, T = 4L)
  raw <- rep("A", n)
  q <- rep(30, n)
  for (i in seq_len(n)) {
    p <- peak_pos[i]
    if (i <= n_pending) {
      trace[p, ] <- c(100, 90, 5, 5)
      # Give alternate channel a local apex with both flanks lower.
      if (p > 1L && p < nrow(trace)) {
        trace[p - 1L, 2] <- 40
        trace[p + 1L, 2] <- 40
      }
    } else {
      trace[p, ] <- c(200, 10, 5, 5)
    }
  }
  list(
    raw_seq = paste(raw, collapse = ""),
    seq = paste(raw, collapse = ""),
    trace = trace,
    peak_pos = peak_pos,
    channel_map = channel_map,
    metrics = data.frame(
      called_signal = rep(200, n),
      peak_ratio = rep(20, n)
    ),
    summary = data.frame(
      trim_start = 1L, trim_end = n, status = "OK",
      stringsAsFactors = FALSE
    ),
    ab1_evidence = list(detail = data.frame(Basecaller_quality = q))
  )
}

r_ok <- pitax_apply_site_decisions(
  make_read(2L),
  settings = list(site_decision_engine = "sqc050"),
  params = list(engine = "sqc050", min_length = 100L),
  commit_audit = FALSE
)
stopifnot(identical(as.character(r_ok$site_review_meta$engine), "sqc050"))
stopifnot(!isTRUE(r_ok$site_review_meta$complex_trace_quarantine))
stopifnot(sum(r_ok$site_review$Review_state == "PENDING") >= 1L)
q_ok <- pitax_build_pending_queue(list(S1 = r_ok))
stopifnot(nrow(q_ok) >= 1L)

r_fail <- pitax_apply_site_decisions(
  make_read(40L),
  settings = list(site_decision_engine = "sqc050"),
  params = list(
    engine = "sqc050",
    min_length = 100L,
    max_reviews_before_read_quarantine = 30L,
    max_review_fraction_before_quarantine = 0.08
  ),
  commit_audit = TRUE
)
stopifnot(isTRUE(r_fail$site_review_meta$complex_trace_quarantine))
stopifnot(identical(as.character(r_fail$summary$status[1]), "FAIL_COMPLEX_TRACE"))
stopifnot(isTRUE(pitax_is_failed_read(r_fail)))
q_fail <- pitax_build_pending_queue(list(S1 = r_fail))
stopifnot(nrow(q_fail) == 0L)

# Explicit legacy engines still selectable.
r_v1 <- pitax_apply_site_decisions(
  make_read(1L),
  params = list(engine = "v1"),
  commit_audit = FALSE
)
stopifnot(identical(as.character(r_v1$site_review_meta$engine), "v1"))

cat("site_decision_sqc050_smoke tests passed.\n")
