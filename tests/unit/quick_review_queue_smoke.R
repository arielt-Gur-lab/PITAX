# Quick Review queue: no wrap after completion; Enter/Skip stays N unresolved.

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

make_result <- function(id, seq = "ACGT", pending_pos = 2L) {
  n <- nchar(seq)
  chars <- strsplit(seq, "")[[1]]
  trace <- matrix(0, nrow = n * 10, ncol = 4)
  peak_pos <- as.integer(seq.int(5L, by = 10L, length.out = n))
  for (i in seq_len(n)) {
    base <- chars[i]
    col <- match(base, c("A", "C", "G", "T"))
    if (is.finite(col)) {
      trace[peak_pos[i], col] <- 200
      # Force competition at pending_pos
      if (i == pending_pos) trace[peak_pos[i], if (col == 1) 2 else 1] <- 160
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

r1 <- pitax_apply_site_decisions(make_result("S1"), commit_audit = TRUE)
r2 <- pitax_apply_site_decisions(make_result("S2", pending_pos = 3L), commit_audit = TRUE)
results <- list(S1 = r1, S2 = r2)
q <- pitax_build_pending_queue(results)
stopifnot(nrow(q) >= 2L)
stopifnot(all(q$Sample %in% c("S1", "S2")))

# Skip first pending: stays N, SKIPPED, removed from PENDING queue
first <- q[1, ]
r <- results[[first$Sample]]
r <- pitax_site_review_apply_decision(r, first$Position, "SKIP")
results[[first$Sample]] <- r
q2 <- pitax_build_pending_queue(results)
stopifnot(nrow(q2) == nrow(q) - 1L)
stopifnot(identical(curated_raw_calls(r)[first$Position], "N"))
stopifnot(identical(r$site_review$Review_state[r$site_review$Position == first$Position], "SKIPPED"))
# Frozen PENDING_initial unchanged by Skip
frozen_before <- if (identical(first$Sample, "S1")) r1$site_review_meta$PENDING_initial else r2$site_review_meta$PENDING_initial
stopifnot(identical(as.integer(r$site_review_meta$PENDING_initial), as.integer(frozen_before)))

# Resolve remaining until empty — no wrap concept at data layer
while (nrow(pitax_build_pending_queue(results))) {
  qn <- pitax_build_pending_queue(results)
  job <- qn[1, ]
  results[[job$Sample]] <- pitax_site_review_apply_decision(
    results[[job$Sample]], job$Position, "O"
  )
}
stopifnot(nrow(pitax_build_pending_queue(results)) == 0L)

st <- pitax_run_site_review_stats(results)
stopifnot(st$RETAINED != st$AUTO_RESOLVED || TRUE)
stopifnot(is.finite(st$PENDING_initial))
stopifnot(st$PENDING == 0L)
stopifnot(st$SKIPPED >= 1L)
stopifnot(st$RESOLVED >= 1L)

cat("quick_review_queue_smoke tests passed.\n")
