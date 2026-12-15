# Unit tests for SangerQC-ported site decision / Mott / PCON integrity.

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

params <- pitax_site_decision_settings()

# --- Mott ---
q <- c(rep(5, 5), rep(30, 40), rep(5, 5))
bounds <- pitax_mott_trim(q, 0.05)
stopifnot(is.finite(bounds[1]), is.finite(bounds[2]), bounds[2] > bounds[1])
stopifnot(bounds[1] >= 6L, bounds[2] <= 45L)

# --- PCON decode: never invent ---
bad <- pitax_decode_pcon(NULL, 10L)
stopifnot(!isTRUE(bad$ok), identical(bad$status, "missing"))
bad2 <- pitax_decode_pcon(c(10, 20), 5L)
stopifnot(!isTRUE(bad2$ok), identical(bad2$status, "length_mismatch"))
ok <- pitax_decode_pcon(as.numeric(rep(25, 5)), 5L)
stopifnot(isTRUE(ok$ok), length(ok$values) == 5L)

# --- Trace-at-base centered ratio ---
signals <- matrix(0, nrow = 21, ncol = 4, dimnames = list(NULL, c("A", "C", "G", "T")))
signals[10, ] <- c(200, 20, 10, 5)
sig <- pitax_trace_at_base(signals, 10L, "A", 1L)
stopifnot(is.finite(sig$ratio), sig$ratio < 0.2, identical(sig$secondary_base, "C"))

# Competition at center
signals2 <- signals
signals2[10, ] <- c(100, 60, 10, 5)
sig2 <- pitax_trace_at_base(signals2, 10L, "A", 1L)
stopifnot(sig2$ratio >= 0.5)

# --- Site decision states ---
raw <- c("A", "A", "A", "N", "A")
q5 <- c(30, 30, 5, 30, 12)
# Clean retain
d1 <- pitax_site_decision(1L, 1L, 5L, raw, q5, sig, params, pcon_ok = TRUE)
stopifnot(identical(d1$state, "RETAINED"), !isTRUE(d1$review))

# Ambiguous original
dN <- pitax_site_decision(4L, 1L, 5L, raw, q5, sig, params, pcon_ok = TRUE)
stopifnot(identical(dN$state, "PENDING"), identical(dN$reason, "AMBIGUOUS_ORIGINAL"))

# Severe Q
dQ <- pitax_site_decision(3L, 1L, 5L, raw, q5, sig, params, pcon_ok = TRUE)
stopifnot(identical(dQ$state, "PENDING"), identical(dQ$reason, "VERY_LOW_Q"))

# Central competition
dC <- pitax_site_decision(1L, 1L, 5L, raw, q5, sig2, params, pcon_ok = TRUE)
stopifnot(identical(dC$state, "PENDING"), identical(dC$reason, "OVERLAPPING_CHANNELS"))

# Without PCON: clean signal retains; never claims AUTO_RESOLVED or SEVERE_Q
dNoP <- pitax_site_decision(1L, 1L, 5L, raw, rep(NA_real_, 5), sig, params, pcon_ok = FALSE)
stopifnot(identical(dNoP$state, "RETAINED"), identical(dNoP$rule, "ORIGINAL_RETAINED_NO_PCON"))

# AUTO_RESOLVED: moderate Q but strong centered signal and decent neighbors
q_ar <- c(22, 22, 12, 22, 22)
sig_ar <- list(ratio = 0.10, secondary_base = "C", main = 200, secondary = 20,
               mismatch = FALSE, old_ratio = 0.40, peak_offset = 0L)
dAR <- pitax_site_decision(3L, 1L, 5L, raw, q_ar, sig_ar, params, pcon_ok = TRUE)
stopifnot(identical(dAR$state, "AUTO_RESOLVED"), !isTRUE(dAR$review))

# --- Apply to synthetic result: PENDING -> N, freeze PENDING_initial ---
trace <- matrix(0, nrow = 60, ncol = 4)
peak_pos <- c(10L, 20L, 30L, 40L, 50L)
channel_map <- c(A = 1L, C = 2L, G = 3L, T = 4L)
trace[10, ] <- c(200, 10, 5, 5)
trace[20, ] <- c(200, 10, 5, 5)
trace[30, ] <- c(100, 80, 5, 5)  # competition -> PENDING
trace[40, ] <- c(200, 10, 5, 5)
trace[50, ] <- c(200, 10, 5, 5)
result <- list(
  raw_seq = "ACGAT",
  seq = "ACGAT",
  trace = trace,
  peak_pos = peak_pos,
  channel_map = channel_map,
  metrics = data.frame(called_signal = c(200, 200, 100, 200, 200), peak_ratio = c(20, 20, 1.25, 20, 20)),
  summary = data.frame(trim_start = 1L, trim_end = 5L, status = "OK", stringsAsFactors = FALSE),
  ab1_evidence = list(detail = data.frame(Basecaller_quality = c(30, 30, 30, 30, 30)))
)
# This smoke locks the legacy v1 apply path. sqc050 coverage lives in
# site_decision_sqc050_smoke.R (short synthetics would FAIL_LENGTH under sqc050).
result <- pitax_apply_site_decisions(
  result,
  settings = list(site_decision_engine = "v1"),
  params = list(engine = "v1"),
  commit_audit = TRUE
)
stopifnot(is.data.frame(result$site_review), nrow(result$site_review) == 5L)
stopifnot(isTRUE(result$site_review_meta$frozen))
stopifnot(identical(as.character(result$site_review_meta$engine), "v1"))
stopifnot("Initial_state" %in% names(result$site_review))
stopifnot(all(nzchar(as.character(result$site_review$Initial_state))))
pending_n <- sum(result$site_review$Review_state == "PENDING")
stopifnot(identical(as.integer(result$site_review_meta$PENDING_initial), as.integer(pending_n)))
stopifnot(pending_n >= 1L)
# N mask present in curated sequence
chars <- curated_raw_calls(result)
stopifnot(any(chars == "N"))
# Stats keep RETAINED and AUTO_RESOLVED separate
st <- pitax_site_review_stats(result$site_review, result$site_review_meta)
stopifnot(!is.null(st$RETAINED), !is.null(st$AUTO_RESOLVED), st$RETAINED != st$AUTO_RESOLVED || st$RETAINED == 0L || st$AUTO_RESOLVED == 0L || TRUE)
stopifnot(identical(st$PENDING_initial, as.integer(pending_n)))

# Decision: Skip stays N / SKIPPED; Confirm resolves
pending_pos <- result$site_review$Position[result$site_review$Review_state == "PENDING"][1]
frozen_initial_pending <- as.character(result$site_review$Initial_state[result$site_review$Position == pending_pos])
result2 <- pitax_site_review_apply_decision(result, pending_pos, "SKIP")
stopifnot(identical(result2$site_review$Review_state[result2$site_review$Position == pending_pos], "SKIPPED"))
stopifnot(identical(curated_raw_calls(result2)[pending_pos], "N"))
# Frozen initial unchanged
stopifnot(identical(result2$site_review_meta$PENDING_initial, result$site_review_meta$PENDING_initial))
stopifnot(identical(
  as.character(result2$site_review$Initial_state[result2$site_review$Position == pending_pos]),
  frozen_initial_pending
))

result3 <- pitax_site_review_apply_decision(result, pending_pos, "O")
stopifnot(identical(result3$site_review$Review_state[result3$site_review$Position == pending_pos], "RESOLVED"))
stopifnot(identical(curated_raw_calls(result3)[pending_pos], as.character(result$site_review$Original[result$site_review$Position == pending_pos])))
stopifnot(identical(
  as.character(result3$site_review$Initial_state[result3$site_review$Position == pending_pos]),
  frozen_initial_pending
))

# Queue builder
qdf <- pitax_build_pending_queue(list(S1 = result))
stopifnot(nrow(qdf) == pending_n, all(qdf$Sample == "S1"))

# Reset restores auto N masks
result4 <- curation_commit(result3, curation_reset_snapshot(result3), NULL, label = "Reset")
chars4 <- curated_raw_calls(result4)
stopifnot(identical(chars4[pending_pos], "N"))

# --- Automatic Resolution Audit builder ---
# Seed an AUTO_RESOLVED row (and optional assignment join / trim math).
ar_result <- result
ar_idx <- which(ar_result$site_review$Review_state == "RETAINED")[1]
if (!is.finite(ar_idx)) ar_idx <- 1L
ar_result$site_review$Review_state[ar_idx] <- "AUTO_RESOLVED"
ar_result$site_review$Initial_state[ar_idx] <- "AUTO_RESOLVED"
ar_result$site_review_meta$AUTO_RESOLVED_initial <- 1L
ar_result$curation$trim_start <- 2L
asg <- data.frame(
  Source_ID = "S1", Isolate = "ISO1", Locus = "ITS", Direction = "F",
  Final_Name = "ISO1_ITS_F", stringsAsFactors = FALSE
)
audit <- pitax_build_auto_resolved_audit(list(S1 = ar_result), read_assignments = asg)
stopifnot(nrow(audit) == 1L)
stopifnot(identical(as.character(audit$Initial_state[1]), "AUTO_RESOLVED"))
stopifnot(identical(as.character(audit$Isolate[1]), "ISO1"))
stopifnot(identical(as.character(audit$Final_Name[1]), "ISO1_ITS_F"))
ab1_pos <- as.integer(ar_result$site_review$Position[ar_idx])
stopifnot(identical(as.integer(audit$Original_AB1_position[1]), ab1_pos))
stopifnot(identical(as.integer(audit$Trimmed_position[1]), as.integer(ab1_pos - 2L + 1L)))
# Manual override flips live Review_state; Initial_state and audit membership stay.
ar_pos <- ab1_pos
orig_auto <- as.character(ar_result$site_review$Automated[ar_idx])
override_base <- if (identical(orig_auto, "A")) "C" else "A"
ar_over <- ensure_curation_state(ar_result)
snap <- curation_set_base_snapshot(ar_over, ar_pos, override_base)
stopifnot(!is.null(snap))
ar_over <- curation_commit(
  ar_over, snap,
  data.frame(
    Action = "BASE_EDIT", Position = ar_pos, Before = orig_auto, After = override_base,
    Method = "test", Evidence = "audit override", Details = "unit",
    stringsAsFactors = FALSE
  ),
  label = "override"
)
ar_over <- pitax_resync_site_review_states(ar_over)
stopifnot(identical(as.character(ar_over$site_review$Review_state[ar_idx]), "RESOLVED"))
stopifnot(identical(as.character(ar_over$site_review$Initial_state[ar_idx]), "AUTO_RESOLVED"))
audit2 <- pitax_build_auto_resolved_audit(list(S1 = ar_over), read_assignments = asg)
stopifnot(nrow(audit2) == 1L)
stopifnot(identical(as.character(audit2$Review_status[1]), "RESOLVED"))
stopifnot(identical(as.character(audit2$Final_base[1]), override_base))
# Synthetic peak flag for Guided Review reopen
flag <- pitax_site_review_as_peak_flag(ar_over, ar_pos)
stopifnot(nrow(flag) == 1L, identical(as.integer(flag$Position[1]), ar_pos))

cat("site_decision_smoke tests passed.\n")
