# Morphology-aware site decision v2 + cluster + diagnostics unit smokes.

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

params <- pitax_site_decision_settings(list(engine = "v2"))
stopifnot(identical(params$engine, "v2"))

# Synthetic 5-base read with ~10-sample spacing.
make_result <- function(trace_builder) {
  peak_pos <- c(20L, 30L, 40L, 50L, 60L)
  channel_map <- c(A = 1L, C = 2L, G = 3L, T = 4L)
  trace <- matrix(5, nrow = 80, ncol = 4)
  trace <- trace_builder(trace, peak_pos)
  list(
    raw_seq = "ACGAT",
    seq = "ACGAT",
    trace = trace,
    peak_pos = peak_pos,
    channel_map = channel_map,
    metrics = data.frame(called_signal = c(200, 200, 200, 200, 200), peak_ratio = rep(10, 5)),
    summary = data.frame(trim_start = 1L, trim_end = 5L, status = "OK", stringsAsFactors = FALSE),
    ab1_evidence = list(detail = data.frame(Basecaller_quality = c(30, 30, 30, 30, 30)))
  )
}

add_peak <- function(trace, peak, channel, height = 200, width = 3L) {
  for (d in -width:width) {
    i <- peak + d
    if (i >= 1L && i <= nrow(trace)) {
      trace[i, channel] <- max(trace[i, channel], height * exp(-0.5 * (d / max(1, width / 2))^2))
    }
  }
  trace
}

# Clean primary peaks only.
r_clean <- make_result(function(tr, pp) {
  for (i in seq_along(pp)) {
    ch <- match(c("A", "C", "G", "A", "T")[i], c("A", "C", "G", "T"))
    tr <- add_peak(tr, pp[i], ch, 220, 2L)
  }
  tr
})
r_clean <- pitax_apply_site_decisions(r_clean, params = list(engine = "v2"), commit_audit = FALSE)
stopifnot(all(r_clean$site_review$Review_state %in% c("RETAINED", "AUTO_RESOLVED")))
stopifnot(identical(as.character(r_clean$site_review_meta$engine), "v2"))

# Neighbor shoulder: elevated secondary at called sample from a sloping
# neighbor-centered dye peak — no local secondary summit at the call.
r_shoulder <- make_result(function(tr, pp) {
  for (i in seq_along(pp)) {
    ch <- match(c("A", "C", "G", "A", "T")[i], c("A", "C", "G", "T"))
    tr <- add_peak(tr, pp[i], ch, 220, 2L)
  }
  # Wide C peak centered on neighbor (pos2=30) that bleeds into G@40 as a tail.
  for (i in 25:45) {
    tr[i, 2] <- max(tr[i, 2], 210 * exp(-0.5 * ((i - 30) / 6)^2))
  }
  tr
})
feat_s <- pitax_site_morphology_features(r_shoulder, 3L, params)
stopifnot(feat_s$ok)
stopifnot(!identical(feat_s$artifact_class, "GENUINE_COMPETITION"))
stopifnot(feat_s$artifact_class %in% c("NEIGHBOR_SHOULDER", "BACKGROUND", "BROAD_FLUORESCENCE", "CLEAN"))
r_shoulder <- pitax_apply_site_decisions(r_shoulder, params = list(engine = "v2"), commit_audit = FALSE)
row3 <- r_shoulder$site_review[r_shoulder$site_review$Position == 3L, , drop = FALSE]
stopifnot(nrow(row3) == 1L)
# High secondary intensity alone must not PENDING when not genuine competition.
stopifnot(row3$Review_state[1] %in% c("AUTO_RESOLVED", "RETAINED"))

# Genuine competition: aligned secondary summit at called peak with prominence.
r_comp <- make_result(function(tr, pp) {
  for (i in seq_along(pp)) {
    ch <- match(c("A", "C", "G", "A", "T")[i], c("A", "C", "G", "T"))
    tr <- add_peak(tr, pp[i], ch, 200, 2L)
  }
  tr <- add_peak(tr, 40L, 2L, 160, 2L)  # competing C under G@40
  tr
})
feat_c <- pitax_site_morphology_features(r_comp, 3L, params)
stopifnot(isTRUE(feat_c$secondary_exists), isTRUE(feat_c$secondary_aligned))
r_comp <- pitax_apply_site_decisions(r_comp, params = list(engine = "v2"), commit_audit = FALSE)
rowc <- r_comp$site_review[r_comp$site_review$Position == 3L, , drop = FALSE]
stopifnot(identical(rowc$Review_state[1], "PENDING"))
stopifnot(identical(rowc$Artifact_class[1], "GENUINE_COMPETITION") ||
            grepl("COMPETITION|UNRESOLVABLE", rowc$Rule[1]))

# Broad secondary FWHM alone must NOT dismiss genuine competition (morph-v2.1).
r_wide_comp <- make_result(function(tr, pp) {
  for (i in seq_along(pp)) {
    ch <- match(c("A", "C", "G", "A", "T")[i], c("A", "C", "G", "T"))
    tr <- add_peak(tr, pp[i], ch, 220, 2L)
  }
  # Sharp-enough competing C summit at G@40, but wide shoulders (rel_fwhm > 0.50).
  for (dx in -6:6) {
    tr[40L + dx, 2] <- max(tr[40L + dx, 2], 150 * exp(-0.5 * (dx / 3.2)^2))
  }
  tr
})
feat_w <- pitax_site_morphology_features(r_wide_comp, 3L, params)
stopifnot(isTRUE(feat_w$secondary_exists), isTRUE(feat_w$secondary_aligned))
stopifnot(is.finite(feat_w$secondary_rel_fwhm), feat_w$secondary_rel_fwhm > 0.50)
stopifnot(identical(feat_w$artifact_class, "GENUINE_COMPETITION"))
r_wide_comp <- pitax_apply_site_decisions(r_wide_comp, params = list(engine = "v2"), commit_audit = FALSE)
roww <- r_wide_comp$site_review[r_wide_comp$site_review$Position == 3L, , drop = FALSE]
stopifnot(identical(roww$Review_state[1], "PENDING"))
stopifnot(identical(roww$Artifact_class[1], "GENUINE_COMPETITION"))

# Clear displaced primary (single apex, not neighbor-overlapping) must not PENDING for offset alone.
r_clear_disp <- make_result(function(tr, pp) {
  for (i in seq_along(pp)) {
    ch <- match(c("A", "C", "G", "A", "T")[i], c("A", "C", "G", "T"))
    # Shift only position 3 apex by +3 samples.
    center <- if (i == 3L) pp[i] + 3L else pp[i]
    tr <- add_peak(tr, center, ch, 220, 2L)
  }
  tr
})
feat_cd <- pitax_site_morphology_features(r_clear_disp, 3L, params)
stopifnot(identical(feat_cd$primary_resolution_class, "CLEAR_DISPLACED"))
stopifnot(is.finite(feat_cd$ab1_peak_coord), is.finite(feat_cd$detected_apex_coord))
stopifnot(feat_cd$ab1_peak_coord != feat_cd$detected_apex_coord)
r_clear_disp <- pitax_apply_site_decisions(r_clear_disp, params = list(engine = "v2"), commit_audit = FALSE)
rowcd <- r_clear_disp$site_review[r_clear_disp$site_review$Position == 3L, , drop = FALSE]
stopifnot(rowcd$Review_state[1] %in% c("RETAINED", "AUTO_RESOLVED"))
stopifnot(!identical(rowcd$Rule[1], "PEAK_CENTER_MISMATCH"))

# Poor same-channel separation (>=3 significant maxima) -> PENDING.
r_poor_sep <- make_result(function(tr, pp) {
  for (i in seq_along(pp)) {
    ch <- match(c("A", "C", "G", "A", "T")[i], c("A", "C", "G", "T"))
    tr <- add_peak(tr, pp[i], ch, 200, 2L)
  }
  # Extra G maxima near position 3 within one spacing.
  tr <- add_peak(tr, 40L - 8L, 3L, 180, 2L)
  tr <- add_peak(tr, 40L + 8L, 3L, 180, 2L)
  tr
})
feat_ps <- pitax_site_morphology_features(r_poor_sep, 3L, params)
stopifnot(identical(feat_ps$primary_resolution_class, "POOR_SEPARATION_SAME_CHANNEL"))
r_poor_sep <- pitax_apply_site_decisions(r_poor_sep, params = list(engine = "v2"), commit_audit = FALSE)
rowps <- r_poor_sep$site_review[r_poor_sep$site_review$Position == 3L, , drop = FALSE]
stopifnot(identical(rowps$Review_state[1], "PENDING"))
stopifnot(identical(rowps$Rule[1], "MORPH_POOR_SEPARATION"))

# Broad fluorescence / blob: wide flat secondary without sharp summit prominence.
r_blob <- make_result(function(tr, pp) {
  for (i in seq_along(pp)) {
    ch <- match(c("A", "C", "G", "A", "T")[i], c("A", "C", "G", "T"))
    tr <- add_peak(tr, pp[i], ch, 220, 2L)
  }
  # Flat elevated C across many samples around pos3.
  tr[30:50, 2] <- pmax(tr[30:50, 2], 120)
  tr
})
feat_b <- pitax_site_morphology_features(r_blob, 3L, params)
stopifnot(feat_b$artifact_class %in% c("BROAD_FLUORESCENCE", "BACKGROUND", "NEIGHBOR_SHOULDER", "CLEAN"))
r_blob <- pitax_apply_site_decisions(r_blob, params = list(engine = "v2"), commit_audit = FALSE)
# High intensity without genuine peak should not require PENDING solely from ratio.
rowb <- r_blob$site_review[r_blob$site_review$Position == 3L, , drop = FALSE]
if (identical(rowb$Artifact_class[1], "BROAD_FLUORESCENCE") ||
    identical(rowb$Rule[1], "MORPH_BROAD_BLOB") ||
    identical(rowb$Rule[1], "MORPH_BACKGROUND")) {
  stopifnot(rowb$Review_state[1] %in% c("AUTO_RESOLVED", "RETAINED"))
}

# Clusters: force several PENDING via ambiguous originals.
r_cl <- make_result(function(tr, pp) {
  for (i in seq_along(pp)) tr <- add_peak(tr, pp[i], 1L, 200, 2L)
  tr
})
r_cl$raw_seq <- "ANNAT"
r_cl$seq <- "ANNAT"
r_cl <- pitax_apply_site_decisions(r_cl, params = list(engine = "v2"), commit_audit = TRUE)
stopifnot(any(is.finite(r_cl$site_review$Cluster_id)))
built <- pitax_build_pending_clusters(r_cl$site_review, 1L, 5L)
stopifnot(nrow(built$clusters) >= 1L)
stopifnot(built$clusters$N[1] >= 2L)

# Regional skip audits each base; no bulk-confirm API.
before_pending <- sum(r_cl$site_review$Review_state == "PENDING")
stopifnot(before_pending >= 2L)
pos <- as.integer(r_cl$site_review$Position[r_cl$site_review$Review_state == "PENDING"])
r_cl2 <- pitax_site_review_apply_region(r_cl, pos, "SKIP_REGION")
stopifnot(all(r_cl2$site_review$Review_state[r_cl2$site_review$Position %in% pos] == "SKIPPED"))
err <- tryCatch(pitax_site_review_apply_region(r_cl, pos, "CONFIRM_ALL"), error = function(e) e)
stopifnot(inherits(err, "error"))

# Diagnostics helper on synthetic results.
diag <- pitax_site_decision_diagnostics(list(A = r_clean, B = r_comp))
stopifnot(is.data.frame(diag$per_sample), nrow(diag$per_sample) == 2L)
stopifnot(is.list(diag$rollup), diag$rollup$samples == 2L)
stopifnot("Quality_stratum" %in% names(diag$per_sample))
stopifnot("Mean_Q" %in% names(diag$per_sample))
stopifnot(is.data.frame(diag$by_stratum))
# Stratum helper
stopifnot(identical(pitax_quality_stratum(35, 36, 0.95, 0.7), "high"))
stopifnot(identical(pitax_quality_stratum(22, 22, 0.6, 0.1), "moderate"))
stopifnot(identical(pitax_quality_stratum(12, 10, 0.2, 0.0), "poor"))
# Engine compare
r_v1b <- pitax_apply_site_decisions(r_comp, params = list(engine = "v1"), commit_audit = FALSE)
r_v2b <- pitax_apply_site_decisions(r_comp, params = list(engine = "v2"), commit_audit = FALSE)
cmp <- pitax_compare_site_decision_engines(list(X = r_v1b), list(X = r_v2b))
stopifnot(is.data.frame(cmp), nrow(cmp) >= 1L, "Change" %in% names(cmp))

# v1 path still PENDING on centered intensity competition (regression).
r_v1 <- make_result(function(tr, pp) {
  for (i in seq_along(pp)) {
    ch <- match(c("A", "C", "G", "A", "T")[i], c("A", "C", "G", "T"))
    tr <- add_peak(tr, pp[i], ch, 200, 2L)
  }
  tr[40, ] <- c(100, 80, 5, 5)
  tr
})
r_v1$raw_seq <- "ACGAT"
r_v1 <- pitax_apply_site_decisions(r_v1, params = list(engine = "v1"), commit_audit = FALSE)
rowv <- r_v1$site_review[r_v1$site_review$Position == 3L, , drop = FALSE]
stopifnot(identical(rowv$Review_state[1], "PENDING"))
stopifnot(identical(as.character(r_v1$site_review_meta$engine), "v1"))

# Temporary software default is v1; v2 remains opt-in (scientific validation open).
stopifnot(identical(pitax_site_decision_settings()$engine, "v1"))
stopifnot(identical(pitax_morphology_algorithm_version(), "morph-v2.1"))

# Failed reads excluded from base-level run stats
r_fail <- r_clean
r_fail$summary$status <- "FAILED_TRIMMING"
r_fail$site_review <- r_clean$site_review
r_fail$site_review_meta <- r_clean$site_review_meta
run_st <- pitax_run_site_review_stats(list(OK = r_clean, BAD = r_fail))
stopifnot(identical(as.integer(run_st$samples), 2L))
stopifnot(identical(as.integer(run_st$samples_failed_excluded), 1L))
stopifnot(identical(as.integer(run_st$samples_included), 1L))
stopifnot(identical(as.integer(run_st$PENDING), as.integer(sum(r_clean$site_review$Review_state == "PENDING"))))

cat("site_decision_morphology_smoke: OK\n")
