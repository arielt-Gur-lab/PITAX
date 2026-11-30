# ============================================================
# PITAX site-decision engine (ported from SangerQC triage rules)
# ============================================================
# Active AB1 per-site triage after trimming. Never invents Phred/PCON values.
# Never auto-replaces a base with A/C/G/T from a secondary channel.
# PENDING sites are masked to N; RETAINED and AUTO_RESOLVED keep the original.
# ============================================================

pitax_site_decision_settings <- function(overrides = NULL) {
  params <- list(
    mott_error_cutoff = 0.05,
    min_length = 100L,
    review_below_q = 15L,
    secondary_signal_ratio = 0.33,
    mismatch_ratio = 1.10,
    min_mean_q = 20,
    min_q20_fraction = 0.70,
    center_half_window = 1L,
    severe_q = 8L,
    moderate_q = 15L,
    moderate_q_min_neighbor_median = 18L,
    center_secondary_hard_ratio = 0.52,
    low_q_secondary_hard_ratio = 0.34,
    medium_q_secondary_hard_ratio = 0.42,
    min_center_signal = 90,
    max_peak_offset_samples = 1L
  )
  if (is.list(overrides) && length(overrides)) {
    for (nm in names(overrides)) {
      if (!is.null(overrides[[nm]]) && length(overrides[[nm]])) params[[nm]] <- overrides[[nm]][1]
    }
  }
  params
}

empty_site_review <- function() {
  data.frame(
    Position = integer(),
    Original = character(),
    Automated = character(),
    Final = character(),
    Quality = numeric(),
    Secondary_base = character(),
    Ratio = numeric(),
    Legacy_ratio = numeric(),
    Peak_offset = integer(),
    Called_signal = numeric(),
    Alternate_signal = numeric(),
    Review_state = character(),
    Rule = character(),
    Reason = character(),
    stringsAsFactors = FALSE
  )
}

empty_site_review_meta <- function() {
  list(
    PENDING_initial = 0L,
    RETAINED_initial = 0L,
    AUTO_RESOLVED_initial = 0L,
    PCON_available = FALSE,
    PCON_status = "unavailable",
    applied_at = NA_character_,
    frozen = FALSE
  )
}

# Strict PCON decoder. Never silently pads or invents quality values.
# Returns list(ok, values, status, tag). values length always equals n when ok.
pitax_decode_pcon <- function(x, n, allow_tags = c("PCON.2", "PCON.1", "PCON")) {
  n <- as.integer(n)[1]
  if (!is.finite(n) || n < 1L) {
    return(list(ok = FALSE, values = numeric(), status = "invalid_length", tag = NA_character_))
  }
  if (is.null(x)) {
    return(list(ok = FALSE, values = rep(NA_real_, n), status = "missing", tag = NA_character_))
  }

  # Accept either a raw ABIF tag value or a pre-extracted numeric vector.
  q <- NULL
  tag <- NA_character_
  if (is.list(x) && !is.null(x$values)) {
    q <- x$values
    tag <- if (!is.null(x$tag)) as.character(x$tag)[1] else NA_character_
  } else if (is.raw(x)) {
    q <- as.integer(x)
    tag <- "raw"
  } else if (is.numeric(x)) {
    q <- as.numeric(x)
    tag <- "numeric"
  } else if (is.character(x) && length(x) == n && all(grepl("^[0-9]+$", x))) {
    q <- as.numeric(x)
    tag <- "character_digits"
  } else if (is.character(x) && length(x) == 1L) {
    q <- utf8ToInt(x)
    tag <- "character_bytes"
  } else {
    return(list(ok = FALSE, values = rep(NA_real_, n), status = "unsupported_format", tag = NA_character_))
  }

  if (length(q) == n + 1L) q <- q[seq_len(n)]
  if (length(q) != n) {
    return(list(ok = FALSE, values = rep(NA_real_, n), status = "length_mismatch", tag = tag))
  }
  if (any(!is.finite(q)) || any(q < 0 | q > 99)) {
    return(list(ok = FALSE, values = rep(NA_real_, n), status = "out_of_range_or_nonfinite", tag = tag))
  }
  list(ok = TRUE, values = as.numeric(q), status = "ok", tag = tag)
}

pitax_extract_pcon_from_result <- function(result) {
  n <- nchar(sanitize_dna(if (!is.null(result$raw_seq)) result$raw_seq else ""))
  if (n < 1L) {
    return(list(ok = FALSE, values = numeric(), status = "empty_sequence", tag = NA_character_))
  }
  detail <- if (is.list(result$ab1_evidence)) result$ab1_evidence$detail else NULL
  if (is.data.frame(detail) && "Basecaller_quality" %in% names(detail) && nrow(detail) >= n) {
    return(pitax_decode_pcon(detail$Basecaller_quality[seq_len(n)], n))
  }
  if (!is.null(result$quality) && length(result$quality)) {
    return(pitax_decode_pcon(result$quality, n))
  }
  pitax_decode_pcon(NULL, n)
}

# Modified Mott: maximum-scoring contiguous interval. Coordinates 1-based inclusive.
pitax_mott_trim <- function(q, cutoff = 0.05) {
  if (!length(q) || any(!is.finite(q))) return(c(NA_integer_, NA_integer_))
  score <- cutoff - 10^(-q / 10)
  running <- 0
  start_candidate <- 1L
  best_sum <- 0
  best_start <- NA_integer_
  best_end <- NA_integer_
  for (i in seq_along(score)) {
    running <- running + score[i]
    if (running > best_sum) {
      best_sum <- running
      best_start <- start_candidate
      best_end <- i
    }
    if (running < 0) {
      running <- 0
      start_candidate <- i + 1L
    }
  }
  c(best_start, best_end)
}

# Build A/C/G/T signal matrix from PITAX trace + channel_map.
pitax_signals_matrix <- function(result) {
  trace <- result$trace
  cmap <- result$channel_map
  if (is.null(trace) || !nrow(trace) || is.null(cmap)) return(NULL)
  bases <- c("A", "C", "G", "T")
  cols <- suppressWarnings(as.integer(unname(cmap[bases])))
  if (length(cols) != 4L || any(!is.finite(cols)) || any(cols < 1L | cols > ncol(trace))) return(NULL)
  mat <- trace[, cols, drop = FALSE]
  colnames(mat) <- bases
  mat
}

# Centered alternate/called inspection at one called base (SangerQC semantics).
pitax_trace_at_base <- function(signals, peak_1based, called_base, half_window = 1L,
                                mismatch_ratio = 1.10) {
  peak <- as.integer(peak_1based)[1]
  called_base <- toupper(as.character(called_base)[1])
  if (!(called_base %in% c("A", "C", "G", "T")) || is.null(signals) || !nrow(signals) ||
      !is.finite(peak) || peak < 1L || peak > nrow(signals)) {
    return(list(
      ratio = NA_real_, secondary_base = NA_character_,
      main = NA_real_, secondary = NA_real_, mismatch = FALSE,
      old_ratio = NA_real_, peak_offset = NA_integer_
    ))
  }
  half_window <- as.integer(half_window)[1]
  legacy_lo <- max(1L, peak - 2L)
  legacy_hi <- min(nrow(signals), peak + 2L)
  legacy <- apply(signals[legacy_lo:legacy_hi, , drop = FALSE], 2L, max)
  center <- signals[peak, ]
  main <- unname(as.numeric(center[called_base]))
  alternates <- center[names(center) != called_base]
  secondary_base <- names(which.max(alternates))[1]
  secondary <- as.numeric(max(alternates))
  ratio <- if (is.finite(main) && main > 0) secondary / main else Inf
  old_ratio <- if (is.finite(legacy[called_base]) && legacy[called_base] > 0) {
    max(legacy[names(legacy) != called_base]) / legacy[called_base]
  } else {
    Inf
  }
  call_signal <- signals[legacy_lo:legacy_hi, called_base]
  offset <- abs((legacy_lo + which.max(replace(call_signal, !is.finite(call_signal), -Inf)) - 1L) - peak)
  list(
    ratio = as.numeric(ratio),
    secondary_base = as.character(secondary_base),
    main = as.numeric(main),
    secondary = as.numeric(secondary),
    mismatch = is.finite(ratio) && ratio >= as.numeric(mismatch_ratio),
    old_ratio = as.numeric(old_ratio),
    peak_offset = as.integer(offset)
  )
}

# Full SangerQC per-site decision. pcon_ok must be TRUE to use quality-gated rules.
pitax_site_decision <- function(i, lo, hi, raw_bases, q, signal, params, pcon_ok = TRUE) {
  params <- pitax_site_decision_settings(params)
  i <- as.integer(i)[1]
  base <- toupper(as.character(raw_bases[i]))
  if (!(base %in% c("A", "C", "G", "T"))) {
    return(list(review = TRUE, reason = "AMBIGUOUS_ORIGINAL", rule = "ORIGINAL_AMBIGUOUS", state = "PENDING"))
  }
  if (!is.finite(signal$ratio) || !is.finite(signal$main) || signal$main < params$min_center_signal) {
    return(list(review = TRUE, reason = "WEAK_OR_MISSING_SIGNAL", rule = "CENTER_SIGNAL_INSUFFICIENT", state = "PENDING"))
  }
  if (is.finite(signal$peak_offset) && signal$peak_offset > params$max_peak_offset_samples) {
    return(list(review = TRUE, reason = "CALLED_PEAK_OFFSET", rule = "PEAK_CENTER_MISMATCH", state = "PENDING"))
  }
  if (is.finite(signal$ratio) && signal$ratio >= params$center_secondary_hard_ratio) {
    return(list(review = TRUE, reason = "OVERLAPPING_CHANNELS", rule = "CENTRAL_COMPETITION", state = "PENDING"))
  }

  if (!isTRUE(pcon_ok)) {
    # Signal hard-fails already returned PENDING above. Without valid PCON we
    # never invent Q, never claim SEVERE_Q / AUTO_RESOLVED, and never report a
    # quality-based decision. Legacy secondary competition that would need Q to
    # auto-resolve is deferred explicitly; otherwise retain the original call.
    legacy_secondary <- is.finite(signal$old_ratio) &&
      signal$old_ratio >= params$secondary_signal_ratio
    if (legacy_secondary) {
      return(list(
        review = TRUE, reason = "PCON_UNAVAILABLE", rule = "PCON_EVIDENCE_REQUIRED", state = "PENDING"
      ))
    }
    return(list(review = FALSE, reason = "", rule = "ORIGINAL_RETAINED_NO_PCON", state = "RETAINED"))
  }

  qi <- suppressWarnings(as.numeric(q[i]))
  if (!is.finite(qi)) {
    return(list(review = TRUE, reason = "PCON_UNAVAILABLE", rule = "PCON_EVIDENCE_REQUIRED", state = "PENDING"))
  }
  if (qi < params$severe_q) {
    return(list(review = TRUE, reason = "VERY_LOW_Q", rule = "SEVERE_Q", state = "PENDING"))
  }
  if (qi < params$moderate_q && is.finite(signal$ratio) && signal$ratio >= params$low_q_secondary_hard_ratio) {
    return(list(review = TRUE, reason = "LOW_Q_WITH_SECONDARY", rule = "COMBINED_EVIDENCE", state = "PENDING"))
  }
  if (qi < 25 && is.finite(signal$ratio) && signal$ratio >= params$medium_q_secondary_hard_ratio) {
    return(list(review = TRUE, reason = "MODERATE_Q_WITH_SECONDARY", rule = "COMBINED_EVIDENCE", state = "PENDING"))
  }
  nearby <- setdiff(seq.int(max(lo, i - 2L), min(hi, i + 2L)), i)
  neighbor_median <- if (length(nearby)) stats::median(as.numeric(q[nearby]), na.rm = TRUE) else 0
  if (!is.finite(neighbor_median)) neighbor_median <- 0
  if (qi < params$moderate_q && neighbor_median < params$moderate_q_min_neighbor_median) {
    return(list(review = TRUE, reason = "LOW_Q_UNSUPPORTED_BY_NEIGHBORS", rule = "LOCAL_Q_CONTEXT", state = "PENDING"))
  }
  legacy_issue <- (qi < params$moderate_q ||
    (is.finite(signal$old_ratio) && signal$old_ratio >= params$secondary_signal_ratio))
  if (legacy_issue) {
    return(list(
      review = FALSE, reason = "AUTO_RESOLVED_CENTERED_PEAK",
      rule = "CENTERED_SIGNAL_AND_LOCAL_CONTEXT", state = "AUTO_RESOLVED"
    ))
  }
  list(review = FALSE, reason = "", rule = "ORIGINAL_RETAINED", state = "RETAINED")
}

pitax_site_review_stats <- function(site_review, meta = NULL) {
  sr <- if (is.data.frame(site_review)) site_review else empty_site_review()
  meta <- if (is.list(meta)) meta else empty_site_review_meta()
  count_state <- function(st) sum(as.character(sr$Review_state) == st, na.rm = TRUE)
  retained <- count_state("RETAINED")
  auto_resolved <- count_state("AUTO_RESOLVED")
  pending <- count_state("PENDING")
  resolved <- count_state("RESOLVED")
  skipped <- count_state("SKIPPED")
  pending_initial <- suppressWarnings(as.integer(meta$PENDING_initial)[1])
  if (!is.finite(pending_initial)) pending_initial <- pending
  auto_initial <- suppressWarnings(as.integer(meta$AUTO_RESOLVED_initial)[1])
  if (!is.finite(auto_initial)) auto_initial <- auto_resolved
  denom <- auto_initial + pending_initial
  pct_avoided <- if (denom > 0) round(100 * auto_initial / denom, 1) else NA_real_
  list(
    RETAINED = as.integer(retained),
    AUTO_RESOLVED = as.integer(auto_resolved),
    PENDING = as.integer(pending),
    RESOLVED = as.integer(resolved),
    SKIPPED = as.integer(skipped),
    PENDING_initial = as.integer(pending_initial),
    RETAINED_initial = suppressWarnings(as.integer(meta$RETAINED_initial)[1]),
    AUTO_RESOLVED_initial = as.integer(auto_initial),
    pct_intervention_avoided = pct_avoided
  )
}

# Apply site decisions to a trimmed PITAX result. Does not mutate legacy projects
# unless the caller explicitly invokes this (fresh trim / confirmed rebuild).
pitax_apply_site_decisions <- function(result, settings = NULL, params = NULL, commit_audit = TRUE) {
  if (is.null(result) || !is.list(result)) return(result)
  params <- pitax_site_decision_settings(params)
  if (is.list(settings)) {
    # Allow site-decision overrides from project settings when present.
    sd_names <- names(pitax_site_decision_settings())
    ov <- settings[intersect(names(settings), sd_names)]
    if (length(ov)) params <- pitax_site_decision_settings(c(params, ov))
  }

  result <- ensure_curation_state(result)
  raw_chars <- strsplit(sanitize_dna(result$raw_seq), "")[[1]]
  n <- length(raw_chars)
  signals <- pitax_signals_matrix(result)
  peak_pos <- as.integer(result$peak_pos)
  pcon <- pitax_extract_pcon_from_result(result)
  pcon_ok <- isTRUE(pcon$ok)
  q <- if (pcon_ok) pcon$values else rep(NA_real_, n)

  lo <- suppressWarnings(as.integer(result$curation$trim_start)[1])
  hi <- suppressWarnings(as.integer(result$curation$trim_end)[1])
  if (!is.finite(lo) || !is.finite(hi) || lo < 1L || hi < lo || lo > n) {
    result$site_review <- empty_site_review()
    result$site_review_meta <- modifyList(empty_site_review_meta(), list(
      PCON_available = pcon_ok,
      PCON_status = pcon$status,
      applied_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
      frozen = TRUE
    ))
    return(result)
  }
  hi <- min(hi, n)
  keep <- seq.int(lo, hi)

  rows <- vector("list", length(keep))
  for (j in seq_along(keep)) {
    i <- keep[j]
    peak <- if (i <= length(peak_pos)) peak_pos[i] else NA_integer_
    signal <- pitax_trace_at_base(
      signals, peak, raw_chars[i], params$center_half_window, params$mismatch_ratio
    )
    decision <- pitax_site_decision(i, lo, hi, raw_chars, q, signal, params, pcon_ok = pcon_ok)
    original <- raw_chars[i]
    automated <- if (identical(decision$state, "PENDING")) "N" else original
    rows[[j]] <- data.frame(
      Position = i,
      Original = original,
      Automated = automated,
      Final = automated,
      Quality = if (pcon_ok) as.numeric(q[i]) else NA_real_,
      Secondary_base = if (is.null(signal$secondary_base) || is.na(signal$secondary_base)) "" else as.character(signal$secondary_base),
      Ratio = as.numeric(signal$ratio),
      Legacy_ratio = as.numeric(signal$old_ratio),
      Peak_offset = as.integer(signal$peak_offset),
      Called_signal = as.numeric(signal$main),
      Alternate_signal = as.numeric(signal$secondary),
      Review_state = as.character(decision$state),
      Rule = as.character(decision$rule),
      Reason = as.character(decision$reason),
      stringsAsFactors = FALSE
    )
  }
  site_review <- if (length(rows)) do.call(rbind, rows) else empty_site_review()
  rownames(site_review) <- NULL

  pending_idx <- which(site_review$Review_state == "PENDING")
  auto_edits <- empty_base_edits()
  if (length(pending_idx)) {
    auto_edits <- data.frame(
      Position = as.integer(site_review$Position[pending_idx]),
      Original = as.character(site_review$Original[pending_idx]),
      Edited = rep("N", length(pending_idx)),
      stringsAsFactors = FALSE
    )
    auto_edits <- auto_edits[order(auto_edits$Position), , drop = FALSE]
  }

  retained_n <- sum(site_review$Review_state == "RETAINED", na.rm = TRUE)
  auto_n <- sum(site_review$Review_state == "AUTO_RESOLVED", na.rm = TRUE)
  pending_n <- length(pending_idx)

  meta <- list(
    PENDING_initial = as.integer(pending_n),
    RETAINED_initial = as.integer(retained_n),
    AUTO_RESOLVED_initial = as.integer(auto_n),
    PCON_available = pcon_ok,
    PCON_status = pcon$status,
    applied_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    frozen = TRUE
  )

  # Install automated N-masks as the automatic curation baseline so Reset and
  # shared Undo/Redo stay consistent with Quick Review / advanced inspection.
  # Fresh automation keeps revision 0 (not manual); audit rows are informational.
  snap <- curation_snapshot(result)
  snap$base_edits <- auto_edits
  snap$reviewed_positions <- integer()
  result <- curation_restore_snapshot(result, snap, settings)
  result <- curation_rebuild(result, settings)
  result$curation$auto_base_edits <- auto_edits
  result$curation$auto_seq <- if (!is.null(result$seq)) as.character(result$seq) else ""
  result$curation$auto_trim_start <- result$curation$trim_start
  result$curation$auto_trim_end <- result$curation$trim_end
  result$curation$revision <- 0L
  result$curation$undo_stack <- list()
  result$curation$redo_stack <- list()
  if (!is.null(result$summary) && nrow(result$summary)) {
    result$summary$auto_trimmed_length <- nchar(result$curation$auto_seq)
    result$summary$manual_curation <- "No"
    result$summary$curation_revision <- 0L
    result$summary$manual_base_edits <- nrow(auto_edits)
    result$curation$auto_status <- if (!is.null(result$summary$status)) as.character(result$summary$status[1]) else "OK"
  }

  if (isTRUE(commit_audit) && nrow(auto_edits)) {
    action_rows <- data.frame(
      Timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
      Transaction_ID = paste0("auto-site-", format(Sys.time(), "%Y%m%d%H%M%S")),
      Revision = 0L,
      Action = rep("AUTO_MASK_N", nrow(auto_edits)),
      Position = auto_edits$Position,
      Before = auto_edits$Original,
      After = auto_edits$Edited,
      Method = "Automated site decision",
      Evidence = site_review$Rule[match(auto_edits$Position, site_review$Position)],
      Details = site_review$Reason[match(auto_edits$Position, site_review$Position)],
      stringsAsFactors = FALSE
    )
    result$curation$audit_log <- rbind(result$curation$audit_log, action_rows)
  }

  result$site_review <- site_review
  result$site_review_meta <- meta
  result$quality <- if (pcon_ok) q else NULL
  result
}

# Record a manual Quick Review / advanced decision onto shared site_review + curation.
pitax_site_review_apply_decision <- function(result, position, action, new_base = NULL, settings = NULL) {
  result <- ensure_curation_state(result)
  pos <- as.integer(position)[1]
  action <- toupper(as.character(action)[1])
  if (!is.data.frame(result$site_review) || !nrow(result$site_review)) {
    stop("No site_review table on result.", call. = FALSE)
  }
  idx <- which(result$site_review$Position == pos)
  if (!length(idx)) stop("Position not in site_review.", call. = FALSE)
  idx <- idx[1]
  original <- as.character(result$site_review$Original[idx])

  if (identical(action, "SKIP") || identical(action, "S")) {
    # Enter/Skip: remain N and unresolved.
    result$site_review$Review_state[idx] <- "SKIPPED"
    result$site_review$Final[idx] <- "N"
    snap <- curation_set_base_snapshot(result, pos, "N")
    if (is.null(snap)) return(result)
    # Keep skip out of "reviewed" success path conceptually, but record position.
    rows <- data.frame(
      Action = "SKIP_UNRESOLVED", Position = pos, Before = original, After = "N",
      Method = "Quick Review", Evidence = "SKIP", Details = "Skipped; remains N and unresolved",
      stringsAsFactors = FALSE
    )
    result <- curation_commit(result, snap, rows, settings = settings, label = paste0("Skip position ", pos))
    return(result)
  }

  if (identical(action, "CONFIRM") || identical(action, "O") || identical(action, "ORIGINAL")) {
    new_base <- original
    state <- "RESOLVED"
    label <- paste0("Confirm original at ", pos)
    method_detail <- "CONFIRM_ORIGINAL"
  } else if (identical(action, "IUPAC") || identical(action, "I")) {
    sec <- as.character(result$site_review$Secondary_base[idx])
    new_base <- if (!is.null(new_base) && nzchar(as.character(new_base)[1])) {
      toupper(as.character(new_base)[1])
    } else {
      iupac_for_pair(original, sec)
    }
    if (is.null(new_base) || is.na(new_base) || !nzchar(new_base)) {
      stop("No valid IUPAC code for this site.", call. = FALSE)
    }
    state <- "RESOLVED"
    label <- paste0("IUPAC at ", pos)
    method_detail <- "IUPAC"
  } else {
    new_base <- toupper(as.character(if (!is.null(new_base)) new_base else action)[1])
    if (!new_base %in% pitax_iupac_call_codes()) stop("Invalid base assignment.", call. = FALSE)
    state <- "RESOLVED"
    label <- paste0("Assign ", new_base, " at ", pos)
    method_detail <- "ASSIGN"
  }

  snap <- curation_set_base_snapshot(result, pos, new_base)
  if (is.null(snap)) stop("Could not build curation snapshot.", call. = FALSE)
  rows <- data.frame(
    Action = "BASE_EDIT", Position = pos, Before = original, After = new_base,
    Method = "Quick Review", Evidence = method_detail, Details = label,
    stringsAsFactors = FALSE
  )
  result <- curation_commit(result, snap, rows, settings = settings, label = label)
  result$site_review$Final[idx] <- new_base
  result$site_review$Review_state[idx] <- state
  result
}

# After shared Undo/Redo, realign Final/Review_state with curated bases without
# inventing new automation. Frozen *_initial meta is never changed here.
pitax_resync_site_review_states <- function(result) {
  result <- ensure_curation_state(result)
  sr <- result$site_review
  if (!is.data.frame(sr) || !nrow(sr)) return(result)
  chars <- curated_raw_calls(result)
  for (i in seq_len(nrow(sr))) {
    pos <- as.integer(sr$Position[i])
    if (!is.finite(pos) || pos < 1L || pos > length(chars)) next
    final <- as.character(chars[pos])
    sr$Final[i] <- final
    state <- as.character(sr$Review_state[i])
    if (state %in% c("RETAINED", "AUTO_RESOLVED")) next
    automated <- as.character(sr$Automated[i])
    original <- as.character(sr$Original[i])
    if (identical(final, automated) && identical(automated, "N") && !identical(original, "N")) {
      sr$Review_state[i] <- "PENDING"
    } else if (!identical(final, automated) || identical(final, original)) {
      sr$Review_state[i] <- "RESOLVED"
    }
  }
  result$site_review <- sr
  result
}

# Aggregate run-level intervention stats across results. RETAINED and AUTO_RESOLVED stay separate.
pitax_run_site_review_stats <- function(results) {
  empty <- list(
    RETAINED = 0L, AUTO_RESOLVED = 0L, PENDING = 0L, RESOLVED = 0L, SKIPPED = 0L,
    PENDING_initial = 0L, RETAINED_initial = 0L, AUTO_RESOLVED_initial = 0L,
    pct_intervention_avoided = NA_real_, samples = 0L
  )
  if (is.null(results) || !length(results)) return(empty)
  totals <- empty
  for (nm in names(results)) {
    r <- results[[nm]]
    st <- pitax_site_review_stats(r$site_review, r$site_review_meta)
    for (k in c("RETAINED", "AUTO_RESOLVED", "PENDING", "RESOLVED", "SKIPPED",
                "PENDING_initial", "RETAINED_initial", "AUTO_RESOLVED_initial")) {
      v <- suppressWarnings(as.integer(st[[k]])[1])
      if (is.finite(v)) totals[[k]] <- as.integer(totals[[k]] + v)
    }
    totals$samples <- as.integer(totals$samples + 1L)
  }
  denom <- totals$AUTO_RESOLVED_initial + totals$PENDING_initial
  totals$pct_intervention_avoided <- if (denom > 0) {
    round(100 * totals$AUTO_RESOLVED_initial / denom, 1)
  } else {
    NA_real_
  }
  totals
}

# Build cross-sample PENDING queue for Quick Review (no wrap semantics here).
pitax_build_pending_queue <- function(results) {
  empty <- data.frame(
    Sample = character(), Position = integer(), Original = character(),
    Automated = character(), Reason = character(), Rule = character(),
    Secondary_base = character(), Ratio = numeric(), Quality = numeric(),
    stringsAsFactors = FALSE
  )
  if (is.null(results) || !length(results)) return(empty)
  parts <- lapply(names(results), function(nm) {
    sr <- results[[nm]]$site_review
    if (!is.data.frame(sr) || !nrow(sr)) return(NULL)
    pending <- sr[sr$Review_state == "PENDING", , drop = FALSE]
    if (!nrow(pending)) return(NULL)
    data.frame(
      Sample = nm,
      Position = as.integer(pending$Position),
      Original = as.character(pending$Original),
      Automated = as.character(pending$Automated),
      Reason = as.character(pending$Reason),
      Rule = as.character(pending$Rule),
      Secondary_base = as.character(pending$Secondary_base),
      Ratio = as.numeric(pending$Ratio),
      Quality = as.numeric(pending$Quality),
      stringsAsFactors = FALSE
    )
  })
  parts <- Filter(Negate(is.null), parts)
  if (!length(parts)) return(empty)
  out <- do.call(rbind, parts)
  rownames(out) <- NULL
  out
}
