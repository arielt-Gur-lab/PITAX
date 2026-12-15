# ============================================================
# PITAX site-decision engine (ported from SangerQC triage rules)
# ============================================================
# Active AB1 per-site triage after trimming. Never invents Phred/PCON values.
# Never auto-replaces a base with A/C/G/T from a secondary channel.
# PENDING sites are masked to N; RETAINED and AUTO_RESOLVED keep the original.
# ============================================================

# Canonical site-decision engine ids. sqc050 = SangerQC v0.5.0 rule pack.
pitax_site_decision_engine_ids <- function() c("sqc050", "v1", "v2")

pitax_normalize_site_decision_engine <- function(engine, default = "sqc050") {
  eng <- as.character(engine)[1]
  if (!length(eng) || !nzchar(eng) || is.na(eng)) return(as.character(default)[1])
  if (eng %in% pitax_site_decision_engine_ids()) return(eng)
  as.character(default)[1]
}

pitax_site_decision_settings <- function(overrides = NULL) {
  params <- list(
    # Software default: SangerQC 0.5.0 independent-apex triage (v3.12.0).
    # Legacy v1 intensity triage and opt-in v2 morph-v2.2 remain selectable.
    engine = "sqc050",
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
    max_peak_offset_samples = 1L,
    # --- SangerQC 0.5.0 independent secondary-apex thresholds ---
    secondary_apex_radius = 2L,
    secondary_flank_radius = 4L,
    secondary_prominence_ratio = 1.12,
    secondary_coincident_min_ratio = 0.60,
    secondary_low_q_min_ratio = 0.52,
    secondary_high_q_min_ratio = 0.80,
    primary_dominance_ratio = 1.25,
    central_low_q_review_below = 22L,
    max_reviews_before_read_quarantine = 30L,
    max_review_fraction_before_quarantine = 0.08,
    # --- v2 morphology thresholds (starting points; tune after diagnostics) ---
    morph_baseline_spacing_factor = 1.5,
    morph_core_spacing_factor = 0.25,
    morph_min_prominence = 0.22,
    morph_max_rel_fwhm = 0.50,
    morph_align_tol_bases = 0.35,
    morph_neighbor_closer_factor = 0.85,
    morph_bc_ratio_competition = 0.48,
    morph_bc_ratio_background = 0.22,
    morph_min_primary_bc = 60,
    morph_broad_rel_fwhm = 0.85,
    morph_broad_max_prominence = 0.12,
    morph_region_window = 5L,
    morph_region_noise_fraction = 0.55,
    morph_degraded_pending_density = 0.25,
    morph_degraded_min_span = 12L,
    cluster_gap_max = 1L
  )
  if (is.list(overrides) && length(overrides)) {
    for (nm in names(overrides)) {
      if (!is.null(overrides[[nm]]) && length(overrides[[nm]])) params[[nm]] <- overrides[[nm]][1]
    }
  }
  params$engine <- pitax_normalize_site_decision_engine(params$engine, default = "sqc050")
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
    Initial_state = character(),
    Rule = character(),
    Reason = character(),
    Artifact_class = character(),
    Baseline_primary = numeric(),
    Baseline_secondary = numeric(),
    Primary_bc = numeric(),
    Secondary_bc = numeric(),
    Ratio_bc = numeric(),
    Primary_prominence = numeric(),
    Secondary_prominence = numeric(),
    Primary_rel_fwhm = numeric(),
    Secondary_rel_fwhm = numeric(),
    Secondary_aligned = logical(),
    Secondary_exists = logical(),
    Neighbor_interference = logical(),
    Regional_noise = numeric(),
    Cluster_id = integer(),
    AB1_peak_coord = integer(),
    Detected_apex_coord = integer(),
    Primary_resolution_class = character(),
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
    frozen = FALSE,
    engine = "sqc050",
    algorithm_version = NA_character_,
    resequence_flag = FALSE,
    resequence_reason = NA_character_,
    complex_trace_quarantine = FALSE,
    read_status = NA_character_
  )
}

# Morphology rule pack version (numeric thresholds unchanged; decision rules evolve).
pitax_morphology_algorithm_version <- function() "morph-v2.2"

# SangerQC 0.5.0 independent-apex rule pack version.
pitax_sangerqc_algorithm_version <- function() "sangerqc-0.5.0"

# Review-forcing primary resolution classes (v2).
pitax_primary_resolution_review_classes <- function() {
  c(
    "MISSING_PRIMARY_APEX",
    "POOR_SEPARATION_SAME_CHANNEL",
    "DISPLACED_NEIGHBOR_OVERLAP",
    "SYSTEMATIC_REGIONAL_DISPLACEMENT"
  )
}

# Count interior local maxima whose height is >= min_rel_height * peak height.
pitax_count_significant_local_maxima <- function(vals, min_rel_height = 0.55) {
  if (length(vals) < 3L) return(0L)
  finite <- is.finite(vals)
  if (!any(finite)) return(0L)
  peak_h <- max(vals[finite])
  if (!is.finite(peak_h) || peak_h <= 0) return(0L)
  thr <- as.numeric(min_rel_height)[1] * peak_h
  n <- 0L
  for (i in 2:(length(vals) - 1L)) {
    if (!finite[i]) next
    if (vals[i] >= vals[i - 1L] && vals[i] >= vals[i + 1L] &&
        vals[i] > min(vals[i - 1L], vals[i + 1L]) &&
        vals[i] >= thr) {
      n <- n + 1L
    }
  }
  as.integer(n)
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

# Centered alternate/called inspection at one called base (legacy SangerQC / v1).
pitax_trace_at_base <- function(signals, peak_1based, called_base, half_window = 1L,
                                mismatch_ratio = 1.10) {
  peak <- as.integer(peak_1based)[1]
  called_base <- toupper(as.character(called_base)[1])
  if (!(called_base %in% c("A", "C", "G", "T")) || is.null(signals) || !nrow(signals) ||
      !is.finite(peak) || peak < 1L || peak > nrow(signals)) {
    return(list(
      ratio = NA_real_, secondary_base = NA_character_,
      main = NA_real_, secondary = NA_real_, mismatch = FALSE,
      old_ratio = NA_real_, peak_offset = NA_integer_,
      secondary_peak_supported = FALSE, alternate_apex_offset = NA_integer_,
      alternate_prominence = NA_real_, primary_dominance = FALSE,
      attributable_to_neighbor = FALSE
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
    peak_offset = as.integer(offset),
    secondary_peak_supported = FALSE,
    alternate_apex_offset = NA_integer_,
    alternate_prominence = NA_real_,
    primary_dominance = FALSE,
    attributable_to_neighbor = FALSE
  )
}

# SangerQC 0.5.0 trace morphology: independent co-centered alternate apex required.
# High same-coordinate cross-channel intensity alone is not a competing peak.
pitax_trace_at_base_sqc050 <- function(signals, peak_1based, called_base,
                                       params = NULL,
                                       neighbor_peaks = integer(),
                                       neighbor_bases = character()) {
  params <- pitax_site_decision_settings(params)
  base <- pitax_trace_at_base(
    signals, peak_1based, called_base,
    half_window = params$center_half_window,
    mismatch_ratio = params$mismatch_ratio
  )
  peak <- as.integer(peak_1based)[1]
  called_base <- toupper(as.character(called_base)[1])
  if (!(called_base %in% c("A", "C", "G", "T")) || is.null(signals) || !nrow(signals) ||
      !is.finite(peak) || peak < 1L || peak > nrow(signals) ||
      is.na(base$secondary_base) || !nzchar(as.character(base$secondary_base)[1])) {
    return(base)
  }
  alt <- as.character(base$secondary_base)[1]
  if (!(alt %in% colnames(signals))) return(base)
  radius <- as.integer(params$secondary_apex_radius)[1]
  flank <- as.integer(params$secondary_flank_radius)[1]
  if (!is.finite(radius) || radius < 1L) radius <- 2L
  if (!is.finite(flank) || flank < 1L) flank <- 4L
  n <- nrow(signals)
  near <- seq.int(max(1L, peak - radius), min(n, peak + radius))
  alt_vals <- as.numeric(signals[near, alt])
  alt_apex <- near[which.max(replace(alt_vals, !is.finite(alt_vals), -Inf))]
  alt_height <- as.numeric(signals[alt_apex, alt])
  outer_left <- max(1L, alt_apex - flank)
  outer_right <- min(n, alt_apex + flank)
  neighbor_peaks <- as.integer(neighbor_peaks)
  neighbor_bases <- toupper(as.character(neighbor_bases))
  neighbor_called <- length(neighbor_peaks) == length(neighbor_bases) &&
    length(neighbor_peaks) > 0L &&
    any(neighbor_bases == alt &
          is.finite(neighbor_peaks) &
          abs(alt_apex - neighbor_peaks) <= abs(alt_apex - peak))
  support <- !neighbor_called &&
    outer_left < alt_apex && outer_right > alt_apex &&
    is.finite(alt_height) &&
    alt_height >= as.numeric(params$secondary_prominence_ratio) *
      max(as.numeric(signals[outer_left, alt]), as.numeric(signals[outer_right, alt]), na.rm = TRUE) &&
    abs(alt_apex - peak) <= radius &&
    is.finite(base$ratio) && base$ratio >= 0.15
  prominence <- alt_height / max(1, as.numeric(signals[outer_left, alt]),
                                 as.numeric(signals[outer_right, alt]), na.rm = TRUE)
  legacy_lo <- max(1L, peak - 2L)
  legacy_hi <- min(n, peak + 2L)
  main_apex <- max(as.numeric(signals[legacy_lo:legacy_hi, called_base]), na.rm = TRUE)
  alternate_apex <- max(as.numeric(signals[legacy_lo:legacy_hi, alt]), na.rm = TRUE)
  primary_dominance <- is.finite(main_apex) && main_apex > 0 &&
    (main_apex / max(1, alternate_apex)) >= as.numeric(params$primary_dominance_ratio)
  base$secondary_peak_supported <- isTRUE(support)
  base$alternate_apex_offset <- as.integer(alt_apex - peak)
  base$alternate_prominence <- as.numeric(prominence)
  base$primary_dominance <- isTRUE(primary_dominance)
  base$attributable_to_neighbor <- isTRUE(neighbor_called)
  base
}

# Local peak spacing (trace samples) from neighbor peak_pos; full-trace only.
pitax_local_peak_spacing <- function(peak_pos, i) {
  peak_pos <- as.integer(peak_pos)
  i <- as.integer(i)[1]
  n <- length(peak_pos)
  if (!is.finite(i) || i < 1L || i > n || !is.finite(peak_pos[i])) return(12)
  gaps <- c()
  if (i > 1L && is.finite(peak_pos[i - 1L])) gaps <- c(gaps, abs(peak_pos[i] - peak_pos[i - 1L]))
  if (i < n && is.finite(peak_pos[i + 1L])) gaps <- c(gaps, abs(peak_pos[i + 1L] - peak_pos[i]))
  if (!length(gaps)) return(12)
  sp <- suppressWarnings(as.numeric(stats::median(gaps)))
  if (!is.finite(sp) || sp < 2) 12 else sp
}

# Half-max contiguous width around a summit index within a channel vector.
pitax_channel_fwhm_samples <- function(vals, summit_k) {
  if (!length(vals) || !is.finite(summit_k) || summit_k < 1L || summit_k > length(vals)) return(NA_real_)
  signal <- as.numeric(vals[summit_k])
  if (!is.finite(signal) || signal <= 0) return(NA_real_)
  half <- signal / 2
  finite <- is.finite(vals)
  left <- summit_k
  while (left > 1L && finite[left - 1L] && vals[left - 1L] >= half) left <- left - 1L
  right <- summit_k
  while (right < length(vals) && finite[right + 1L] && vals[right + 1L] >= half) right <- right + 1L
  as.numeric(right - left + 1L)
}

pitax_channel_prominence <- function(vals, summit_k) {
  if (!length(vals) || !is.finite(summit_k) || summit_k < 1L || summit_k > length(vals)) return(NA_real_)
  signal <- as.numeric(vals[summit_k])
  if (!is.finite(signal) || signal <= 0) return(NA_real_)
  left <- if (summit_k > 1L) suppressWarnings(min(vals[seq_len(summit_k)], na.rm = TRUE)) else signal
  right <- if (summit_k < length(vals)) {
    suppressWarnings(min(vals[seq.int(summit_k, length(vals))], na.rm = TRUE))
  } else {
    signal
  }
  if (!is.finite(left)) left <- signal
  if (!is.finite(right)) right <- signal
  max(0, (signal - max(left, right)) / signal)
}

# Find interior local maximum index in vals; NA if none.
pitax_local_summit_index <- function(vals) {
  if (length(vals) < 3L) return(NA_integer_)
  finite <- is.finite(vals)
  if (!any(finite)) return(NA_integer_)
  work <- vals
  work[!finite] <- -Inf
  k <- which.max(work)[1]
  if (!is.finite(k) || k <= 1L || k >= length(vals)) return(NA_integer_)
  if (!(work[k] >= work[k - 1L] && work[k] >= work[k + 1L])) return(NA_integer_)
  as.integer(k)
}

# Ownership interval for the current AB1 call using neighbor midpoints / spacing.
# Prevents attributing a stronger neighboring same-channel summit to this base.
pitax_primary_ownership_bounds <- function(peak, left_peak, right_peak, spacing, n_trace) {
  peak <- as.integer(peak)[1]
  spacing <- as.numeric(spacing)[1]
  if (!is.finite(spacing) || spacing < 2) spacing <- 12
  n_trace <- as.integer(n_trace)[1]
  left_bound <- if (is.finite(left_peak)) {
    as.integer(floor((as.integer(left_peak)[1] + peak) / 2))
  } else {
    max(1L, peak - as.integer(round(spacing)))
  }
  right_bound <- if (is.finite(right_peak)) {
    as.integer(ceiling((peak + as.integer(right_peak)[1]) / 2))
  } else {
    min(n_trace, peak + as.integer(round(spacing)))
  }
  left_bound <- max(1L, min(left_bound, peak))
  right_bound <- min(n_trace, max(right_bound, peak))
  list(left = as.integer(left_bound), right = as.integer(right_bound))
}

# True when candidate apex is strictly closer to a neighbor AB1 than to this peak.
pitax_apex_closer_to_neighbor <- function(apex, peak, left_peak, right_peak) {
  if (!is.finite(apex) || !is.finite(peak)) return(FALSE)
  d_here <- abs(as.numeric(apex) - as.numeric(peak))
  d_left <- if (is.finite(left_peak)) abs(as.numeric(apex) - as.numeric(left_peak)) else Inf
  d_right <- if (is.finite(right_peak)) abs(as.numeric(apex) - as.numeric(right_peak)) else Inf
  is.finite(min(d_left, d_right)) && min(d_left, d_right) < d_here
}

# Position-aware primary apex: prefer a convincing local/owned summit for THIS
# basecall. Expand beyond the align window only when the local peak is missing
# or insufficient; never prefer a neighboring same-channel summit.
pitax_attribute_primary_apex <- function(channel_vals, peak, left_peak, right_peak,
                                         spacing, apex_local, apex_wide,
                                         min_local_rel = 0.55) {
  peak <- as.integer(peak)[1]
  n <- length(channel_vals)
  bounds <- pitax_primary_ownership_bounds(peak, left_peak, right_peak, spacing, n)
  own_lo <- bounds$left
  own_hi <- bounds$right
  own_idx <- seq.int(own_lo, own_hi)
  own_vals <- as.numeric(channel_vals[own_idx])
  at_peak <- as.numeric(channel_vals[peak])
  if (!is.finite(at_peak)) at_peak <- 0

  owned <- function(apex) {
    is.finite(apex) && apex >= own_lo && apex <= own_hi &&
      !pitax_apex_closer_to_neighbor(apex, peak, left_peak, right_peak)
  }
  convincing <- function(apex) {
    if (!is.finite(apex)) return(FALSE)
    h <- as.numeric(channel_vals[apex])
    if (!is.finite(h) || h <= 0) return(FALSE)
    # Local apex must not be a trivial shoulder relative to the AB1 sample.
    if (is.finite(at_peak) && at_peak > 0 && h < as.numeric(min_local_rel) * at_peak) {
      return(FALSE)
    }
    TRUE
  }

  # 1) Prefer align-window local summit when it belongs to this base.
  if (owned(apex_local) && convincing(apex_local)) {
    return(list(
      detected_apex = as.integer(apex_local),
      ownership_left = own_lo, ownership_right = own_hi,
      attribution = "local_owned"
    ))
  }

  # 2) Best interior summit inside the ownership interval (neighbor midpoints).
  own_summit_k <- pitax_local_summit_index(own_vals)
  own_apex <- if (is.finite(own_summit_k)) own_idx[own_summit_k] else NA_integer_
  if (owned(own_apex) && convincing(own_apex)) {
    return(list(
      detected_apex = as.integer(own_apex),
      ownership_left = own_lo, ownership_right = own_hi,
      attribution = "ownership_summit"
    ))
  }
  # Edge-safe: argmax inside ownership if it is not closer to a neighbor.
  if (length(own_vals) && any(is.finite(own_vals))) {
    work <- own_vals
    work[!is.finite(work)] <- -Inf
    k_max <- which.max(work)[1]
    cand <- own_idx[k_max]
    if (owned(cand) && convincing(cand)) {
      return(list(
        detected_apex = as.integer(cand),
        ownership_left = own_lo, ownership_right = own_hi,
        attribution = "ownership_argmax"
      ))
    }
  }

  # 3) Fall back to AB1 coordinate when the called sample itself is usable.
  if (is.finite(at_peak) && at_peak > 0) {
    return(list(
      detected_apex = as.integer(peak),
      ownership_left = own_lo, ownership_right = own_hi,
      attribution = "ab1_fallback"
    ))
  }

  # 4) Wider summit only when local/owned evidence is missing - reject neighbor theft.
  if (owned(apex_wide) && convincing(apex_wide)) {
    return(list(
      detected_apex = as.integer(apex_wide),
      ownership_left = own_lo, ownership_right = own_hi,
      attribution = "wide_owned"
    ))
  }
  if (is.finite(apex_wide) && !pitax_apex_closer_to_neighbor(apex_wide, peak, left_peak, right_peak) &&
      convincing(apex_wide)) {
    return(list(
      detected_apex = as.integer(apex_wide),
      ownership_left = own_lo, ownership_right = own_hi,
      attribution = "wide_non_neighbor"
    ))
  }

  list(
    detected_apex = NA_integer_,
    ownership_left = own_lo, ownership_right = own_hi,
    attribution = "missing"
  )
}

# Full-trace morphology features for one called base. Display y-scale is ignored.
pitax_site_morphology_features <- function(result, position, params = NULL) {
  params <- pitax_site_decision_settings(params)
  empty <- list(
    ok = FALSE,
    primary_base = NA_character_, secondary_base = NA_character_,
    baseline_primary = NA_real_, baseline_secondary = NA_real_,
    primary_raw = NA_real_, secondary_raw = NA_real_,
    primary_bc = NA_real_, secondary_bc = NA_real_, ratio_bc = NA_real_,
    ratio_raw = NA_real_,
    primary_prominence = NA_real_, secondary_prominence = NA_real_,
    primary_rel_fwhm = NA_real_, secondary_rel_fwhm = NA_real_,
    secondary_exists = FALSE, secondary_aligned = FALSE,
    neighbor_interference = FALSE, peak_offset = NA_integer_,
    spacing = NA_real_, artifact_class = "UNRESOLVABLE_NOISE",
    ab1_peak_coord = NA_integer_, detected_apex_coord = NA_integer_,
    primary_resolution_class = "MISSING_PRIMARY_APEX",
    significant_primary_maxima = 0L
  )
  position <- as.integer(position)[1]
  signals <- pitax_signals_matrix(result)
  peak_pos <- as.integer(result$peak_pos)
  raw_chars <- strsplit(sanitize_dna(if (!is.null(result$raw_seq)) result$raw_seq else ""), "")[[1]]
  if (is.null(signals) || !is.finite(position) || position < 1L || position > length(raw_chars) ||
      position > length(peak_pos) || !is.finite(peak_pos[position])) {
    return(empty)
  }
  called <- toupper(as.character(raw_chars[position]))
  if (!(called %in% c("A", "C", "G", "T"))) {
    empty$primary_base <- called
    empty$artifact_class <- "UNRESOLVABLE_NOISE"
    return(empty)
  }
  peak <- as.integer(peak_pos[position])
  spacing <- pitax_local_peak_spacing(peak_pos, position)
  half_win <- max(3L, as.integer(round(spacing * as.numeric(params$morph_baseline_spacing_factor))))
  lo <- max(1L, peak - half_win)
  hi <- min(nrow(signals), peak + half_win)
  idx <- seq.int(lo, hi)
  core_r <- max(1L, as.integer(round(spacing * as.numeric(params$morph_core_spacing_factor))))
  # Competition / secondary summit must be searched near THIS call only so
  # neighboring bases of other dyes are not treated as competing peaks.
  align_r <- max(1L, as.integer(round(spacing * as.numeric(params$morph_align_tol_bases))))
  local_lo <- max(1L, peak - align_r)
  local_hi <- min(nrow(signals), peak + align_r)
  local_idx <- seq.int(local_lo, local_hi)

  channel_feats <- lapply(colnames(signals), function(ch) {
    vals_wide <- as.numeric(signals[idx, ch])
    core_mask <- abs(idx - peak) <= core_r
    baseline_vals <- vals_wide[!core_mask & is.finite(vals_wide)]
    baseline <- if (length(baseline_vals)) stats::median(baseline_vals) else 0
    if (!is.finite(baseline) || baseline < 0) baseline <- 0
    raw_at_peak <- as.numeric(signals[peak, ch])
    if (!is.finite(raw_at_peak)) raw_at_peak <- 0

    vals_local <- as.numeric(signals[local_idx, ch])
    summit_k_local <- pitax_local_summit_index(vals_local)
    summit_trace <- if (is.finite(summit_k_local)) local_idx[summit_k_local] else NA_integer_
    summit_raw <- if (is.finite(summit_k_local)) as.numeric(vals_local[summit_k_local]) else raw_at_peak
    exists_local <- is.finite(summit_k_local)
    prom <- if (is.finite(summit_k_local)) pitax_channel_prominence(vals_local, summit_k_local) else 0
    fwhm <- if (is.finite(summit_k_local)) pitax_channel_fwhm_samples(vals_local, summit_k_local) else NA_real_
    rel_fwhm <- if (is.finite(fwhm) && spacing > 0) fwhm / spacing else NA_real_

    # Wide-window summit used for displacement apex + neighbor-shoulder detection.
    summit_k_wide <- pitax_local_summit_index(vals_wide)
    wide_trace <- if (is.finite(summit_k_wide)) idx[summit_k_wide] else NA_integer_
    wide_summit_raw <- if (is.finite(summit_k_wide)) as.numeric(vals_wide[summit_k_wide]) else NA_real_

    list(
      channel = ch, baseline = baseline, raw_at_peak = raw_at_peak, summit_raw = summit_raw,
      summit_trace = summit_trace, exists = exists_local,
      prominence = prom, rel_fwhm = rel_fwhm,
      offset_trace = if (is.finite(summit_trace)) as.numeric(summit_trace - peak) else NA_real_,
      wide_summit_trace = wide_trace,
      wide_summit_raw = wide_summit_raw
    )
  })
  names(channel_feats) <- colnames(signals)

  primary <- channel_feats[[called]]
  others <- channel_feats[setdiff(names(channel_feats), called)]
  # Prefer secondary by baseline-corrected LOCAL summit / raw-at-peak.
  sec_scores <- vapply(others, function(f) {
    bc <- f$raw_at_peak - f$baseline
    if (isTRUE(f$exists) && is.finite(f$summit_raw)) {
      bc <- max(bc, f$summit_raw - f$baseline, na.rm = TRUE)
    }
    if (!is.finite(bc)) 0 else bc
  }, numeric(1))
  secondary_base <- names(which.max(sec_scores))[1]
  secondary <- others[[secondary_base]]

  left_peak <- if (position > 1L) peak_pos[position - 1L] else NA_integer_
  right_peak <- if (position < length(peak_pos)) peak_pos[position + 1L] else NA_integer_

  # Primary apex (morph-v2.2): position-aware ownership. Prefer a convincing
  # local / owned summit for THIS base; do not steal a stronger neighbor peak.
  # Never mutate original AB1 peak_pos; record both coordinates for audit.
  apex_local <- if (is.finite(primary$summit_trace)) as.integer(primary$summit_trace) else NA_integer_
  apex_wide <- if (is.finite(primary$wide_summit_trace)) as.integer(primary$wide_summit_trace) else NA_integer_
  primary_channel_vals <- as.numeric(signals[, called])
  attrib <- pitax_attribute_primary_apex(
    primary_channel_vals, peak, left_peak, right_peak, spacing,
    apex_local, apex_wide
  )
  detected_apex <- attrib$detected_apex
  peak_offset <- if (is.finite(detected_apex)) {
    as.integer(abs(detected_apex - peak))
  } else {
    NA_integer_
  }

  # Morphology features for the primary must follow the attributed peak.
  apex_raw <- if (is.finite(detected_apex)) {
    as.numeric(primary_channel_vals[detected_apex])
  } else {
    primary$raw_at_peak
  }
  if (!is.finite(apex_raw)) apex_raw <- primary$raw_at_peak
  primary_bc <- max(0, apex_raw - primary$baseline, primary$raw_at_peak - primary$baseline, na.rm = TRUE)
  # Shape metrics around the attributed apex (local analysis window), clipped to
  # ownership so a neighboring same-channel lobe cannot inflate FWHM/prominence.
  own_lo <- attrib$ownership_left
  own_hi <- attrib$ownership_right
  if (is.finite(detected_apex) && is.finite(own_lo) && is.finite(own_hi) && own_hi >= own_lo) {
    shape_r <- max(2L, align_r, as.integer(round(spacing * as.numeric(params$morph_align_tol_bases))))
    shape_lo <- max(own_lo, as.integer(detected_apex) - shape_r)
    shape_hi <- min(own_hi, as.integer(detected_apex) + shape_r)
    if (shape_hi - shape_lo < 4L) {
      shape_lo <- max(1L, as.integer(detected_apex) - 3L)
      shape_hi <- min(length(primary_channel_vals), as.integer(detected_apex) + 3L)
    }
    feat_idx <- seq.int(shape_lo, shape_hi)
    feat_vals <- as.numeric(primary_channel_vals[feat_idx])
    summit_k_feat <- which(feat_idx == as.integer(detected_apex))[1]
    if (is.finite(summit_k_feat)) {
      primary$prominence <- pitax_channel_prominence(feat_vals, summit_k_feat)
      fwhm_feat <- pitax_channel_fwhm_samples(feat_vals, summit_k_feat)
      primary$rel_fwhm <- if (is.finite(fwhm_feat) && spacing > 0) fwhm_feat / spacing else NA_real_
    }
  }

  secondary_bc <- max(0, secondary$raw_at_peak - secondary$baseline)
  if (isTRUE(secondary$exists) && is.finite(secondary$summit_raw)) {
    secondary_bc <- max(secondary_bc, secondary$summit_raw - secondary$baseline, 0)
  }
  ratio_bc <- if (primary_bc > 0) secondary_bc / primary_bc else Inf
  ratio_raw <- if (primary$raw_at_peak > 0) secondary$raw_at_peak / primary$raw_at_peak else Inf

  # Count significant maxima inside ownership (not the neighbor's lobe).
  own_vals_sep <- as.numeric(primary_channel_vals[seq.int(own_lo, own_hi)])
  nmax_sep <- pitax_count_significant_local_maxima(own_vals_sep, min_rel_height = 0.30)
  # Also inspect one-spacing window for early-read doublet detection.
  sep_half <- max(1L, as.integer(round(spacing)))
  sep_lo <- max(1L, peak - sep_half)
  sep_hi <- min(nrow(signals), peak + sep_half)
  sep_vals <- as.numeric(signals[sep_lo:sep_hi, called])
  nmax_spacing <- pitax_count_significant_local_maxima(sep_vals, min_rel_height = 0.30)

  closer_neighbor <- is.finite(detected_apex) &&
    pitax_apex_closer_to_neighbor(detected_apex, peak, left_peak, right_peak)
  wide_is_neighbor <- is.finite(apex_wide) &&
    pitax_apex_closer_to_neighbor(apex_wide, peak, left_peak, right_peak) &&
    (!is.finite(detected_apex) || as.integer(detected_apex) != as.integer(apex_wide))

  # Early-read same-channel doublets (validation pos~30) need review when the
  # spacing window still shows multiple owned/adjacent maxima.
  early_read_doublet <- nmax_spacing >= 2L && is.finite(position) && as.integer(position) <= 50L
  ab1_is_local_max <- is.finite(peak) && peak > 1L && peak < length(primary_channel_vals) &&
    is.finite(primary_channel_vals[peak]) &&
    primary_channel_vals[peak] >= primary_channel_vals[peak - 1L] &&
    primary_channel_vals[peak] >= primary_channel_vals[peak + 1L]
  # AB1-only fallback on a non-maximum sample while the strong summit belongs to
  # a neighbor -> true neighbor-overlap, not a clean primary for this basecall.
  neighbor_shoulder_only <- identical(attrib$attribution, "ab1_fallback") &&
    !isTRUE(ab1_is_local_max) &&
    (isTRUE(wide_is_neighbor) ||
       (is.finite(apex_wide) && pitax_apex_closer_to_neighbor(apex_wide, peak, left_peak, right_peak)))

  # Same-channel neighbor with a shallow valley -> poorly separated consecutive peaks
  # (distinct from clean doublets that retain via ownership midpoints).
  same_left <- position > 1L && identical(toupper(as.character(raw_chars[position - 1L])), called)
  same_right <- position < length(raw_chars) &&
    identical(toupper(as.character(raw_chars[position + 1L])), called)
  shallow_valley_to_neighbor <- FALSE
  if (is.finite(detected_apex) && (isTRUE(same_left) || isTRUE(same_right))) {
    valley_poor <- function(other_peak) {
      if (!is.finite(other_peak)) return(FALSE)
      lo <- min(as.integer(detected_apex), as.integer(other_peak))
      hi <- max(as.integer(detected_apex), as.integer(other_peak))
      if (hi - lo < 3L) return(TRUE)
      valley <- suppressWarnings(min(primary_channel_vals[lo:hi], na.rm = TRUE))
      h1 <- as.numeric(primary_channel_vals[as.integer(detected_apex)])
      h2 <- as.numeric(primary_channel_vals[as.integer(other_peak)])
      if (!is.finite(valley) || !is.finite(h1) || !is.finite(h2) || min(h1, h2) <= 0) {
        return(FALSE)
      }
      valley >= 0.50 * min(h1, h2)
    }
    if (isTRUE(same_left)) {
      shallow_valley_to_neighbor <- isTRUE(valley_poor(left_peak))
    }
    if (!isTRUE(shallow_valley_to_neighbor) && isTRUE(same_right)) {
      shallow_valley_to_neighbor <- isTRUE(valley_poor(right_peak))
    }
  }

  primary_resolution_class <- if (identical(attrib$attribution, "missing") &&
                                   !is.finite(apex_local) && !is.finite(apex_wide)) {
    "MISSING_PRIMARY_APEX"
  } else if (!is.finite(detected_apex)) {
    "MISSING_PRIMARY_APEX"
  } else if (nmax_sep >= 3L || isTRUE(early_read_doublet) || isTRUE(shallow_valley_to_neighbor)) {
    "POOR_SEPARATION_SAME_CHANNEL"
  } else if (isTRUE(closer_neighbor) || isTRUE(neighbor_shoulder_only)) {
    "DISPLACED_NEIGHBOR_OVERLAP"
  } else if (is.finite(detected_apex) && as.integer(detected_apex) != as.integer(peak)) {
    "CLEAR_DISPLACED"
  } else {
    "ALIGNED"
  }

  sec_aligned <- isTRUE(secondary$exists) && is.finite(secondary$offset_trace) &&
    abs(secondary$offset_trace) / spacing <= as.numeric(params$morph_align_tol_bases)

  neighbor_interference <- FALSE
  wide_tr <- secondary$wide_summit_trace
  if (is.finite(wide_tr)) {
    d_here <- abs(wide_tr - peak)
    d_left_s <- if (is.finite(left_peak)) abs(wide_tr - left_peak) else Inf
    d_right_s <- if (is.finite(right_peak)) abs(wide_tr - right_peak) else Inf
    d_neighbor <- min(d_left_s, d_right_s)
    local_weak <- !is.finite(ratio_bc) || ratio_bc < as.numeric(params$morph_bc_ratio_competition)
    if (is.finite(d_neighbor) && d_neighbor < d_here * as.numeric(params$morph_neighbor_closer_factor) &&
        isTRUE(local_weak)) {
      neighbor_interference <- TRUE
    }
  }

  # Artifact classification (morphology-first; high raw ratio alone is not enough).
  # morph_max_rel_fwhm is NOT a hard exclude for genuine competition - only blob evidence.
  artifact <- "CLEAN"
  broad_sec <- is.finite(secondary$rel_fwhm) &&
    secondary$rel_fwhm >= as.numeric(params$morph_broad_rel_fwhm) &&
    (!is.finite(secondary$prominence) || secondary$prominence <= as.numeric(params$morph_broad_max_prominence))
  broad_pri <- is.finite(primary$rel_fwhm) &&
    primary$rel_fwhm >= as.numeric(params$morph_broad_rel_fwhm) &&
    (!is.finite(primary$prominence) || primary$prominence <= as.numeric(params$morph_broad_max_prominence))

  if (!is.finite(primary_bc) || primary_bc < as.numeric(params$morph_min_primary_bc)) {
    artifact <- "UNRESOLVABLE_NOISE"
  } else if (isTRUE(neighbor_interference) && is.finite(ratio_bc) &&
               ratio_bc >= as.numeric(params$morph_bc_ratio_background)) {
    artifact <- "NEIGHBOR_SHOULDER"
  } else if (isTRUE(broad_sec) || isTRUE(broad_pri)) {
    artifact <- "BROAD_FLUORESCENCE"
  } else if (!isTRUE(secondary$exists) ||
               (!is.finite(ratio_bc) || ratio_bc < as.numeric(params$morph_bc_ratio_background))) {
    artifact <- if (is.finite(ratio_raw) && ratio_raw >= as.numeric(params$center_secondary_hard_ratio)) {
      "BACKGROUND"
    } else {
      "CLEAN"
    }
  } else if (isTRUE(sec_aligned) &&
               is.finite(secondary$prominence) &&
               secondary$prominence >= as.numeric(params$morph_min_prominence) &&
               is.finite(ratio_bc) &&
               ratio_bc >= as.numeric(params$morph_bc_ratio_competition)) {
    # Genuine competing peak: FWHM must not dismiss this class by itself.
    artifact <- "GENUINE_COMPETITION"
  } else if (is.finite(ratio_bc) && ratio_bc >= as.numeric(params$morph_bc_ratio_background) &&
               !isTRUE(sec_aligned)) {
    artifact <- "NEIGHBOR_SHOULDER"
  } else if (is.finite(ratio_raw) && ratio_raw >= as.numeric(params$center_secondary_hard_ratio) &&
               (!isTRUE(secondary$exists) || !isTRUE(sec_aligned))) {
    artifact <- "BACKGROUND"
  } else {
    artifact <- "CLEAN"
  }

  list(
    ok = TRUE,
    primary_base = called,
    secondary_base = as.character(secondary_base),
    baseline_primary = as.numeric(primary$baseline),
    baseline_secondary = as.numeric(secondary$baseline),
    primary_raw = as.numeric(primary$raw_at_peak),
    secondary_raw = as.numeric(secondary$raw_at_peak),
    primary_bc = as.numeric(primary_bc),
    secondary_bc = as.numeric(secondary_bc),
    ratio_bc = as.numeric(ratio_bc),
    ratio_raw = as.numeric(ratio_raw),
    primary_prominence = as.numeric(primary$prominence),
    secondary_prominence = as.numeric(secondary$prominence),
    primary_rel_fwhm = as.numeric(primary$rel_fwhm),
    secondary_rel_fwhm = as.numeric(secondary$rel_fwhm),
    secondary_exists = isTRUE(secondary$exists),
    secondary_aligned = isTRUE(sec_aligned),
    neighbor_interference = isTRUE(neighbor_interference),
    peak_offset = peak_offset,
    spacing = as.numeric(spacing),
    artifact_class = as.character(artifact),
    ab1_peak_coord = as.integer(peak),
    detected_apex_coord = if (is.finite(detected_apex)) as.integer(detected_apex) else NA_integer_,
    primary_resolution_class = as.character(primary_resolution_class),
    significant_primary_maxima = as.integer(nmax_sep)
  )
}

# Morphology-aware per-site decision (engine v2). Never auto-assigns A/C/G/T.
pitax_site_decision_v2 <- function(i, lo, hi, raw_bases, q, signal, morph, params, pcon_ok = TRUE,
                                   regional_noise = 0, read_quality_stratum = "unknown") {
  params <- pitax_site_decision_settings(params)
  i <- as.integer(i)[1]
  base <- toupper(as.character(raw_bases[i]))
  artifact <- if (is.list(morph) && !is.null(morph$artifact_class)) {
    as.character(morph$artifact_class)[1]
  } else {
    "UNRESOLVABLE_NOISE"
  }
  # Regional noise is recorded for cluster / degraded-read hints. It must not
  # convert morphology demotions into extra PENDING sites; consecutive problem
  # stretches are handled by Quick Review regional actions instead.
  if (is.finite(regional_noise) &&
      regional_noise >= as.numeric(params$morph_region_noise_fraction) &&
      identical(artifact, "BROAD_FLUORESCENCE")) {
    artifact <- "UNRESOLVABLE_NOISE"
  }

  if (!(base %in% c("A", "C", "G", "T"))) {
    return(list(review = TRUE, reason = "AMBIGUOUS_ORIGINAL", rule = "ORIGINAL_AMBIGUOUS",
                state = "PENDING", artifact_class = artifact))
  }
  primary_bc <- if (is.list(morph)) morph$primary_bc else NA_real_
  if (!is.finite(primary_bc) || primary_bc < as.numeric(params$morph_min_primary_bc)) {
    return(list(review = TRUE, reason = "WEAK_OR_MISSING_SIGNAL", rule = "CENTER_SIGNAL_INSUFFICIENT",
                state = "PENDING", artifact_class = "UNRESOLVABLE_NOISE"))
  }
  res_class <- if (is.list(morph) && !is.null(morph$primary_resolution_class)) {
    as.character(morph$primary_resolution_class)[1]
  } else {
    "ALIGNED"
  }
  # Explicit primary-resolution review classes (never silent keep).
  if (res_class %in% pitax_primary_resolution_review_classes()) {
    rule <- switch(
      res_class,
      MISSING_PRIMARY_APEX = "MORPH_MISSING_PRIMARY_APEX",
      POOR_SEPARATION_SAME_CHANNEL = "MORPH_POOR_SEPARATION",
      DISPLACED_NEIGHBOR_OVERLAP = "MORPH_DISPLACED_NEIGHBOR_OVERLAP",
      SYSTEMATIC_REGIONAL_DISPLACEMENT = "MORPH_SYSTEMATIC_DISPLACEMENT",
      "MORPH_PRIMARY_RESOLUTION"
    )
    return(list(
      review = TRUE, reason = "PRIMARY_RESOLUTION_REVIEW", rule = rule,
      state = "PENDING", artifact_class = artifact
    ))
  }
  peak_offset <- if (is.list(morph) && is.finite(morph$peak_offset)) morph$peak_offset else signal$peak_offset
  spacing <- if (is.list(morph) && is.finite(morph$spacing)) morph$spacing else NA_real_
  # CLEAR_DISPLACED / ALIGNED: do not PENDING solely for spacing-relative offset.
  # Large unexplained offset without a clear displaced class still fails.
  offset_fail <- if (identical(res_class, "CLEAR_DISPLACED")) {
    FALSE
  } else if (is.finite(spacing) && spacing > 0 && is.finite(peak_offset)) {
    (peak_offset / spacing) > as.numeric(params$morph_align_tol_bases)
  } else {
    is.finite(peak_offset) && peak_offset > params$max_peak_offset_samples
  }
  if (isTRUE(offset_fail)) {
    return(list(review = TRUE, reason = "CALLED_PEAK_OFFSET", rule = "PEAK_CENTER_MISMATCH",
                state = "PENDING", artifact_class = artifact))
  }
  if (identical(artifact, "GENUINE_COMPETITION")) {
    return(list(review = TRUE, reason = "OVERLAPPING_CHANNELS", rule = "MORPH_GENUINE_COMPETITION",
                state = "PENDING", artifact_class = artifact))
  }
  if (identical(artifact, "UNRESOLVABLE_NOISE")) {
    return(list(review = TRUE, reason = "UNRESOLVABLE_REGION", rule = "MORPH_UNRESOLVABLE_NOISE",
                state = "PENDING", artifact_class = artifact))
  }

  # High raw ratio alone must not PENDING when morphology says non-peak artifact
  # and the primary call remains convincing (sharp/centered/prominent).
  primary_ok <- is.finite(morph$primary_prominence) &&
    morph$primary_prominence >= as.numeric(params$morph_min_prominence) &&
    (!is.finite(morph$primary_rel_fwhm) ||
       morph$primary_rel_fwhm <= as.numeric(params$morph_max_rel_fwhm))
  if (artifact %in% c("NEIGHBOR_SHOULDER", "BROAD_FLUORESCENCE", "BACKGROUND") && isTRUE(primary_ok)) {
    rule <- switch(
      artifact,
      NEIGHBOR_SHOULDER = "MORPH_NEIGHBOR_SHOULDER",
      BROAD_FLUORESCENCE = "MORPH_BROAD_BLOB",
      BACKGROUND = "MORPH_BACKGROUND",
      "MORPH_AUTO_RESOLVED"
    )
    # Still apply severe-Q hard fail below when PCON available.
  } else {
    rule <- NULL
  }

  if (!isTRUE(pcon_ok)) {
    if (artifact %in% c("NEIGHBOR_SHOULDER", "BROAD_FLUORESCENCE", "BACKGROUND") && isTRUE(primary_ok)) {
      return(list(review = FALSE, reason = "AUTO_RESOLVED_MORPHOLOGY", rule = rule,
                  state = "AUTO_RESOLVED", artifact_class = artifact))
    }
    legacy_secondary <- is.finite(signal$old_ratio) && signal$old_ratio >= params$secondary_signal_ratio
    if (legacy_secondary) {
      return(list(review = TRUE, reason = "PCON_UNAVAILABLE", rule = "PCON_EVIDENCE_REQUIRED",
                  state = "PENDING", artifact_class = artifact))
    }
    return(list(review = FALSE, reason = "", rule = "ORIGINAL_RETAINED_NO_PCON",
                state = "RETAINED", artifact_class = artifact))
  }

  qi <- suppressWarnings(as.numeric(q[i]))
  if (!is.finite(qi)) {
    return(list(review = TRUE, reason = "PCON_UNAVAILABLE", rule = "PCON_EVIDENCE_REQUIRED",
                state = "PENDING", artifact_class = artifact))
  }
  if (qi < params$severe_q) {
    return(list(review = TRUE, reason = "VERY_LOW_Q", rule = "SEVERE_Q",
                state = "PENDING", artifact_class = artifact))
  }

  # Morphology demotion with a convincing primary: do not re-PENDING via local
  # Q-context alone. Severe Q already hard-failed above. High secondary intensity
  # without a genuine competing peak is not enough for manual review.
  if (!is.null(rule)) {
    return(list(review = FALSE, reason = "AUTO_RESOLVED_MORPHOLOGY", rule = rule,
                state = "AUTO_RESOLVED", artifact_class = artifact))
  }

  # Remaining Q+secondary gates require genuine competing morphology.
  if (qi < params$moderate_q && identical(artifact, "GENUINE_COMPETITION")) {
    return(list(review = TRUE, reason = "LOW_Q_WITH_SECONDARY", rule = "COMBINED_EVIDENCE",
                state = "PENDING", artifact_class = artifact))
  }
  if (qi < 25 && identical(artifact, "GENUINE_COMPETITION")) {
    return(list(review = TRUE, reason = "MODERATE_Q_WITH_SECONDARY", rule = "COMBINED_EVIDENCE",
                state = "PENDING", artifact_class = artifact))
  }
  nearby <- setdiff(seq.int(max(lo, i - 2L), min(hi, i + 2L)), i)
  neighbor_median <- if (length(nearby)) stats::median(as.numeric(q[nearby]), na.rm = TRUE) else 0
  if (!is.finite(neighbor_median)) neighbor_median <- 0
  if (qi < params$moderate_q && neighbor_median < params$moderate_q_min_neighbor_median) {
    # Local Q dips without genuine competition are a common false-positive on
    # high/moderate reads. Never apply this softener on poor / no_pcon reads -
    # those may legitimately need many LOCAL_Q flags for the operator.
    # Overall high read quality must not override poor local primary resolution.
    stratum <- as.character(read_quality_stratum)[1]
    primary_bc_ok <- is.list(morph) && is.finite(morph$primary_bc) &&
      morph$primary_bc >= as.numeric(params$morph_min_primary_bc)
    res_ok <- !res_class %in% pitax_primary_resolution_review_classes()
    # Clearly resolved displaced primaries without competition: do not PENDING
    # solely for a local Q dip on high/moderate reads when the owned primary is
    # intensity+prominence convincing. Restore the high/moderate stratum gate
    # (morph-v2.2). Do not treat tiny displacement alone as proof of a
    # convincing primary - require primary_bc + prominence (FWHM may be wide on
    # legitimately displaced owned peaks; see 265DMAA002@776).
    displaced_convincing <- isTRUE(primary_bc_ok) &&
      is.list(morph) &&
      is.finite(morph$primary_prominence) &&
      morph$primary_prominence >= as.numeric(params$morph_min_prominence)
    if (identical(res_class, "CLEAR_DISPLACED") &&
        stratum %in% c("high", "moderate") &&
        isTRUE(displaced_convincing) &&
        !artifact %in% c("GENUINE_COMPETITION", "UNRESOLVABLE_NOISE")) {
      return(list(
        review = FALSE, reason = "AUTO_RESOLVED_MORPHOLOGY",
        rule = "MORPH_CLEAR_DISPLACED_LOCAL_Q", state = "AUTO_RESOLVED",
        artifact_class = artifact
      ))
    }
    if (stratum %in% c("high", "moderate") &&
        isTRUE(primary_bc_ok) &&
        isTRUE(primary_ok) &&
        isTRUE(res_ok) &&
        !artifact %in% c("GENUINE_COMPETITION", "UNRESOLVABLE_NOISE")) {
      return(list(
        review = FALSE, reason = "AUTO_RESOLVED_MORPHOLOGY",
        rule = "MORPH_LOCAL_Q_PRIMARY_OK", state = "AUTO_RESOLVED",
        artifact_class = artifact
      ))
    }
    return(list(review = TRUE, reason = "LOW_Q_UNSUPPORTED_BY_NEIGHBORS", rule = "LOCAL_Q_CONTEXT",
                state = "PENDING", artifact_class = artifact))
  }

  legacy_issue <- (qi < params$moderate_q ||
    (is.finite(signal$old_ratio) && signal$old_ratio >= params$secondary_signal_ratio))
  if (legacy_issue) {
    return(list(
      review = FALSE, reason = "AUTO_RESOLVED_CENTERED_PEAK",
      rule = "CENTERED_SIGNAL_AND_LOCAL_CONTEXT", state = "AUTO_RESOLVED",
      artifact_class = artifact
    ))
  }
  list(review = FALSE, reason = "", rule = "ORIGINAL_RETAINED", state = "RETAINED",
       artifact_class = artifact)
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

# SangerQC 0.5.0 per-site decision. Independent co-centered apex + Phred-aware
# ratios. High same-coordinate intensity alone does not force review.
# Auto-resolved keeps the original basecaller call (never invents A/C/G/T).
pitax_site_decision_sqc050 <- function(i, lo, hi, raw_bases, q, signal, params,
                                       pcon_ok = TRUE) {
  params <- pitax_site_decision_settings(params)
  i <- as.integer(i)[1]
  base <- toupper(as.character(raw_bases[i]))
  if (!(base %in% c("A", "C", "G", "T"))) {
    return(list(review = TRUE, reason = "AMBIGUOUS_ORIGINAL", rule = "ORIGINAL_AMBIGUOUS",
                state = "PENDING", artifact_class = NA_character_))
  }
  if (!is.finite(signal$ratio) || !is.finite(signal$main)) {
    return(list(review = TRUE, reason = "MISSING_TRACE", rule = "TRACE_UNAVAILABLE",
                state = "PENDING", artifact_class = NA_character_))
  }
  nearby <- setdiff(seq.int(max(lo, i - 2L), min(hi, i + 2L)), i)
  neighbor_median <- if (length(nearby)) {
    stats::median(as.numeric(q[nearby]), na.rm = TRUE)
  } else {
    0
  }
  if (!is.finite(neighbor_median)) neighbor_median <- 0
  if (signal$main <= 0 ||
      (signal$main < as.numeric(params$min_center_signal) &&
       isTRUE(pcon_ok) && is.finite(suppressWarnings(as.numeric(q[i]))) &&
       as.numeric(q[i]) < as.numeric(params$central_low_q_review_below))) {
    return(list(review = TRUE, reason = "WEAK_LOW_Q_SIGNAL", rule = "LOW_SIGNAL_AND_Q",
                state = "PENDING", artifact_class = NA_character_))
  }
  if (!isTRUE(pcon_ok)) {
    # Without PCON never invent Q-based AUTO_RESOLVED / SEVERE_Q outcomes.
    if (isTRUE(signal$secondary_peak_supported) &&
        is.finite(signal$ratio) &&
        signal$ratio >= as.numeric(params$secondary_coincident_min_ratio)) {
      return(list(review = TRUE, reason = "INDEPENDENT_SECONDARY_PEAK",
                  rule = "COCENTERED_INDEPENDENT_APEX", state = "PENDING",
                  artifact_class = "GENUINE_COMPETITION"))
    }
    if (is.finite(signal$ratio) && signal$ratio >= 1.30) {
      return(list(review = TRUE, reason = "ALTERNATE_DOMINATES",
                  rule = "STRONG_CROSS_CHANNEL_CONFLICT", state = "PENDING",
                  artifact_class = "GENUINE_COMPETITION"))
    }
    return(list(review = FALSE, reason = "", rule = "ORIGINAL_RETAINED_NO_PCON",
                state = "RETAINED", artifact_class = NA_character_))
  }
  qi <- suppressWarnings(as.numeric(q[i]))
  if (!is.finite(qi)) {
    return(list(review = TRUE, reason = "PCON_UNAVAILABLE", rule = "PCON_EVIDENCE_REQUIRED",
                state = "PENDING", artifact_class = NA_character_))
  }
  secondary_peak <- isTRUE(signal$secondary_peak_supported)
  ratio <- as.numeric(signal$ratio)
  min_ratio <- if (qi >= 30) {
    as.numeric(params$secondary_high_q_min_ratio)
  } else if (qi < 18) {
    as.numeric(params$secondary_low_q_min_ratio)
  } else {
    as.numeric(params$secondary_coincident_min_ratio)
  }
  if (secondary_peak && is.finite(ratio) && ratio >= min_ratio) {
    return(list(review = TRUE, reason = "INDEPENDENT_SECONDARY_PEAK",
                rule = "COCENTERED_INDEPENDENT_APEX", state = "PENDING",
                artifact_class = "GENUINE_COMPETITION"))
  }
  if (is.finite(ratio) && ratio >= 1.30 && qi < 30) {
    return(list(review = TRUE, reason = "ALTERNATE_DOMINATES",
                rule = "STRONG_CROSS_CHANNEL_CONFLICT", state = "PENDING",
                artifact_class = "GENUINE_COMPETITION"))
  }
  if (qi < as.numeric(params$severe_q) &&
      (neighbor_median < as.numeric(params$moderate_q_min_neighbor_median) ||
       !isTRUE(signal$primary_dominance))) {
    return(list(review = TRUE, reason = "VERY_LOW_Q_UNSUPPORTED",
                rule = "LOW_Q_AND_WEAK_LOCAL_SUPPORT", state = "PENDING",
                artifact_class = NA_character_))
  }
  old_offset <- is.finite(signal$peak_offset) &&
    signal$peak_offset > as.integer(params$max_peak_offset_samples)[1]
  legacy_issue <- qi < as.numeric(params$moderate_q) ||
    (is.finite(signal$old_ratio) &&
       signal$old_ratio >= as.numeric(params$secondary_signal_ratio)) ||
    old_offset ||
    (is.finite(ratio) && ratio >= as.numeric(params$secondary_signal_ratio))
  if (legacy_issue) {
    reason <- if (is.finite(ratio) && ratio >= as.numeric(params$secondary_signal_ratio) &&
                  !secondary_peak) {
      "AUTO_RESOLVED_NEIGHBOR_SHOULDER"
    } else if (old_offset) {
      "AUTO_RESOLVED_APEX_OFFSET"
    } else {
      "AUTO_RESOLVED_SINGLE_DOMINANT_PEAK"
    }
    artifact <- if (identical(reason, "AUTO_RESOLVED_NEIGHBOR_SHOULDER")) {
      "NEIGHBOR_SHOULDER"
    } else {
      NA_character_
    }
    return(list(review = FALSE, reason = reason,
                rule = "ORIGINAL_CALL_RETAINED_WITH_TRACE_EVIDENCE",
                state = "AUTO_RESOLVED", artifact_class = artifact))
  }
  list(review = FALSE, reason = "", rule = "ORIGINAL_RETAINED", state = "RETAINED",
       artifact_class = NA_character_)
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
    # UI / assay key is site_decision_engine; map onto params$engine.
    if (!is.null(settings$site_decision_engine) && length(settings$site_decision_engine)) {
      ov$engine <- as.character(settings$site_decision_engine)[1]
    }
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
  engine <- pitax_normalize_site_decision_engine(params$engine, default = "sqc050")

  # Precompute morphology for v2 (and regional noise density).
  morph_list <- vector("list", length(keep))
  read_stratum <- "unknown"
  if (identical(engine, "v2")) {
    # Temporary curation bounds already on result; quality stratum is independent
    # of site decisions and must not be used to suppress poor-read flags.
    qm_read <- pitax_read_quality_metrics(result)
    read_stratum <- as.character(qm_read$quality_stratum)[1]
    for (j in seq_along(keep)) {
      morph_list[[j]] <- pitax_site_morphology_features(result, keep[j], params)
    }
    weak_flags <- vapply(morph_list, function(m) {
      ac <- if (is.list(m)) as.character(m$artifact_class)[1] else "UNRESOLVABLE_NOISE"
      ac %in% c("BROAD_FLUORESCENCE", "UNRESOLVABLE_NOISE", "BACKGROUND", "NEIGHBOR_SHOULDER",
                "GENUINE_COMPETITION")
    }, logical(1))
    rw <- as.integer(params$morph_region_window)[1]
    if (!is.finite(rw) || rw < 1L) rw <- 5L
    regional_noise <- vapply(seq_along(keep), function(j) {
      a <- max(1L, j - rw)
      b <- min(length(keep), j + rw)
      mean(weak_flags[a:b])
    }, numeric(1))
  } else {
    regional_noise <- rep(0, length(keep))
  }

  rows <- vector("list", length(keep))
  for (j in seq_along(keep)) {
    i <- keep[j]
    peak <- if (i <= length(peak_pos)) peak_pos[i] else NA_integer_
    if (identical(engine, "sqc050")) {
      neighbor_idx <- setdiff(seq.int(max(lo, i - 1L), min(hi, i + 1L)), i)
      neighbor_peaks <- if (length(neighbor_idx) && length(peak_pos) >= max(neighbor_idx)) {
        as.integer(peak_pos[neighbor_idx])
      } else {
        integer()
      }
      neighbor_bases <- if (length(neighbor_idx)) {
        as.character(raw_chars[neighbor_idx])
      } else {
        character()
      }
      signal <- pitax_trace_at_base_sqc050(
        signals, peak, raw_chars[i], params = params,
        neighbor_peaks = neighbor_peaks, neighbor_bases = neighbor_bases
      )
    } else {
      signal <- pitax_trace_at_base(
        signals, peak, raw_chars[i], params$center_half_window, params$mismatch_ratio
      )
    }
    morph <- if (identical(engine, "v2")) morph_list[[j]] else NULL
    if (identical(engine, "v2")) {
      decision <- pitax_site_decision_v2(
        i, lo, hi, raw_chars, q, signal, morph, params,
        pcon_ok = pcon_ok, regional_noise = regional_noise[j],
        read_quality_stratum = read_stratum
      )
    } else if (identical(engine, "sqc050")) {
      decision <- pitax_site_decision_sqc050(
        i, lo, hi, raw_chars, q, signal, params, pcon_ok = pcon_ok
      )
    } else {
      decision <- pitax_site_decision(i, lo, hi, raw_chars, q, signal, params, pcon_ok = pcon_ok)
      decision$artifact_class <- NA_character_
    }
    original <- raw_chars[i]
    automated <- if (identical(decision$state, "PENDING")) "N" else original
    artifact <- if (!is.null(decision$artifact_class)) as.character(decision$artifact_class)[1] else NA_character_
    rows[[j]] <- data.frame(
      Position = i,
      Original = original,
      Automated = automated,
      Final = automated,
      Quality = if (pcon_ok) as.numeric(q[i]) else NA_real_,
      Secondary_base = if (is.null(signal$secondary_base) || is.na(signal$secondary_base)) {
        if (is.list(morph) && !is.null(morph$secondary_base)) as.character(morph$secondary_base) else ""
      } else {
        as.character(signal$secondary_base)
      },
      Ratio = as.numeric(signal$ratio),
      Legacy_ratio = as.numeric(signal$old_ratio),
      Peak_offset = as.integer(if (is.list(morph) && is.finite(morph$peak_offset)) morph$peak_offset else signal$peak_offset),
      Called_signal = as.numeric(signal$main),
      Alternate_signal = as.numeric(signal$secondary),
      Review_state = as.character(decision$state),
      # Frozen at automation; never rewritten by manual override / Undo resync.
      Initial_state = as.character(decision$state),
      Rule = as.character(decision$rule),
      Reason = as.character(decision$reason),
      Artifact_class = if (is.null(artifact) || !nzchar(artifact)) NA_character_ else artifact,
      Baseline_primary = if (is.list(morph)) as.numeric(morph$baseline_primary) else NA_real_,
      Baseline_secondary = if (is.list(morph)) as.numeric(morph$baseline_secondary) else NA_real_,
      Primary_bc = if (is.list(morph)) as.numeric(morph$primary_bc) else NA_real_,
      Secondary_bc = if (is.list(morph)) as.numeric(morph$secondary_bc) else NA_real_,
      Ratio_bc = if (is.list(morph)) as.numeric(morph$ratio_bc) else NA_real_,
      Primary_prominence = if (is.list(morph)) as.numeric(morph$primary_prominence) else NA_real_,
      Secondary_prominence = if (is.list(morph)) as.numeric(morph$secondary_prominence) else NA_real_,
      Primary_rel_fwhm = if (is.list(morph)) as.numeric(morph$primary_rel_fwhm) else NA_real_,
      Secondary_rel_fwhm = if (is.list(morph)) as.numeric(morph$secondary_rel_fwhm) else NA_real_,
      Secondary_aligned = if (is.list(morph)) as.logical(morph$secondary_aligned) else NA,
      Secondary_exists = if (is.list(morph)) as.logical(morph$secondary_exists) else NA,
      Neighbor_interference = if (is.list(morph)) as.logical(morph$neighbor_interference) else NA,
      Regional_noise = as.numeric(regional_noise[j]),
      Cluster_id = NA_integer_,
      AB1_peak_coord = if (is.list(morph)) as.integer(morph$ab1_peak_coord) else NA_integer_,
      Detected_apex_coord = if (is.list(morph)) as.integer(morph$detected_apex_coord) else NA_integer_,
      Primary_resolution_class = if (is.list(morph)) {
        as.character(morph$primary_resolution_class)
      } else {
        NA_character_
      },
      stringsAsFactors = FALSE
    )
  }
  site_review <- if (length(rows)) do.call(rbind, rows) else empty_site_review()
  rownames(site_review) <- NULL
  if (identical(engine, "v2") && nrow(site_review)) {
    site_review <- pitax_annotate_systematic_displacement(site_review, morph_list, keep, params)
  }
  site_review <- pitax_annotate_pending_clusters(site_review, params)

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

  clusters <- pitax_build_pending_clusters(site_review, trim_start = lo, trim_end = hi, params = params)
  degraded <- isTRUE(clusters$read_degraded)

  app_ver <- tryCatch({
    candidates <- c("VERSION.txt", file.path("..", "VERSION.txt"), file.path("..", "..", "VERSION.txt"))
    v <- NA_character_
    for (cand in candidates) {
      if (file.exists(cand)) {
        v <- trimws(readLines(cand, warn = FALSE)[1])
        break
      }
    }
    if (!length(v) || !nzchar(v) || is.na(v)) NA_character_ else v
  }, error = function(e) NA_character_)
  algo_ver <- if (identical(engine, "v2")) {
    paste(Filter(nzchar, c(app_ver, pitax_morphology_algorithm_version())), collapse = "/")
  } else if (identical(engine, "sqc050")) {
    paste(Filter(nzchar, c(app_ver, pitax_sangerqc_algorithm_version())), collapse = "/")
  } else {
    app_ver
  }

  # SangerQC 0.5.0 whole-read triage: length / mean-Q / complex-trace quarantine.
  # Complex traces fail preliminary QC and leave the per-base Quick Review queue.
  read_status <- NA_character_
  complex_quarantine <- FALSE
  reseq_flag <- FALSE
  reseq_reason <- if (degraded) {
    "High PENDING density / long unresolvable stretch"
  } else {
    NA_character_
  }
  if (identical(engine, "sqc050")) {
    keep_n <- length(keep)
    if (keep_n < as.integer(params$min_length)[1]) {
      read_status <- "FAIL_LENGTH"
    } else if (isTRUE(pcon_ok) && keep_n > 0L) {
      q_keep <- as.numeric(q[keep])
      mean_q <- mean(q_keep, na.rm = TRUE)
      q20_frac <- mean(q_keep >= 20, na.rm = TRUE)
      if (!is.finite(mean_q) || mean_q < as.numeric(params$min_mean_q) ||
          !is.finite(q20_frac) || q20_frac < as.numeric(params$min_q20_fraction)) {
        read_status <- "FAIL_QUALITY"
      }
    }
    max_rev <- as.integer(params$max_reviews_before_read_quarantine)[1]
    max_frac <- as.numeric(params$max_review_fraction_before_quarantine)[1]
    if (!is.finite(max_rev) || max_rev < 1L) max_rev <- 30L
    if (!is.finite(max_frac) || max_frac <= 0) max_frac <- 0.08
    if (pending_n >= max_rev && keep_n > 0L && (pending_n / keep_n) >= max_frac) {
      read_status <- "FAIL_COMPLEX_TRACE"
      complex_quarantine <- TRUE
      reseq_flag <- TRUE
      reseq_reason <- sprintf(
        "FAIL_COMPLEX_TRACE: %d flagged sites (%.1f%% of trimmed read); whole-read inspection or resequencing required",
        pending_n, 100 * pending_n / keep_n
      )
    } else if (is.na(read_status) && pending_n > 0L) {
      read_status <- "REVIEW_REQUIRED"
    } else if (is.na(read_status)) {
      read_status <- "PRELIM_PASS"
    }
  }

  meta <- list(
    PENDING_initial = as.integer(pending_n),
    RETAINED_initial = as.integer(retained_n),
    AUTO_RESOLVED_initial = as.integer(auto_n),
    PCON_available = pcon_ok,
    PCON_status = pcon$status,
    applied_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    frozen = TRUE,
    engine = engine,
    algorithm_version = algo_ver,
    resequence_flag = isTRUE(reseq_flag),
    resequence_reason = reseq_reason,
    read_degraded_hint = degraded,
    complex_trace_quarantine = isTRUE(complex_quarantine),
    read_status = read_status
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
    if (identical(engine, "sqc050") && !is.null(read_status) &&
        read_status %in% c("FAIL_LENGTH", "FAIL_QUALITY", "FAIL_COMPLEX_TRACE")) {
      result$summary$status <- read_status
    }
    result$curation$auto_status <- if (!is.null(result$summary$status)) as.character(result$summary$status[1]) else "OK"
  }

  if (isTRUE(commit_audit) && identical(engine, "sqc050") && isTRUE(complex_quarantine)) {
    result$curation$audit_log <- rbind(
      result$curation$audit_log,
      data.frame(
        Timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
        Transaction_ID = paste0("complex-", format(Sys.time(), "%Y%m%d%H%M%S")),
        Revision = 0L,
        Action = "FAIL_COMPLEX_TRACE",
        Position = NA_integer_,
        Before = "",
        After = "",
        Method = "Automated site decision",
        Evidence = "COMPLEX_TRACE_QUARANTINE",
        Details = if (!is.null(reseq_reason) && nzchar(reseq_reason)) reseq_reason else "FAIL_COMPLEX_TRACE",
        stringsAsFactors = FALSE
      )
    )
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
# inventing new automation. Frozen *_initial meta and Initial_state are never changed.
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
    automated <- as.character(sr$Automated[i])
    original <- as.character(sr$Original[i])
    # Manual override of an automated keep: promote to RESOLVED; Initial_state stays.
    if (state %in% c("RETAINED", "AUTO_RESOLVED")) {
      if (!identical(final, automated)) sr$Review_state[i] <- "RESOLVED"
      next
    }
    if (identical(final, automated) && identical(automated, "N") && !identical(original, "N")) {
      sr$Review_state[i] <- "PENDING"
    } else if (!identical(final, automated) || identical(final, original)) {
      sr$Review_state[i] <- "RESOLVED"
    }
  }
  result$site_review <- sr
  result
}

# Synthetic peak-flag row from site_review so Guided Review can reopen AUTO_RESOLVED
# sites that no longer appear in ambiguous-peak flags.
pitax_site_review_as_peak_flag <- function(result, position) {
  empty <- data.frame(
    Position = integer(), Call = character(), Competing_channel = character(),
    Called_signal = numeric(), Competitor_signal = numeric(), Peak_ratio = numeric(),
    Competitor_percent = numeric(), Competitor_peak_offset = numeric(),
    Alternative_to_called_ratio = numeric(), Alternative_to_third_ratio = numeric(),
    Severity = character(), Flag = character(), Auto_correct_candidate = logical(),
    Top_channel = character(), Top_to_second_ratio = numeric(), Basecaller_quality = numeric(),
    Peak_prominence_percent = numeric(), Peak_separation = character(), Review_hint = character(),
    Review_status = character(),
    stringsAsFactors = FALSE
  )
  if (is.null(result) || !is.data.frame(result$site_review) || !nrow(result$site_review)) {
    return(empty)
  }
  pos <- suppressWarnings(as.integer(position)[1])
  if (!is.finite(pos)) return(empty)
  row <- result$site_review[as.integer(result$site_review$Position) == pos, , drop = FALSE]
  if (!nrow(row)) return(empty)
  call <- as.character(row$Final[1])
  if (!nzchar(call) || is.na(call)) call <- as.character(row$Original[1])
  sec <- as.character(row$Secondary_base[1])
  if (is.na(sec) || !nzchar(sec)) sec <- "?"
  ratio <- suppressWarnings(as.numeric(row$Ratio[1]))
  called_sig <- suppressWarnings(as.numeric(row$Called_signal[1]))
  alt_sig <- suppressWarnings(as.numeric(row$Alternate_signal[1]))
  q <- suppressWarnings(as.numeric(row$Quality[1]))
  offset <- suppressWarnings(as.numeric(row$Peak_offset[1]))
  reason <- as.character(row$Reason[1])
  rule <- as.character(row$Rule[1])
  hint <- paste(
    Filter(nzchar, c(
      if (nzchar(rule) && !is.na(rule)) paste0("Rule ", rule) else "",
      if (nzchar(reason) && !is.na(reason)) reason else ""
    )),
    collapse = "; "
  )
  data.frame(
    Position = pos,
    Call = call,
    Competing_channel = sec,
    Called_signal = called_sig,
    Competitor_signal = alt_sig,
    Peak_ratio = if (is.finite(ratio) && ratio > 0) round(1 / ratio, 2) else NA_real_,
    Competitor_percent = if (is.finite(ratio)) round(100 * ratio, 1) else NA_real_,
    Competitor_peak_offset = if (is.finite(offset)) offset else NA_real_,
    Alternative_to_called_ratio = NA_real_,
    Alternative_to_third_ratio = NA_real_,
    Severity = "Audit",
    Flag = paste0("Automatic resolution audit", if (nzchar(hint)) paste0(": ", hint) else ""),
    Auto_correct_candidate = FALSE,
    Top_channel = sec,
    Top_to_second_ratio = if (is.finite(ratio) && ratio > 0) round(1 / ratio, 2) else NA_real_,
    Basecaller_quality = q,
    Peak_prominence_percent = {
      pp <- if ("Primary_prominence" %in% names(row)) suppressWarnings(as.numeric(row$Primary_prominence[1])) else NA_real_
      if (is.finite(pp)) round(100 * pp, 1) else NA_real_
    },
    Peak_separation = NA_character_,
    Review_hint = hint,
    Review_status = "Active",
    stringsAsFactors = FALSE
  )
}

# Completely failed sequencing / trim outcomes. Excluded from base-level
# performance statistics but counted in run-level failure reporting.
pitax_is_failed_read <- function(result) {
  st <- NA_character_
  if (is.data.frame(result$summary) && nrow(result$summary) &&
      "status" %in% names(result$summary)) {
    st <- as.character(result$summary$status[1])
  } else if (!is.null(result$status)) {
    st <- as.character(result$status)[1]
  }
  if (is.list(result$site_review_meta) && isTRUE(result$site_review_meta$complex_trace_quarantine)) {
    return(TRUE)
  }
  st %in% c(
    "FAILED_TRIMMING", "ERROR", "FAILED",
    "FAIL_COMPLEX_TRACE", "FAIL_QUALITY", "FAIL_LENGTH"
  )
}

# True when a read must leave the per-base Quick Review queue (whole-read fail).
pitax_is_complex_trace_quarantine <- function(result) {
  is.list(result$site_review_meta) && isTRUE(result$site_review_meta$complex_trace_quarantine)
}

# Aggregate run-level intervention stats across results. RETAINED and AUTO_RESOLVED stay separate.
# Completely failed reads are excluded from base-level PENDING/RETAINED/AUTO counts.
pitax_run_site_review_stats <- function(results) {
  empty <- list(
    RETAINED = 0L, AUTO_RESOLVED = 0L, PENDING = 0L, RESOLVED = 0L, SKIPPED = 0L,
    PENDING_initial = 0L, RETAINED_initial = 0L, AUTO_RESOLVED_initial = 0L,
    pct_intervention_avoided = NA_real_, samples = 0L,
    samples_included = 0L, samples_failed_excluded = 0L
  )
  if (is.null(results) || !length(results)) return(empty)
  totals <- empty
  for (nm in names(results)) {
    r <- results[[nm]]
    totals$samples <- as.integer(totals$samples + 1L)
    if (isTRUE(pitax_is_failed_read(r))) {
      totals$samples_failed_excluded <- as.integer(totals$samples_failed_excluded + 1L)
      next
    }
    st <- pitax_site_review_stats(r$site_review, r$site_review_meta)
    for (k in c("RETAINED", "AUTO_RESOLVED", "PENDING", "RESOLVED", "SKIPPED",
                "PENDING_initial", "RETAINED_initial", "AUTO_RESOLVED_initial")) {
      v <- suppressWarnings(as.integer(st[[k]])[1])
      if (is.finite(v)) totals[[k]] <- as.integer(totals[[k]] + v)
    }
    totals$samples_included <- as.integer(totals$samples_included + 1L)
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
    Artifact_class = character(), Cluster_id = integer(),
    stringsAsFactors = FALSE
  )
  if (is.null(results) || !length(results)) return(empty)
  parts <- lapply(names(results), function(nm) {
    # Whole-read failures (complex-trace quarantine, FAIL_QUALITY/LENGTH, trim errors)
    # stay out of the per-base Quick Review queue.
    if (isTRUE(pitax_is_failed_read(results[[nm]]))) return(NULL)
    sr <- results[[nm]]$site_review
    if (!is.data.frame(sr) || !nrow(sr)) return(NULL)
    pending <- sr[sr$Review_state == "PENDING", , drop = FALSE]
    if (!nrow(pending)) return(NULL)
    art <- if ("Artifact_class" %in% names(pending)) as.character(pending$Artifact_class) else rep(NA_character_, nrow(pending))
    cid <- if ("Cluster_id" %in% names(pending)) as.integer(pending$Cluster_id) else rep(NA_integer_, nrow(pending))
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
      Artifact_class = art,
      Cluster_id = cid,
      stringsAsFactors = FALSE
    )
  })
  parts <- Filter(Negate(is.null), parts)
  if (!length(parts)) return(empty)
  out <- do.call(rbind, parts)
  rownames(out) <- NULL
  out
}

# Ensure Initial_state exists (legacy projects): infer from Review_state once.
pitax_ensure_initial_state <- function(site_review) {
  if (!is.data.frame(site_review) || !nrow(site_review)) return(site_review)
  if (!"Initial_state" %in% names(site_review)) {
    site_review$Initial_state <- as.character(site_review$Review_state)
  } else {
    miss <- is.na(site_review$Initial_state) | !nzchar(as.character(site_review$Initial_state))
    if (any(miss)) {
      site_review$Initial_state[miss] <- as.character(site_review$Review_state[miss])
    }
  }
  site_review
}

# Run-wide / sample Automatic Resolution Audit table (Initial_state == AUTO_RESOLVED).
# Joins identity from read_assignments when available. Does not invent morphology.
pitax_build_auto_resolved_audit <- function(results, read_assignments = NULL, sample_filter = NULL) {
  empty <- data.frame(
    Sample = character(), Isolate = character(), Locus = character(), Direction = character(),
    Final_Name = character(),
    Original_AB1_position = integer(), Trimmed_position = integer(),
    Original_base = character(), Secondary_base = character(),
    Automated_base = character(), Final_base = character(),
    Phred_quality = numeric(),
    Raw_secondary_ratio = numeric(), Baseline_corrected_ratio = numeric(),
    Artifact_class = character(), Decision_rule = character(),
    Resolution_reason = character(), Review_status = character(),
    Initial_state = character(),
    Peak_offset = integer(),
    Primary_prominence = numeric(), Secondary_prominence = numeric(),
    Primary_rel_fwhm = numeric(), Secondary_rel_fwhm = numeric(),
    Baseline_primary = numeric(), Baseline_secondary = numeric(),
    Secondary_aligned = logical(), Secondary_exists = logical(),
    Neighbor_interference = logical(), Regional_noise = numeric(),
    Called_signal = numeric(), Alternate_signal = numeric(),
    AB1_peak_coord = integer(), Detected_apex_coord = integer(),
    Primary_resolution_class = character(),
    stringsAsFactors = FALSE
  )
  if (is.null(results) || !length(results)) return(empty)
  asg <- if (is.data.frame(read_assignments) && nrow(read_assignments) &&
             "Source_ID" %in% names(read_assignments)) {
    read_assignments
  } else {
    NULL
  }
  sample_filter <- if (!is.null(sample_filter) && length(sample_filter)) {
    as.character(sample_filter)
  } else {
    character()
  }
  parts <- lapply(names(results), function(nm) {
    if (length(sample_filter) && !(nm %in% sample_filter)) return(NULL)
    r <- results[[nm]]
    if (exists("pitax_is_failed_read", mode = "function") && isTRUE(pitax_is_failed_read(r))) {
      return(NULL)
    }
    sr <- r$site_review
    if (!is.data.frame(sr) || !nrow(sr)) return(NULL)
    sr <- pitax_ensure_initial_state(sr)
    auto <- sr[as.character(sr$Initial_state) == "AUTO_RESOLVED", , drop = FALSE]
    if (!nrow(auto)) return(NULL)
    lo <- suppressWarnings(as.integer(r$curation$trim_start)[1])
    if (!is.finite(lo)) lo <- 1L
    trimmed <- as.integer(auto$Position) - lo + 1L
    isolate <- NA_character_
    locus <- NA_character_
    direction <- NA_character_
    final_name <- NA_character_
    if (!is.null(asg)) {
      row <- asg[match(nm, as.character(asg$Source_ID)), , drop = FALSE]
      if (nrow(row) && !all(is.na(row$Source_ID))) {
        if ("Isolate" %in% names(row)) isolate <- as.character(row$Isolate[1])
        if ("Locus" %in% names(row)) locus <- as.character(row$Locus[1])
        if ("Direction" %in% names(row)) direction <- as.character(row$Direction[1])
        if ("Final_Name" %in% names(row)) final_name <- as.character(row$Final_Name[1])
      }
    }
    get_chr <- function(col, default = "") {
      if (col %in% names(auto)) as.character(auto[[col]]) else rep(default, nrow(auto))
    }
    get_num <- function(col) {
      if (col %in% names(auto)) as.numeric(auto[[col]]) else rep(NA_real_, nrow(auto))
    }
    get_int <- function(col) {
      if (col %in% names(auto)) as.integer(auto[[col]]) else rep(NA_integer_, nrow(auto))
    }
    get_log <- function(col) {
      if (col %in% names(auto)) as.logical(auto[[col]]) else rep(NA, nrow(auto))
    }
    data.frame(
      Sample = nm,
      Isolate = if (is.na(isolate)) "" else isolate,
      Locus = if (is.na(locus)) "" else locus,
      Direction = if (is.na(direction)) "" else direction,
      Final_Name = if (is.na(final_name)) "" else final_name,
      Original_AB1_position = as.integer(auto$Position),
      Trimmed_position = as.integer(trimmed),
      Original_base = get_chr("Original"),
      Secondary_base = get_chr("Secondary_base"),
      Automated_base = get_chr("Automated"),
      Final_base = get_chr("Final"),
      Phred_quality = get_num("Quality"),
      Raw_secondary_ratio = get_num("Ratio"),
      Baseline_corrected_ratio = get_num("Ratio_bc"),
      Artifact_class = get_chr("Artifact_class", NA_character_),
      Decision_rule = get_chr("Rule"),
      Resolution_reason = get_chr("Reason"),
      Review_status = get_chr("Review_state"),
      Initial_state = get_chr("Initial_state"),
      Peak_offset = get_int("Peak_offset"),
      Primary_prominence = get_num("Primary_prominence"),
      Secondary_prominence = get_num("Secondary_prominence"),
      Primary_rel_fwhm = get_num("Primary_rel_fwhm"),
      Secondary_rel_fwhm = get_num("Secondary_rel_fwhm"),
      Baseline_primary = get_num("Baseline_primary"),
      Baseline_secondary = get_num("Baseline_secondary"),
      Secondary_aligned = get_log("Secondary_aligned"),
      Secondary_exists = get_log("Secondary_exists"),
      Neighbor_interference = get_log("Neighbor_interference"),
      Regional_noise = get_num("Regional_noise"),
      Called_signal = get_num("Called_signal"),
      Alternate_signal = get_num("Alternate_signal"),
      AB1_peak_coord = get_int("AB1_peak_coord"),
      Detected_apex_coord = get_int("Detected_apex_coord"),
      Primary_resolution_class = get_chr("Primary_resolution_class", NA_character_),
      stringsAsFactors = FALSE
    )
  })
  parts <- Filter(Negate(is.null), parts)
  if (!length(parts)) return(empty)
  out <- do.call(rbind, parts)
  rownames(out) <- NULL
  out
}

# Count reads that have a frozen site-decision table (eligible for QR queue build).
pitax_quick_review_frozen_read_count <- function(results) {
  if (is.null(results) || !length(results)) return(0L)
  sum(vapply(results, function(r) {
    is.data.frame(r$site_review) && isTRUE(r$site_review_meta$frozen)
  }, logical(1)))
}

# Screen state for Quick Review. Empty PENDING alone never implies "complete".
# States: trimming_not_started | trimming_in_progress | processed_no_reviewable |
#         queue_empty | active | completed
pitax_quick_review_screen_state <- function(results,
                                            complete_flag = FALSE,
                                            trimming_active = FALSE) {
  complete_flag <- isTRUE(complete_flag)
  trimming_active <- isTRUE(trimming_active)
  has_results <- is.list(results) && length(results) > 0
  queue <- pitax_build_pending_queue(results)
  queue_n <- if (is.data.frame(queue)) nrow(queue) else 0L
  frozen_n <- pitax_quick_review_frozen_read_count(results)

  if (trimming_active) {
    return(list(
      state = "trimming_in_progress",
      title = "Trimming in progress",
      detail = "Wait for trimming to finish before reviewing flagged sites.",
      queue_n = queue_n,
      frozen_n = frozen_n
    ))
  }
  if (!has_results) {
    return(list(
      state = "trimming_not_started",
      title = "Trimming has not started",
      detail = "Upload AB1 files, complete Assign, then Start trimming. Quick Review opens after a finished trim run.",
      queue_n = 0L,
      frozen_n = 0L
    ))
  }
  if (queue_n > 0L) {
    return(list(
      state = "active",
      title = "Quick Review",
      detail = sprintf("%d site(s) waiting for a decision.", queue_n),
      queue_n = queue_n,
      frozen_n = frozen_n
    ))
  }
  if (complete_flag) {
    return(list(
      state = "completed",
      title = "Quick Review complete",
      detail = "Queue finished - no wrap back to the start.",
      queue_n = 0L,
      frozen_n = frozen_n
    ))
  }
  if (frozen_n < 1L) {
    return(list(
      state = "processed_no_reviewable",
      title = "No reviewable site decisions yet",
      detail = "Trimmed reads are present, but no frozen site-decision table is available. Rebuild site decisions from QC Overview, or re-trim if processing failed.",
      queue_n = 0L,
      frozen_n = 0L
    ))
  }
  list(
    state = "queue_empty",
    title = "No sites need review",
    detail = "This trim run produced no PENDING sites. Continue to the next PROCESS step when ready.",
    queue_n = 0L,
    frozen_n = frozen_n
  )
}

# Mark consecutive same-direction displacements; force PENDING when local
# primary morphology is also weak. Never mutates AB1 peak coordinates.
pitax_annotate_systematic_displacement <- function(site_review, morph_list, keep, params = NULL) {
  params <- pitax_site_decision_settings(params)
  if (!is.data.frame(site_review) || !nrow(site_review)) return(site_review)
  if (!"Primary_resolution_class" %in% names(site_review)) {
    site_review$Primary_resolution_class <- NA_character_
  }
  n <- nrow(site_review)
  offsets <- rep(NA_real_, n)
  for (j in seq_len(n)) {
    m <- if (j <= length(morph_list)) morph_list[[j]] else NULL
    if (!is.list(m)) next
    ab1 <- suppressWarnings(as.integer(m$ab1_peak_coord)[1])
    apex <- suppressWarnings(as.integer(m$detected_apex_coord)[1])
    if (is.finite(ab1) && is.finite(apex)) offsets[j] <- as.numeric(apex - ab1)
  }
  signs <- sign(offsets)
  signs[!is.finite(offsets) | abs(offsets) < 2] <- 0
  i <- 1L
  while (i <= n) {
    if (!is.finite(signs[i]) || signs[i] == 0) {
      i <- i + 1L
      next
    }
    j <- i
    while (j <= n && is.finite(signs[j]) && signs[j] == signs[i]) j <- j + 1L
    if ((j - i) >= 3L) {
      for (k in seq.int(i, j - 1L)) {
        cls <- as.character(site_review$Primary_resolution_class[k])
        if (cls %in% pitax_primary_resolution_review_classes()) next
        prom <- suppressWarnings(as.numeric(site_review$Primary_prominence[k])[1])
        fwhm <- suppressWarnings(as.numeric(site_review$Primary_rel_fwhm[k])[1])
        poor <- (!is.finite(prom) || prom < as.numeric(params$morph_min_prominence)) ||
          (is.finite(fwhm) && fwhm > as.numeric(params$morph_max_rel_fwhm))
        if (!isTRUE(poor)) next
        site_review$Primary_resolution_class[k] <- "SYSTEMATIC_REGIONAL_DISPLACEMENT"
        if (as.character(site_review$Review_state[k]) %in% c("RETAINED", "AUTO_RESOLVED")) {
          site_review$Review_state[k] <- "PENDING"
          site_review$Automated[k] <- "N"
          site_review$Final[k] <- "N"
          site_review$Initial_state[k] <- "PENDING"
          site_review$Rule[k] <- "MORPH_SYSTEMATIC_DISPLACEMENT"
          site_review$Reason[k] <- "PRIMARY_RESOLUTION_REVIEW"
        }
      }
    }
    i <- j
  }
  site_review
}

# Annotate consecutive PENDING sites with Cluster_id (gap <= cluster_gap_max).
pitax_annotate_pending_clusters <- function(site_review, params = NULL) {
  params <- pitax_site_decision_settings(params)
  if (!is.data.frame(site_review) || !nrow(site_review)) return(site_review)
  if (!"Cluster_id" %in% names(site_review)) site_review$Cluster_id <- NA_integer_
  site_review$Cluster_id <- NA_integer_
  pending <- which(as.character(site_review$Review_state) == "PENDING")
  if (!length(pending)) return(site_review)
  gap_max <- as.integer(params$cluster_gap_max)[1]
  if (!is.finite(gap_max) || gap_max < 0L) gap_max <- 1L
  positions <- as.integer(site_review$Position[pending])
  ord <- order(positions)
  pending <- pending[ord]
  positions <- positions[ord]
  cid <- 1L
  site_review$Cluster_id[pending[1]] <- cid
  if (length(pending) > 1L) {
    for (k in 2:length(pending)) {
      if (positions[k] - positions[k - 1L] > gap_max + 1L) cid <- cid + 1L
      site_review$Cluster_id[pending[k]] <- cid
    }
  }
  site_review
}

# Summarize PENDING clusters for one site_review table.
pitax_build_pending_clusters <- function(site_review, trim_start = NA_integer_, trim_end = NA_integer_,
                                         params = NULL) {
  params <- pitax_site_decision_settings(params)
  empty_clusters <- data.frame(
    Cluster_id = integer(), Start = integer(), End = integer(), N = integer(),
    Touches_trim_start = logical(), Touches_trim_end = logical(),
    Artifact_mix = character(), Suggest_trim = logical(),
    stringsAsFactors = FALSE
  )
  if (!is.data.frame(site_review) || !nrow(site_review)) {
    return(list(clusters = empty_clusters, read_degraded = FALSE))
  }
  sr <- pitax_annotate_pending_clusters(site_review, params)
  pending <- sr[as.character(sr$Review_state) == "PENDING" & is.finite(sr$Cluster_id), , drop = FALSE]
  if (!nrow(pending)) {
    return(list(clusters = empty_clusters, read_degraded = FALSE))
  }
  trim_start <- suppressWarnings(as.integer(trim_start)[1])
  trim_end <- suppressWarnings(as.integer(trim_end)[1])
  ids <- sort(unique(as.integer(pending$Cluster_id)))
  rows <- lapply(ids, function(id) {
    sub <- pending[pending$Cluster_id == id, , drop = FALSE]
    st <- min(as.integer(sub$Position))
    en <- max(as.integer(sub$Position))
    arts <- unique(as.character(sub$Artifact_class))
    arts <- arts[!is.na(arts) & nzchar(arts)]
    touch_start <- is.finite(trim_start) && st <= trim_start + 2L
    touch_end <- is.finite(trim_end) && en >= trim_end - 2L
    data.frame(
      Cluster_id = as.integer(id),
      Start = as.integer(st),
      End = as.integer(en),
      N = as.integer(nrow(sub)),
      Touches_trim_start = touch_start,
      Touches_trim_end = touch_end,
      Artifact_mix = if (length(arts)) paste(arts, collapse = ",") else "",
      Suggest_trim = touch_start || touch_end,
      stringsAsFactors = FALSE
    )
  })
  clusters <- do.call(rbind, rows)
  rownames(clusters) <- NULL
  n_keep <- nrow(sr)
  pending_n <- nrow(pending)
  density <- if (n_keep > 0) pending_n / n_keep else 0
  max_span <- if (nrow(clusters)) max(clusters$End - clusters$Start + 1L) else 0L
  degraded <- is.finite(density) &&
    density >= as.numeric(params$morph_degraded_pending_density) &&
    max_span >= as.integer(params$morph_degraded_min_span)[1]
  list(clusters = clusters, read_degraded = isTRUE(degraded), site_review = sr)
}

pitax_cluster_for_position <- function(site_review, position, trim_start = NA_integer_,
                                       trim_end = NA_integer_, params = NULL) {
  position <- as.integer(position)[1]
  built <- pitax_build_pending_clusters(site_review, trim_start, trim_end, params)
  if (!nrow(built$clusters)) return(NULL)
  idx <- which(as.integer(site_review$Position) == position)
  if (!length(idx)) return(NULL)
  cid <- suppressWarnings(as.integer(site_review$Cluster_id[idx[1]])[1])
  if (!is.finite(cid)) return(NULL)
  cl <- built$clusters[built$clusters$Cluster_id == cid, , drop = FALSE]
  if (!nrow(cl)) return(NULL)
  positions <- as.integer(site_review$Position[
    as.character(site_review$Review_state) == "PENDING" &
      as.integer(site_review$Cluster_id) == cid
  ])
  list(
    cluster = cl[1, , drop = FALSE],
    positions = positions,
    read_degraded = isTRUE(built$read_degraded)
  )
}

# Apply a regional Quick Review action to every PENDING site in a cluster.
# Audits each base individually. Never bulk-confirms originals.
pitax_site_review_apply_region <- function(result, positions, action, settings = NULL) {
  result <- ensure_curation_state(result)
  positions <- sort(unique(as.integer(positions)))
  positions <- positions[is.finite(positions)]
  action <- toupper(as.character(action)[1])
  allowed <- c("SKIP_REGION", "KEEP_N", "FLAG_RESEQUENCE")
  if (!action %in% allowed) {
    stop("Unsupported regional action. Bulk confirm of originals is not allowed.", call. = FALSE)
  }
  if (identical(action, "FLAG_RESEQUENCE")) {
    meta <- if (is.list(result$site_review_meta)) result$site_review_meta else empty_site_review_meta()
    meta$resequence_flag <- TRUE
    meta$resequence_reason <- "Operator flagged severely degraded read for resequencing"
    result$site_review_meta <- meta
    if (is.data.frame(result$curation$audit_log)) {
      result$curation$audit_log <- rbind(
        result$curation$audit_log,
        data.frame(
          Timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
          Transaction_ID = paste0("reseq-", format(Sys.time(), "%Y%m%d%H%M%S")),
          Revision = as.integer(result$curation$revision)[1],
          Action = "FLAG_RESEQUENCE",
          Position = NA_integer_,
          Before = "",
          After = "",
          Method = "Quick Review region",
          Evidence = "OPERATOR",
          Details = meta$resequence_reason,
          stringsAsFactors = FALSE
        )
      )
    }
    return(result)
  }
  # SKIP_REGION and KEEP_N: both leave bases as N / SKIPPED with per-base audit.
  for (pos in positions) {
    if (!is.data.frame(result$site_review) || !any(result$site_review$Position == pos)) next
    st <- as.character(result$site_review$Review_state[result$site_review$Position == pos][1])
    if (!identical(st, "PENDING")) next
    result <- pitax_site_review_apply_decision(
      result, pos, "SKIP", settings = settings
    )
    # Relabel audit evidence for regional intent without changing sequence outcome.
    if (is.data.frame(result$curation$audit_log) && nrow(result$curation$audit_log)) {
      last <- nrow(result$curation$audit_log)
      result$curation$audit_log$Evidence[last] <- action
      result$curation$audit_log$Details[last] <- paste0(
        if (identical(action, "KEEP_N")) "Keep unresolved as N (region)" else "Skip region",
        "; position ", pos
      )
      result$curation$audit_log$Method[last] <- "Quick Review region"
    }
  }
  result
}

# Retained-window Phred/PCON vector (never invents quality).
pitax_retained_quality_vector <- function(result) {
  pcon <- pitax_extract_pcon_from_result(result)
  lo <- suppressWarnings(as.integer(result$curation$trim_start)[1])
  hi <- suppressWarnings(as.integer(result$curation$trim_end)[1])
  n <- nchar(sanitize_dna(if (!is.null(result$raw_seq)) result$raw_seq else ""))
  if (!isTRUE(pcon$ok) || !is.finite(lo) || !is.finite(hi) || lo < 1L || hi < lo || lo > n) {
    return(list(ok = FALSE, values = numeric(), status = if (is.list(pcon)) pcon$status else "unavailable"))
  }
  hi <- min(hi, n, length(pcon$values))
  list(ok = TRUE, values = as.numeric(pcon$values[seq.int(lo, hi)]), status = pcon$status)
}

# Independent read-quality metrics for stratified validation.
pitax_read_quality_metrics <- function(result) {
  lo <- suppressWarnings(as.integer(result$curation$trim_start)[1])
  hi <- suppressWarnings(as.integer(result$curation$trim_end)[1])
  retained_len <- if (is.finite(lo) && is.finite(hi) && hi >= lo) as.integer(hi - lo + 1L) else 0L
  qv <- pitax_retained_quality_vector(result)
  if (!isTRUE(qv$ok) || !length(qv$values)) {
    return(list(
      pcon_ok = FALSE, mean_q = NA_real_, median_q = NA_real_,
      q20_fraction = NA_real_, q30_fraction = NA_real_,
      retained_length = retained_len, quality_stratum = "no_pcon"
    ))
  }
  vals <- qv$values[is.finite(qv$values)]
  mean_q <- if (length(vals)) mean(vals) else NA_real_
  median_q <- if (length(vals)) stats::median(vals) else NA_real_
  q20 <- if (length(vals)) mean(vals >= 20) else NA_real_
  q30 <- if (length(vals)) mean(vals >= 30) else NA_real_
  list(
    pcon_ok = TRUE,
    mean_q = as.numeric(mean_q),
    median_q = as.numeric(median_q),
    q20_fraction = as.numeric(q20),
    q30_fraction = as.numeric(q30),
    retained_length = retained_len,
    quality_stratum = pitax_quality_stratum(mean_q, median_q, q20, q30)
  )
}

# Stratify reads for false-positive analysis. Poor-quality legitimate flags
# must not be suppressed to improve global pending totals.
pitax_quality_stratum <- function(mean_q, median_q, q20_fraction, q30_fraction) {
  mean_q <- suppressWarnings(as.numeric(mean_q)[1])
  median_q <- suppressWarnings(as.numeric(median_q)[1])
  q20_fraction <- suppressWarnings(as.numeric(q20_fraction)[1])
  q30_fraction <- suppressWarnings(as.numeric(q30_fraction)[1])
  if (!is.finite(mean_q) || !is.finite(q20_fraction)) return("no_pcon")
  # High: strong overall Phred with substantial Q30 content.
  q30_ok <- is.finite(q30_fraction) && q30_fraction >= 0.40
  med_ok <- is.finite(median_q) && median_q >= 30
  if (mean_q >= 28 && q20_fraction >= 0.80 && (q30_ok || med_ok)) {
    return("high")
  }
  # Moderate: usable but not pristine.
  if (mean_q >= 20 && q20_fraction >= 0.55) return("moderate")
  "poor"
}

# Site-level v1 vs v2 decision comparison (same trim window / sample set).
pitax_compare_site_decision_engines <- function(results_v1, results_v2) {
  empty <- data.frame(
    Sample = character(), Position = integer(), Original = character(),
    State_v1 = character(), Rule_v1 = character(), Reason_v1 = character(),
    State_v2 = character(), Rule_v2 = character(), Reason_v2 = character(),
    Artifact_v2 = character(), Quality = numeric(), Change = character(),
    stringsAsFactors = FALSE
  )
  if (is.null(results_v1) || is.null(results_v2) || !length(results_v1) || !length(results_v2)) {
    return(empty)
  }
  samples <- intersect(names(results_v1), names(results_v2))
  if (!length(samples)) return(empty)
  parts <- lapply(samples, function(nm) {
    s1 <- results_v1[[nm]]$site_review
    s2 <- results_v2[[nm]]$site_review
    if (!is.data.frame(s1) || !is.data.frame(s2) || !nrow(s1) || !nrow(s2)) return(NULL)
    m <- merge(
      data.frame(
        Position = as.integer(s1$Position),
        Original = as.character(s1$Original),
        State_v1 = as.character(s1$Review_state),
        Rule_v1 = as.character(s1$Rule),
        Reason_v1 = as.character(s1$Reason),
        Quality = as.numeric(s1$Quality),
        stringsAsFactors = FALSE
      ),
      data.frame(
        Position = as.integer(s2$Position),
        State_v2 = as.character(s2$Review_state),
        Rule_v2 = as.character(s2$Rule),
        Reason_v2 = as.character(s2$Reason),
        Artifact_v2 = if ("Artifact_class" %in% names(s2)) as.character(s2$Artifact_class) else NA_character_,
        stringsAsFactors = FALSE
      ),
      by = "Position", all = FALSE
    )
    if (!nrow(m)) return(NULL)
    change <- ifelse(m$State_v1 == m$State_v2, "unchanged",
                     paste0(m$State_v1, "->", m$State_v2))
    data.frame(
      Sample = nm,
      Position = as.integer(m$Position),
      Original = as.character(m$Original),
      State_v1 = as.character(m$State_v1),
      Rule_v1 = as.character(m$Rule_v1),
      Reason_v1 = as.character(m$Reason_v1),
      State_v2 = as.character(m$State_v2),
      Rule_v2 = as.character(m$Rule_v2),
      Reason_v2 = as.character(m$Reason_v2),
      Artifact_v2 = as.character(m$Artifact_v2),
      Quality = as.numeric(m$Quality),
      Change = as.character(change),
      stringsAsFactors = FALSE
    )
  })
  parts <- Filter(Negate(is.null), parts)
  if (!length(parts)) return(empty)
  out <- do.call(rbind, parts)
  rownames(out) <- NULL
  out
}

pitax_diagnostics_by_stratum <- function(per_sample) {
  empty <- data.frame(
    Quality_stratum = character(), N_reads = integer(),
    Pending_total = integer(), Pending_mean = numeric(), Pending_median = numeric(),
    Auto_resolved_mean = numeric(), Pending_pct_mean = numeric(),
    stringsAsFactors = FALSE
  )
  if (!is.data.frame(per_sample) || !nrow(per_sample) ||
      !"Quality_stratum" %in% names(per_sample)) {
    return(empty)
  }
  strata <- unique(as.character(per_sample$Quality_stratum))
  rows <- lapply(strata, function(st) {
    sub <- per_sample[as.character(per_sample$Quality_stratum) == st, , drop = FALSE]
    data.frame(
      Quality_stratum = st,
      N_reads = as.integer(nrow(sub)),
      Pending_total = as.integer(sum(sub$PENDING, na.rm = TRUE)),
      Pending_mean = mean(sub$PENDING, na.rm = TRUE),
      Pending_median = stats::median(sub$PENDING, na.rm = TRUE),
      Auto_resolved_mean = mean(sub$AUTO_RESOLVED, na.rm = TRUE),
      Pending_pct_mean = mean(sub$PENDING_pct, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# Diagnostic summary for one or more results (Phase 0 / regression).
pitax_site_decision_diagnostics <- function(results, sample_names = NULL) {
  if (is.null(results) || !length(results)) {
    return(list(
      per_sample = data.frame(),
      by_rule = data.frame(),
      pending_quality = data.frame(),
      positions = data.frame(),
      clusters = data.frame(),
      by_stratum = data.frame(),
      rollup = list(samples = 0L, pending_total = 0L, pending_per_sample_mean = NA_real_)
    ))
  }
  if (is.null(names(results)) || !length(names(results))) {
    names(results) <- paste0("S", seq_along(results))
  }
  if (!is.null(sample_names) && length(sample_names) == length(results)) {
    names(results) <- as.character(sample_names)
  }
  per_sample <- list()
  by_rule <- list()
  pending_quality <- list()
  positions <- list()
  clusters_out <- list()
  for (nm in names(results)) {
    r <- results[[nm]]
    sr <- if (is.data.frame(r$site_review)) r$site_review else empty_site_review()
    meta <- if (is.list(r$site_review_meta)) r$site_review_meta else empty_site_review_meta()
    st <- pitax_site_review_stats(sr, meta)
    lo <- suppressWarnings(as.integer(r$curation$trim_start)[1])
    hi <- suppressWarnings(as.integer(r$curation$trim_end)[1])
    built <- pitax_build_pending_clusters(sr, lo, hi)
    pending <- sr[as.character(sr$Review_state) == "PENDING", , drop = FALSE]
    qm <- pitax_read_quality_metrics(r)
    retained_n <- as.integer(st$RETAINED + st$AUTO_RESOLVED + st$PENDING +
                               st$RESOLVED + st$SKIPPED)
    if (!is.finite(retained_n) || retained_n < 1L) retained_n <- max(1L, as.integer(qm$retained_length))
    pending_pct <- 100 * as.numeric(st$PENDING) / retained_n
    per_sample[[length(per_sample) + 1L]] <- data.frame(
      Sample = nm,
      Engine = if (!is.null(meta$engine)) as.character(meta$engine)[1] else NA_character_,
      Quality_stratum = as.character(qm$quality_stratum),
      Mean_Q = as.numeric(qm$mean_q),
      Median_Q = as.numeric(qm$median_q),
      Q20_fraction = as.numeric(qm$q20_fraction),
      Q30_fraction = as.numeric(qm$q30_fraction),
      Retained_length = as.integer(qm$retained_length),
      Trim_start = lo,
      Trim_end = hi,
      PENDING = as.integer(st$PENDING),
      PENDING_initial = as.integer(st$PENDING_initial),
      PENDING_pct = as.numeric(pending_pct),
      RETAINED = as.integer(st$RETAINED),
      AUTO_RESOLVED = as.integer(st$AUTO_RESOLVED),
      Clusters = as.integer(nrow(built$clusters)),
      Read_degraded_hint = isTRUE(built$read_degraded),
      stringsAsFactors = FALSE
    )
    if (nrow(pending)) {
      tab <- as.data.frame(table(Rule = as.character(pending$Rule), Reason = as.character(pending$Reason)),
                           stringsAsFactors = FALSE)
      if (nrow(tab)) {
        tab$Sample <- nm
        tab$Quality_stratum <- as.character(qm$quality_stratum)
        by_rule[[length(by_rule) + 1L]] <- tab
      }
      pending_quality[[length(pending_quality) + 1L]] <- data.frame(
        Sample = nm,
        Position = as.integer(pending$Position),
        Quality = as.numeric(pending$Quality),
        Rule = as.character(pending$Rule),
        Reason = as.character(pending$Reason),
        Quality_stratum = as.character(qm$quality_stratum),
        stringsAsFactors = FALSE
      )
      positions[[length(positions) + 1L]] <- data.frame(
        Sample = nm,
        Position = as.integer(pending$Position),
        Rel_position = if (is.finite(lo) && is.finite(hi) && hi > lo) {
          (as.integer(pending$Position) - lo) / (hi - lo)
        } else {
          NA_real_
        },
        Quality_stratum = as.character(qm$quality_stratum),
        stringsAsFactors = FALSE
      )
    }
    if (nrow(built$clusters)) {
      cl <- built$clusters
      cl$Sample <- nm
      cl$Quality_stratum <- as.character(qm$quality_stratum)
      clusters_out[[length(clusters_out) + 1L]] <- cl
    }
  }
  bind <- function(x) {
    if (!length(x)) return(data.frame())
    out <- do.call(rbind, x)
    rownames(out) <- NULL
    out
  }
  ps <- bind(per_sample)
  by_stratum <- pitax_diagnostics_by_stratum(ps)
  rollup <- list(
    samples = as.integer(nrow(ps)),
    pending_total = as.integer(sum(ps$PENDING, na.rm = TRUE)),
    pending_per_sample_mean = if (nrow(ps)) mean(ps$PENDING, na.rm = TRUE) else NA_real_,
    pending_per_sample_median = if (nrow(ps)) stats::median(ps$PENDING, na.rm = TRUE) else NA_real_,
    # Global pending mean is NOT a success metric when the set mixes poor reads.
    note = "Stratify by Quality_stratum; focus false-positive reduction on high/moderate reads."
  )
  list(
    per_sample = ps,
    by_rule = bind(by_rule),
    pending_quality = bind(pending_quality),
    positions = bind(positions),
    clusters = bind(clusters_out),
    by_stratum = by_stratum,
    rollup = rollup
  )
}
