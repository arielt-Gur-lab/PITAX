# ============================================================
# Sequence / primer / chromatogram tools
# ============================================================

# Full IUPAC DNA alphabet used for curated / consensus / export sequences.
# Unknown symbols become N so length and base positions stay aligned.
pitax_iupac_alphabet <- function() {
  c("A", "C", "G", "T", "R", "Y", "S", "W", "K", "M", "B", "D", "H", "V", "N")
}

sanitize_dna <- function(x) {
  x <- toupper(gsub("\\s+", "", ifelse(is.null(x), "", as.character(x))))
  gsub("[^ACGTRYSWKMBDHVN]", "N", x)
}

# Primer matching historically expects ACGTN only. Ambiguity codes are stripped
# here on purpose so regional primer identity scoring is unchanged; do not use
# this for curated analysis sequences (use sanitize_dna instead).
sanitize_primer_dna <- function(x) {
  x <- toupper(gsub("\\s+", "", ifelse(is.null(x), "", as.character(x))))
  gsub("[^ACGTN]", "", x)
}

reverse_complement <- function(x) {
  x <- sanitize_dna(x)
  if (!nzchar(x)) return("")
  chars <- strsplit(x, "")[[1]]
  map <- c(
    A = "T", C = "G", G = "C", T = "A",
    R = "Y", Y = "R", S = "S", W = "W", K = "M", M = "K",
    B = "V", V = "B", D = "H", H = "D", N = "N"
  )
  paste(rev(unname(map[chars])), collapse = "")
}

sequence_gc <- function(x) {
  x <- sanitize_dna(x)
  if (!nzchar(x)) return(NA_real_)
  b <- strsplit(x, "")[[1]]
  valid <- b %in% c("A", "C", "G", "T")
  if (!any(valid)) return(NA_real_)
  round(100 * mean(b[valid] %in% c("G", "C")), 2)
}

sequence_n_count <- function(x) {
  x <- sanitize_dna(x)
  if (!nzchar(x)) return(0L)
  sum(strsplit(x, "")[[1]] == "N")
}

empty_primer_match <- function(primer = "") {
  data.frame(
    orientation = NA_character_, start = NA_integer_, end = NA_integer_,
    identity = NA_real_, matches = NA_integer_, primer_length = nchar(primer),
    query = primer, target = NA_character_, search_from = NA_integer_,
    search_to = NA_integer_, stringsAsFactors = FALSE
  )
}

# Search a defined region for one defined sequence orientation.
# This avoids the old behaviour of choosing a high-scoring site anywhere in the read.
regional_primer_match <- function(sequence, query, search_from = 1L, search_to = NULL) {
  sequence <- sanitize_primer_dna(sequence)
  query <- sanitize_primer_dna(query)
  n <- nchar(sequence)
  L <- nchar(query)

  if (!nzchar(query) || !n || L > n) return(empty_primer_match(query))

  if (is.null(search_to) || is.na(search_to)) search_to <- n
  search_from <- max(1L, as.integer(search_from))
  search_to <- min(n, as.integer(search_to))
  last_start <- min(search_to - L + 1L, n - L + 1L)
  if (last_start < search_from) return(empty_primer_match(query))

  qchars <- strsplit(query, "")[[1]]
  best <- NULL
  for (i in seq.int(search_from, last_start)) {
    target <- substr(sequence, i, i + L - 1L)
    tchars <- strsplit(target, "")[[1]]
    comparable <- qchars != "N" & tchars != "N"
    denom <- sum(comparable)
    matches <- if (denom > 0) sum(qchars[comparable] == tchars[comparable]) else 0L
    identity <- if (denom > 0) 100 * matches / denom else 0
    row <- data.frame(
      orientation = "expected", start = i, end = i + L - 1L,
      identity = identity, matches = matches, primer_length = L,
      query = query, target = target, search_from = search_from,
      search_to = search_to, stringsAsFactors = FALSE
    )
    if (is.null(best) || row$identity > best$identity) best <- row
  }
  best$identity <- round(best$identity, 1)
  best
}

# Biological primer model for a single Sanger read.
# Forward read:
#   - Forward sequencing primer is the start anchor. It may be absent from the called bases
#     because extension begins immediately after the primer.
#   - The opposite Reverse primer site, if reached, is expected as reverse-complement(R).
# Reverse read:
#   - Reverse sequencing primer is the start anchor.
#   - The opposite Forward primer site, if reached, is expected as reverse-complement(F).
# Unknown:
#   - both biological models are evaluated and the model with stronger positional evidence wins.
primer_model_matches <- function(result, settings) {
  if (!isTRUE(settings$enable_primer_mapping)) return(data.frame())
  seq <- sanitize_primer_dna(result$raw_seq)
  n <- nchar(seq)
  f <- sanitize_primer_dna(settings$forward_primer_seq)
  r <- sanitize_primer_dna(settings$reverse_primer_seq)
  direction <- ifelse(is.null(settings$sequencing_primer), "Forward", settings$sequencing_primer)
  expected_len <- suppressWarnings(as.integer(settings$expected_amplicon_len))
  if (is.na(expected_len) || expected_len < 1) expected_len <- n

  start_window <- min(n, max(80L, min(150L, round(expected_len * 0.20))))
  opposite_half_window <- max(100L, min(220L, round(expected_len * 0.25)))

  build_model <- function(dir) {
    rows <- list()
    if (dir == "Forward") {
      if (nzchar(f)) {
        m <- regional_primer_match(seq, f, 1L, start_window)
        rows[["Forward"]] <- cbind(
          data.frame(Primer="Forward", Role="Sequencing primer / read-start anchor",
                     Expected_sequence="as entered", stringsAsFactors=FALSE), m
        )
      }
      if (nzchar(r)) {
        q <- reverse_complement(r)
        center <- expected_len - nchar(r) + 1L
        lo <- max(start_window + 1L, center - opposite_half_window)
        hi <- min(n, center + opposite_half_window)
        # If the expected amplicon end is beyond the read, search the accessible downstream region.
        if (lo > hi) {
          lo <- max(start_window + 1L, floor(n * 0.35))
          hi <- n
        }
        m <- regional_primer_match(seq, q, lo, hi)
        rows[["Reverse"]] <- cbind(
          data.frame(Primer="Reverse", Role="Opposite primer site",
                     Expected_sequence="reverse-complement", stringsAsFactors=FALSE), m
        )
      }
    } else if (dir == "Reverse") {
      if (nzchar(r)) {
        m <- regional_primer_match(seq, r, 1L, start_window)
        rows[["Reverse"]] <- cbind(
          data.frame(Primer="Reverse", Role="Sequencing primer / read-start anchor",
                     Expected_sequence="as entered", stringsAsFactors=FALSE), m
        )
      }
      if (nzchar(f)) {
        q <- reverse_complement(f)
        center <- expected_len - nchar(f) + 1L
        lo <- max(start_window + 1L, center - opposite_half_window)
        hi <- min(n, center + opposite_half_window)
        if (lo > hi) {
          lo <- max(start_window + 1L, floor(n * 0.35))
          hi <- n
        }
        m <- regional_primer_match(seq, q, lo, hi)
        rows[["Forward"]] <- cbind(
          data.frame(Primer="Forward", Role="Opposite primer site",
                     Expected_sequence="reverse-complement", stringsAsFactors=FALSE), m
        )
      }
    }
    if (!length(rows)) return(data.frame())
    out <- do.call(rbind, rows)
    rownames(out) <- NULL
    out
  }

  if (direction %in% c("Forward", "Reverse")) {
    out <- build_model(direction)
    attr(out, "model_direction") <- direction
    return(out)
  }

  fm <- build_model("Forward")
  rm <- build_model("Reverse")
  score_model <- function(x) {
    if (!nrow(x)) return(-Inf)
    ids <- x$identity[is.finite(x$identity)]
    if (!length(ids)) return(-Inf)
    # Prioritise the start-anchor evidence, then opposite-primer evidence.
    roles <- x$Role
    start_id <- ids[1]
    start_rows <- which(grepl("read-start", roles))
    if (length(start_rows) && is.finite(x$identity[start_rows[1]])) start_id <- x$identity[start_rows[1]]
    opp_rows <- which(roles == "Opposite primer site")
    opp_id <- if (length(opp_rows) && is.finite(x$identity[opp_rows[1]])) x$identity[opp_rows[1]] else 0
    start_id + 0.7 * opp_id
  }
  if (score_model(fm) >= score_model(rm)) {
    attr(fm, "model_direction") <- "Forward (inferred)"
    fm
  } else {
    attr(rm, "model_direction") <- "Reverse (inferred)"
    rm
  }
}

primer_match_table <- function(result, settings) {
  pm <- primer_model_matches(result, settings)
  if (!nrow(pm)) {
    return(data.frame(
      Primer=character(), Name=character(), Role=character(), Expected=character(),
      Start=integer(), End=integer(), Identity_percent=numeric(), Support=character(),
      In_trimmed=character(), Search_region=character(), stringsAsFactors=FALSE
    ))
  }

  name_for <- function(type) {
    val <- if (type == "Forward") settings$forward_primer else settings$reverse_primer
    if (is.null(val) || !nzchar(val)) type else val
  }
  sm <- result$summary
  out <- data.frame(
    Primer = pm$Primer,
    Name = vapply(pm$Primer, name_for, character(1)),
    Role = pm$Role,
    Expected = pm$Expected_sequence,
    Start = pm$start,
    End = pm$end,
    Identity_percent = pm$identity,
    Support = ifelse(is.na(pm$identity), "Not detected",
                     ifelse(pm$identity >= 95, "Strong",
                            ifelse(pm$identity >= 85, "Moderate", "Weak"))),
    In_trimmed = ifelse(is.na(pm$start), "No",
                        ifelse(!is.na(sm$trim_start) & !is.na(sm$trim_end) &
                                 pm$start >= sm$trim_start & pm$end <= sm$trim_end, "Yes", "No")),
    Search_region = ifelse(is.na(pm$search_from), NA_character_, paste0(pm$search_from, "-", pm$search_to)),
    stringsAsFactors = FALSE
  )
  attr(out, "model_direction") <- attr(pm, "model_direction")
  out
}

primer_alignment_text <- function(result, settings) {
  pm_raw <- primer_model_matches(result, settings)
  if (!nrow(pm_raw)) return("No primer sequences supplied.")
  model <- attr(pm_raw, "model_direction")
  pieces <- c(paste0("Sequencing model: ", model), "")
  for (i in seq_len(nrow(pm_raw))) {
    m <- pm_raw[i, , drop=FALSE]
    if (is.na(m$start)) {
      pieces <- c(pieces, paste0(m$Primer, ": no site evaluated/detected."), "")
      next
    }
    qchars <- strsplit(m$query, "")[[1]]
    tchars <- strsplit(m$target, "")[[1]]
    marks <- ifelse(qchars == tchars & qchars != "N" & tchars != "N", "|", " ")
    pieces <- c(
      pieces,
      paste0(m$Primer, " primer - ", m$Role),
      paste0("Search region: bases ", m$search_from, "-", m$search_to,
             " | best site: ", m$start, "-", m$end,
             " | ", m$identity, "% identity | expected ", m$Expected_sequence),
      paste0("Primer  ", m$query),
      paste0("        ", paste(marks, collapse="")),
      paste0("Read    ", m$target),
      ""
    )
  }
  paste(pieces, collapse="\n")
}

# Convert trace-sample coordinates to a continuous base-position coordinate.
# Peak positions map exactly to integer base positions; points between peaks are interpolated.
trace_to_base_x <- function(peak_pos, trace_idx) {
  good <- which(is.finite(peak_pos) & peak_pos >= 1)
  if (length(good) < 2) return(rep(NA_real_, length(trace_idx)))
  approx(x=peak_pos[good], y=good, xout=trace_idx, rule=2, ties="ordered")$y
}

# Main chromatogram: X axis is BASE POSITION, not raw trace sample index.
draw_chromatogram <- function(result, settings, start_base=1L, visible_bases=50L) {
  trace <- result$trace
  peak_pos <- result$peak_pos
  cmap <- result$channel_map
  n <- length(peak_pos)
  visible_bases <- max(10L, min(as.integer(visible_bases), n))
  from_base <- max(1L, min(as.integer(start_base), max(1L, n-visible_bases+1L)))
  to_base <- min(n, from_base + visible_bases - 1L)

  x_from <- max(1L, peak_pos[from_base])
  x_to <- min(nrow(trace), peak_pos[to_base])
  idx <- seq.int(x_from, x_to)
  x_base <- trace_to_base_x(peak_pos, idx)
  vals <- trace[idx, , drop=FALSE]
  ymax <- max(vals, na.rm=TRUE)
  if (!is.finite(ymax) || ymax <= 0) ymax <- 1

  plot(x_base, trace[idx, cmap[["A"]]], type="l", col="green3", lwd=1,
       xlab="Base position", ylab="Signal", xlim=c(from_base, to_base), ylim=c(0, ymax*1.20),
       xaxt="n", main=paste0(result$sample_id, " - bases ", from_base, "-", to_base))
  lines(x_base, trace[idx, cmap[["C"]]], col="blue3", lwd=1)
  lines(x_base, trace[idx, cmap[["G"]]], col="black", lwd=1)
  lines(x_base, trace[idx, cmap[["T"]]], col="red3", lwd=1)

  # X-axis resolution adapts to zoom.
  axis_step <- if (visible_bases <= 30) 1L else if (visible_bases <= 60) 5L else if (visible_bases <= 120) 10L else 20L
  at <- seq(ceiling(from_base/axis_step)*axis_step, to_base, by=axis_step)
  if (!length(at)) at <- c(from_base, to_base)
  axis(1, at=at, labels=at)
  legend("topright", legend=c("A","C","G","T"), col=c("green3","blue3","black","red3"), lty=1, horiz=TRUE, bty="n")

  # Nucleotide labels: every base when zoomed in, progressively sparser when zoomed out.
  bases <- strsplit(result$raw_seq, "")[[1]]
  label_step <- if (visible_bases <= 50) 1L else if (visible_bases <= 100) 2L else if (visible_bases <= 160) 5L else 10L
  label_idx <- seq(from_base, to_base, by=label_step)
  text(label_idx, rep(ymax*1.045, length(label_idx)), labels=bases[label_idx], cex=if (visible_bases<=50) 0.78 else 0.62)

  sm <- result$summary
  if (!is.na(sm$trim_start) && sm$trim_start >= from_base && sm$trim_start <= to_base) abline(v=sm$trim_start, lty=2, lwd=2)
  if (!is.na(sm$trim_end) && sm$trim_end >= from_base && sm$trim_end <= to_base) abline(v=sm$trim_end, lty=2, lwd=2)

  if (isTRUE(settings$enable_primer_mapping)) {
    pm <- primer_match_table(result, settings)
    if (nrow(pm)) {
      for (i in seq_len(nrow(pm))) {
        s <- pm$Start[i]; e <- pm$End[i]
        if (!is.na(s) && e >= from_base && s <= to_base) {
          ss <- max(s, from_base); ee <- min(e, to_base)
          col <- if (pm$Primer[i] == "Forward") "darkorange" else "purple"
          rect(ss, ymax*1.09, ee, ymax*1.17, border=col, lwd=2)
          text(mean(c(ss,ee)), ymax*1.13, labels=paste0(pm$Primer[i], " primer"), cex=0.68, col=col)
        }
      }
    }
  }
}

# Overview connects read length, trimming and biologically constrained primer matches.
draw_amplicon_overview_empty <- function(message = NULL) {
  plot.new()
  if (!is.null(message) && nzchar(as.character(message)[1])) {
    title(main = as.character(message)[1], cex.main = 0.95, col.main = "#92400e")
  }
  invisible(NULL)
}

draw_amplicon_overview <- function(result, settings) {
  if (!is.list(result)) {
    draw_amplicon_overview_empty("No read overview available")
    return(invisible(NULL))
  }
  raw <- result$raw_seq
  if (is.null(raw)) {
    draw_amplicon_overview_empty("No read overview available")
    return(invisible(NULL))
  }
  # Base::nchar only; avoid S4 methods on unexpected types.
  n <- tryCatch(base::nchar(as.character(raw)[1], type = "chars", allowNA = TRUE), error = function(e) NA_integer_)
  n <- suppressWarnings(as.integer(n)[1])
  if (!is.finite(n) || is.na(n) || n < 1L) {
    draw_amplicon_overview_empty("No read overview available")
    return(invisible(NULL))
  }
  plot(c(1, n), c(0, 1), type = "n", xlab = "Base position", ylab = "", yaxt = "n", ylim = c(0, 1),
       main = paste0(result$sample_id, " - read / trim overview"))
  segments(1, 0.78, n, 0.78, lwd = 5, col = "grey70")
  text(1, 0.88, "RAW READ", adj = 0, cex = 0.8)
  sm <- result$summary
  if (is.data.frame(sm) && nrow(sm) && !is.na(sm$trim_start[1]) && !is.na(sm$trim_end[1])) {
    segments(sm$trim_start[1], 0.50, sm$trim_end[1], 0.50, lwd = 8, col = "steelblue")
    text(sm$trim_start[1], 0.61, "TRIMMED", adj = 0, cex = 0.8, col = "steelblue4")
  }

  if (isTRUE(settings$enable_primer_mapping)) {
    pm <- primer_match_table(result, settings)
    if (nrow(pm)) {
      for (i in seq_len(nrow(pm))) {
        if (is.na(pm$Start[i])) next
        y <- if (pm$Primer[i] == "Forward") 0.28 else 0.15
        col <- if (pm$Primer[i] == "Forward") "darkorange" else "purple"
        segments(pm$Start[i], y, pm$End[i], y, lwd = 8, col = col)
        text(pm$Start[i], y + 0.065, paste0(pm$Primer[i], " (", pm$Identity_percent[i], "%)"), adj = 0, cex = 0.70, col = col)
      }
    }
  }
  invisible(NULL)
}

make_sequence_preview <- function(result) {
  result <- ensure_curation_state(result)
  data.frame(
    Metric=c("Raw length","Curated length","GC % (curated)","N count (curated)","Current trim start","Current trim end","Automatic trim","Manual base edits","Curation revision"),
    Value=c(nchar(result$raw_seq),nchar(result$seq),sequence_gc(result$seq),sequence_n_count(result$seq),
            result$summary$trim_start,result$summary$trim_end,
            paste0(result$curation$auto_trim_start, "-", result$curation$auto_trim_end),
            nrow(result$curation$base_edits), result$curation$revision),
    stringsAsFactors=FALSE
  )
}


# ============================================================
# Ambiguous-peak / channel-competition review
# ============================================================

ambiguous_peak_defaults <- function() {
  list(
    strong_ratio = 1.25,
    moderate_ratio = 1.75,
    min_relative_signal = 0.20,
    max_trace_radius = 5L,
    auto_min_alt_to_called = 1.80,
    auto_min_alt_to_third = 2.00,
    auto_max_peak_offset = 2L,
    auto_min_relative_signal = 0.50
  )
}

ambiguous_peak_params_from_settings <- function(settings = NULL) {
  p <- ambiguous_peak_defaults()
  if (!is.null(settings) && is.list(settings)) {
    if (!is.null(settings$ambiguous_peak_strong_ratio) && is.finite(as.numeric(settings$ambiguous_peak_strong_ratio))) p$strong_ratio <- as.numeric(settings$ambiguous_peak_strong_ratio)
    if (!is.null(settings$ambiguous_peak_moderate_ratio) && is.finite(as.numeric(settings$ambiguous_peak_moderate_ratio))) p$moderate_ratio <- as.numeric(settings$ambiguous_peak_moderate_ratio)
    if (!is.null(settings$ambiguous_peak_min_relative_signal) && is.finite(as.numeric(settings$ambiguous_peak_min_relative_signal))) p$min_relative_signal <- as.numeric(settings$ambiguous_peak_min_relative_signal)
    if (!is.null(settings$auto_correct_min_alt_to_called) && is.finite(as.numeric(settings$auto_correct_min_alt_to_called))) p$auto_min_alt_to_called <- as.numeric(settings$auto_correct_min_alt_to_called)
    if (!is.null(settings$auto_correct_min_alt_to_third) && is.finite(as.numeric(settings$auto_correct_min_alt_to_third))) p$auto_min_alt_to_third <- as.numeric(settings$auto_correct_min_alt_to_third)
    if (!is.null(settings$auto_correct_max_peak_offset) && is.finite(as.numeric(settings$auto_correct_max_peak_offset))) p$auto_max_peak_offset <- as.integer(settings$auto_correct_max_peak_offset)
    if (!is.null(settings$auto_correct_min_relative_signal) && is.finite(as.numeric(settings$auto_correct_min_relative_signal))) p$auto_min_relative_signal <- as.numeric(settings$auto_correct_min_relative_signal)
  }
  p
}

# ============================================================
# Manual sequence curation state
# ============================================================

empty_curation_log <- function() {
  data.frame(
    Timestamp = character(), Transaction_ID = character(), Revision = integer(),
    Action = character(), Position = integer(), Before = character(), After = character(),
    Method = character(), Evidence = character(), Details = character(),
    stringsAsFactors = FALSE
  )
}

empty_base_edits <- function() {
  data.frame(Position = integer(), Original = character(), Edited = character(), stringsAsFactors = FALSE)
}

ensure_curation_state <- function(result) {
  if (is.null(result) || !is.list(result)) return(result)
  sm <- result$summary
  auto_start <- suppressWarnings(as.integer(if (!is.null(sm$trim_start)) sm$trim_start[1] else NA_integer_))
  auto_end <- suppressWarnings(as.integer(if (!is.null(sm$trim_end)) sm$trim_end[1] else NA_integer_))
  if (is.null(result$curation) || !is.list(result$curation)) {
    result$curation <- list(
      auto_trim_start = auto_start,
      auto_trim_end = auto_end,
      auto_seq = if (!is.null(result$seq)) as.character(result$seq) else "",
      auto_status = if (!is.null(sm$status)) as.character(sm$status[1]) else "OK",
      trim_start = auto_start,
      trim_end = auto_end,
      base_edits = empty_base_edits(),
      auto_base_edits = empty_base_edits(),
      reviewed_positions = integer(),
      revision = 0L,
      audit_log = empty_curation_log(),
      undo_stack = list(),
      redo_stack = list()
    )
  } else {
    if (is.null(result$curation$auto_trim_start)) result$curation$auto_trim_start <- auto_start
    if (is.null(result$curation$auto_trim_end)) result$curation$auto_trim_end <- auto_end
    if (is.null(result$curation$auto_seq)) result$curation$auto_seq <- if (!is.null(result$seq)) as.character(result$seq) else ""
    if (is.null(result$curation$auto_status)) result$curation$auto_status <- if (!is.null(sm$status)) as.character(sm$status[1]) else "OK"
    if (is.null(result$curation$trim_start)) result$curation$trim_start <- auto_start
    if (is.null(result$curation$trim_end)) result$curation$trim_end <- auto_end
    if (!is.data.frame(result$curation$base_edits)) result$curation$base_edits <- empty_base_edits()
    if (!is.data.frame(result$curation$auto_base_edits)) result$curation$auto_base_edits <- empty_base_edits()
    if (is.null(result$curation$reviewed_positions)) result$curation$reviewed_positions <- integer()
    if (is.null(result$curation$revision)) result$curation$revision <- 0L
    if (!is.data.frame(result$curation$audit_log)) result$curation$audit_log <- empty_curation_log()
    if (!is.list(result$curation$undo_stack)) result$curation$undo_stack <- list()
    if (!is.list(result$curation$redo_stack)) result$curation$redo_stack <- list()
  }
  result
}

curation_snapshot <- function(result) {
  result <- ensure_curation_state(result)
  list(
    trim_start = result$curation$trim_start,
    trim_end = result$curation$trim_end,
    base_edits = result$curation$base_edits,
    reviewed_positions = as.integer(result$curation$reviewed_positions)
  )
}

curated_raw_calls <- function(result) {
  result <- ensure_curation_state(result)
  chars <- strsplit(sanitize_dna(result$raw_seq), "")[[1]]
  edits <- result$curation$base_edits
  if (is.data.frame(edits) && nrow(edits)) {
    for (i in seq_len(nrow(edits))) {
      pos <- suppressWarnings(as.integer(edits$Position[i]))
      if (is.finite(pos) && pos >= 1 && pos <= length(chars)) chars[pos] <- toupper(as.character(edits$Edited[i]))
    }
  }
  chars
}

curation_rebuild <- function(result, settings = NULL) {
  result <- ensure_curation_state(result)
  chars <- curated_raw_calls(result)
  n <- length(chars)
  start <- suppressWarnings(as.integer(result$curation$trim_start))
  end <- suppressWarnings(as.integer(result$curation$trim_end))
  if (!is.finite(start) || !is.finite(end) || start < 1 || end < start || start > n) {
    seq_out <- ""
    current_len <- 0L
  } else {
    end <- min(end, n)
    result$curation$trim_end <- end
    seq_out <- paste0(chars[start:end], collapse = "")
    current_len <- nchar(seq_out)
  }
  result$seq <- seq_out
  if (!is.null(result$summary) && nrow(result$summary)) {
    if (!"auto_trim_start" %in% names(result$summary)) result$summary$auto_trim_start <- result$curation$auto_trim_start
    if (!"auto_trim_end" %in% names(result$summary)) result$summary$auto_trim_end <- result$curation$auto_trim_end
    if (!"auto_trimmed_length" %in% names(result$summary)) result$summary$auto_trimmed_length <- nchar(result$curation$auto_seq)
    result$summary$trim_start <- if (current_len) start else NA_integer_
    result$summary$trim_end <- if (current_len) end else NA_integer_
    result$summary$trimmed_length <- current_len
    result$summary$manual_curation <- if (result$curation$revision > 0L) "Yes" else "No"
    result$summary$curation_revision <- as.integer(result$curation$revision)
    result$summary$manual_base_edits <- if (is.data.frame(result$curation$base_edits)) nrow(result$curation$base_edits) else 0L
    if (!is.null(settings) && !is.null(settings$min_usable_len) && current_len > 0 && current_len < as.integer(settings$min_usable_len)) {
      result$summary$status <- "SHORT_AFTER_TRIMMING"
    } else if (current_len == 0L) {
      result$summary$status <- "FAILED_TRIMMING"
    } else {
      result$summary$status <- if (identical(result$curation$auto_status, "OK")) "OK" else result$curation$auto_status
    }
  }
  result
}

curation_restore_snapshot <- function(result, snapshot, settings = NULL) {
  result <- ensure_curation_state(result)
  result$curation$trim_start <- snapshot$trim_start
  result$curation$trim_end <- snapshot$trim_end
  result$curation$base_edits <- if (is.data.frame(snapshot$base_edits)) snapshot$base_edits else empty_base_edits()
  result$curation$reviewed_positions <- if (!is.null(snapshot$reviewed_positions)) as.integer(snapshot$reviewed_positions) else integer()
  curation_rebuild(result, settings)
}

curation_new_transaction_id <- function() {
  paste0(format(Sys.time(), "%Y%m%d%H%M%S"), "-", sprintf("%06d", sample.int(999999, 1)))
}

curation_commit <- function(result, new_snapshot, action_rows, settings = NULL, label = "Manual curation") {
  result <- ensure_curation_state(result)
  before <- curation_snapshot(result)
  txid <- curation_new_transaction_id()
  old_revision <- as.integer(result$curation$revision)
  result <- curation_restore_snapshot(result, new_snapshot, settings)
  result$curation$revision <- old_revision + 1L
  result <- curation_rebuild(result, settings)
  after <- curation_snapshot(result)

  if (is.null(action_rows) || !is.data.frame(action_rows) || !nrow(action_rows)) {
    action_rows <- data.frame(Action = label, Position = NA_integer_, Before = "", After = "", Method = "Manual", Evidence = "", Details = "", stringsAsFactors = FALSE)
  }
  required <- c("Action","Position","Before","After","Method","Evidence","Details")
  for (nm in required) if (!nm %in% names(action_rows)) action_rows[[nm]] <- if (nm == "Position") NA_integer_ else ""
  action_rows <- action_rows[, required, drop = FALSE]
  action_rows$Timestamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  action_rows$Transaction_ID <- txid
  action_rows$Revision <- as.integer(result$curation$revision)
  action_rows <- action_rows[, c("Timestamp","Transaction_ID","Revision", required), drop = FALSE]
  result$curation$audit_log <- rbind(result$curation$audit_log, action_rows)

  result$curation$undo_stack[[length(result$curation$undo_stack) + 1L]] <- list(
    id = txid, label = label, before = before, after = after
  )
  result$curation$redo_stack <- list()
  result
}

curation_undo <- function(result, settings = NULL) {
  result <- ensure_curation_state(result)
  if (!length(result$curation$undo_stack)) return(list(result = result, changed = FALSE, label = ""))
  tx <- result$curation$undo_stack[[length(result$curation$undo_stack)]]
  result$curation$undo_stack <- head(result$curation$undo_stack, -1)
  result <- curation_restore_snapshot(result, tx$before, settings)
  result$curation$revision <- as.integer(result$curation$revision) + 1L
  result <- curation_rebuild(result, settings)
  result$curation$redo_stack[[length(result$curation$redo_stack) + 1L]] <- tx
  row <- data.frame(
    Timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S"), Transaction_ID = tx$id,
    Revision = as.integer(result$curation$revision), Action = "UNDO", Position = NA_integer_,
    Before = "", After = "", Method = "Undo", Evidence = "", Details = tx$label,
    stringsAsFactors = FALSE
  )
  result$curation$audit_log <- rbind(result$curation$audit_log, row)
  list(result = result, changed = TRUE, label = tx$label)
}

curation_redo <- function(result, settings = NULL) {
  result <- ensure_curation_state(result)
  if (!length(result$curation$redo_stack)) return(list(result = result, changed = FALSE, label = ""))
  tx <- result$curation$redo_stack[[length(result$curation$redo_stack)]]
  result$curation$redo_stack <- head(result$curation$redo_stack, -1)
  result <- curation_restore_snapshot(result, tx$after, settings)
  result$curation$revision <- as.integer(result$curation$revision) + 1L
  result <- curation_rebuild(result, settings)
  result$curation$undo_stack[[length(result$curation$undo_stack) + 1L]] <- tx
  row <- data.frame(
    Timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S"), Transaction_ID = tx$id,
    Revision = as.integer(result$curation$revision), Action = "REDO", Position = NA_integer_,
    Before = "", After = "", Method = "Redo", Evidence = "", Details = tx$label,
    stringsAsFactors = FALSE
  )
  result$curation$audit_log <- rbind(result$curation$audit_log, row)
  list(result = result, changed = TRUE, label = tx$label)
}

# Full IUPAC DNA ambiguity alphabet for explicit human curation.
# Codes describe an unresolved set of candidate bases, NOT proof of a
# mixed template, heterozygosity or confidently called alleles. Keep N by
# default for an unresolved AB1 call until the operator accepts a new code.
pitax_iupac_call_codes <- function() {
  c("A", "C", "G", "T", "N", "R", "Y", "S", "W", "K", "M", "B", "D", "H", "V")
}

# Shiny selectInput choices must be locale-safe. On Posit Connect servers
# using non-UTF-8 R locales, typographic punctuation in these labels can be
# emitted as literal byte sequences such as <e2><80><94>. Use ASCII-only
# display labels; the stored DNA codes/values remain exactly unchanged.
pitax_iupac_ambiguity_choices <- function() {
  c(
    "R (A/G)" = "R", "Y (C/T)" = "Y", "S (C/G)" = "S",
    "W (A/T)" = "W", "K (G/T)" = "K", "M (A/C)" = "M",
    "B (C/G/T)" = "B", "D (A/G/T)" = "D",
    "H (A/C/T)" = "H", "V (A/C/G)" = "V"
  )
}

pitax_iupac_confirmation_choices <- function() {
  c(
    "A (adenine)" = "A", "C (cytosine)" = "C",
    "G (guanine)" = "G", "T (thymine)" = "T",
    "N (unresolved A/C/G/T)" = "N",
    pitax_iupac_ambiguity_choices()
  )
}

curation_set_base_snapshot <- function(result, position, new_base) {
  result <- ensure_curation_state(result)
  snap <- curation_snapshot(result)
  pos <- as.integer(position)
  new_base <- toupper(as.character(new_base))
  raw_chars <- strsplit(sanitize_dna(result$raw_seq), "")[[1]]
  if (length(new_base) != 1L || is.na(new_base) || nchar(new_base) != 1L ||
      !is.finite(pos) || pos < 1 || pos > length(raw_chars) ||
      !new_base %in% pitax_iupac_call_codes()) return(NULL)
  original <- raw_chars[pos]
  edits <- snap$base_edits
  edits <- edits[edits$Position != pos, , drop = FALSE]
  if (!identical(new_base, original)) {
    edits <- rbind(edits, data.frame(Position = pos, Original = original, Edited = new_base, stringsAsFactors = FALSE))
    edits <- edits[order(edits$Position), , drop = FALSE]
  }
  snap$base_edits <- edits
  snap$reviewed_positions <- sort(unique(c(snap$reviewed_positions, pos)))
  snap
}

curation_trim_snapshot <- function(result, position, side = c("left", "right")) {
  side <- match.arg(side)
  result <- ensure_curation_state(result)
  snap <- curation_snapshot(result)
  pos <- as.integer(position)
  start <- as.integer(snap$trim_start); end <- as.integer(snap$trim_end)
  if (!is.finite(pos) || !is.finite(start) || !is.finite(end) || pos < start || pos > end) return(NULL)
  if (side == "left") snap$trim_start <- pos + 1L else snap$trim_end <- pos - 1L
  if (!is.finite(snap$trim_start) || !is.finite(snap$trim_end) || snap$trim_end < snap$trim_start) return(NULL)
  snap$reviewed_positions <- sort(unique(c(snap$reviewed_positions, pos)))
  snap
}

curation_review_snapshot <- function(result, position) {
  result <- ensure_curation_state(result)
  snap <- curation_snapshot(result)
  snap$reviewed_positions <- sort(unique(c(snap$reviewed_positions, as.integer(position))))
  snap
}

curation_reset_snapshot <- function(result) {
  result <- ensure_curation_state(result)
  auto_edits <- if (is.data.frame(result$curation$auto_base_edits)) {
    result$curation$auto_base_edits
  } else {
    empty_base_edits()
  }
  list(
    trim_start = result$curation$auto_trim_start,
    trim_end = result$curation$auto_trim_end,
    base_edits = auto_edits,
    reviewed_positions = integer()
  )
}

iupac_for_pair <- function(a, b) {
  key <- paste(sort(unique(c(toupper(a), toupper(b)))), collapse = "")
  map <- c(AG="R", CT="Y", CG="S", AT="W", GT="K", AC="M")
  if (key %in% names(map)) unname(map[[key]]) else NA_character_
}

collect_curation_log <- function(results) {
  empty <- data.frame(
    Sample = character(), Timestamp = character(), Transaction_ID = character(), Revision = integer(),
    Action = character(), Position = integer(), Before = character(), After = character(), Method = character(),
    Evidence = character(), Details = character(), stringsAsFactors = FALSE
  )
  if (is.null(results) || !length(results)) return(empty)
  parts <- lapply(names(results), function(nm) {
    r <- ensure_curation_state(results[[nm]])
    lg <- r$curation$audit_log
    if (!is.data.frame(lg) || !nrow(lg)) return(NULL)
    data.frame(Sample = nm, lg, stringsAsFactors = FALSE)
  })
  parts <- Filter(Negate(is.null), parts)
  if (!length(parts)) return(empty)
  out <- do.call(rbind, parts); rownames(out) <- NULL; out
}

# Evidence for unresolved AB1 (N) calls. This is descriptive evidence, not a
# new basecaller: color dominance alone cannot establish base identity or the
# number of repeated bases within a broad peak.
pitax_n_call_evidence <- function(result, position, min_dominance = 1.75,
                                  min_prominence = 0.20) {
  out <- list(
    Top_channel = NA_character_,
    Top_to_second_ratio = NA_real_,
    Basecaller_quality = NA_real_,
    Peak_prominence_percent = NA_real_,
    Peak_separation = "Unavailable",
    Review_hint = "Insufficient peak evidence; keep N"
  )
  i <- suppressWarnings(as.integer(position)[1])
  pos <- suppressWarnings(as.integer(result$peak_pos))
  trace <- result$trace
  cmap <- result$channel_map
  if (!length(i) || !is.finite(i) || i < 1L || i > length(pos) ||
      is.null(trace) || length(dim(trace)) != 2L || nrow(trace) < 3L ||
      is.null(cmap)) return(out)

  # PCON is diagnostic, including when its original basecall is N; do not
  # substitute a numerical dye-ratio score for genuine basecaller quality.
  detail <- if (is.list(result$ab1_evidence)) result$ab1_evidence$detail else NULL
  if (is.data.frame(detail) && "Basecaller_quality" %in% names(detail) &&
      i <= nrow(detail)) {
    q <- suppressWarnings(as.numeric(detail$Basecaller_quality[i]))
    if (length(q) && is.finite(q)) out$Basecaller_quality <- q
  }

  col_idx <- suppressWarnings(as.integer(cmap[c("A", "C", "G", "T")]))
  if (length(col_idx) != 4L || any(!is.finite(col_idx)) ||
      any(col_idx < 1L | col_idx > ncol(trace))) return(out)
  p <- pos[i]
  if (!is.finite(p) || p < 1L || p > nrow(trace)) return(out)
  prev <- if (i > 1L) pos[i - 1L] else NA_integer_
  next_p <- if (i < length(pos)) pos[i + 1L] else NA_integer_
  # Midpoints delimit this basecall's trace interval. A broad plateau crossing
  # several such intervals cannot be counted as multiple resolved peaks.
  left <- if (is.finite(prev) && prev < p) floor((prev + p) / 2) + 1L else p - 5L
  right <- if (is.finite(next_p) && next_p > p) ceiling((next_p + p) / 2) - 1L else p + 5L
  left <- max(1L, as.integer(left))
  right <- min(nrow(trace), as.integer(right))
  if (left >= right) return(out)

  idx <- seq.int(left, right)
  local_max <- vapply(col_idx, function(j) {
    vals <- as.numeric(trace[idx, j])
    if (any(is.finite(vals))) max(vals[is.finite(vals)]) else NA_real_
  }, numeric(1))
  names(local_max) <- c("A", "C", "G", "T")
  if (!any(is.finite(local_max))) return(out)
  best <- which.max(replace(local_max, !is.finite(local_max), -Inf))[1]
  out$Top_channel <- names(local_max)[best]
  if (!is.finite(local_max[best]) || local_max[best] <= 0) {
    out$Peak_separation <- "No usable signal"
    out$Review_hint <- "No usable channel signal; keep N"
    return(out)
  }
  signal <- as.numeric(trace[idx, col_idx[best]])
  signal[!is.finite(signal)] <- -Inf
  at <- which.max(signal)[1]
  peak_at <- idx[at]
  # Compare channels at the same trace sample rather than mixing neighboring
  # peaks belonging to different bases.
  simultaneous <- as.numeric(trace[peak_at, col_idx])
  alternative <- simultaneous[-best]
  best_alt <- if (any(is.finite(alternative))) max(alternative[is.finite(alternative)]) else NA_real_
  if (is.finite(best_alt)) {
    out$Top_to_second_ratio <- if (best_alt > 0) local_max[best] / best_alt else Inf
  }

  # A resolved peak needs a local summit and valleys on BOTH sides. This
  # deliberately rejects flat/broad peaks and an apparent peak at a window
  # boundary. Prominence is a heuristic, not a validated basecaller score.
  if (length(idx) >= 5L && at > 1L && at < length(idx)) {
    left_valley <- suppressWarnings(min(signal[seq_len(at)], na.rm = TRUE))
    right_valley <- suppressWarnings(min(signal[seq.int(at, length(idx))], na.rm = TRUE))
    prominence <- (local_max[best] - max(left_valley, right_valley)) / local_max[best]
    if (is.finite(prominence)) {
      out$Peak_prominence_percent <- round(100 * max(0, prominence), 1)
    }
  }
  distinct <- is.finite(out$Peak_prominence_percent) &&
    out$Peak_prominence_percent >= 100 * min_prominence
  out$Peak_separation <- if (distinct) "Distinct local summit" else "Broad/overlapping or unseparated"

  dominant <- is.finite(out$Top_to_second_ratio) &&
    out$Top_to_second_ratio >= min_dominance
  if (distinct && dominant) {
    out$Review_hint <- paste0("Inspect ", out$Top_channel,
                              ": separated dominant signal; keep N until manually confirmed")
  } else if (!distinct) {
    out$Review_hint <- paste0("Signal suggests ", out$Top_channel,
                              ", but peak separation/base count is unresolved")
  } else {
    out$Review_hint <- "Multiple dye channels compete; keep N pending review"
  }
  if (is.finite(out$Basecaller_quality) && out$Basecaller_quality < 20) {
    out$Review_hint <- paste0(out$Review_hint, " (low basecaller Q)")
  }
  out
}

# Local trace window and spacing around one called base.
# mode = "competition": narrow window matching ambiguous_peak_flags (~gap/3).
# mode = "diagnostics": wider half-spacing window so Guided Review can measure
# Peak Position Offset for peaks that are shifted but still local to the base.
pitax_local_peak_window <- function(result, position, max_trace_radius = 8L,
                                    mode = c("competition", "diagnostics")) {
  mode <- match.arg(mode)
  empty <- list(
    ok = FALSE, base_index = NA_integer_, called_trace = NA_integer_,
    idx = integer(), spacing = NA_real_, radius = NA_integer_
  )
  i <- suppressWarnings(as.integer(position)[1])
  peak_pos <- suppressWarnings(as.integer(result$peak_pos))
  trace <- result$trace
  if (!length(i) || !is.finite(i) || i < 1L || i > length(peak_pos) ||
      is.null(trace) || length(dim(trace)) != 2L || nrow(trace) < 3L) {
    return(empty)
  }
  pos <- peak_pos[i]
  if (!is.finite(pos) || pos < 1L || pos > nrow(trace)) return(empty)
  n <- length(peak_pos)
  gaps <- numeric()
  if (i > 1L && is.finite(peak_pos[i - 1L]) && peak_pos[i] > peak_pos[i - 1L]) {
    gaps <- c(gaps, peak_pos[i] - peak_pos[i - 1L])
  }
  if (i < n && is.finite(peak_pos[i + 1L]) && peak_pos[i + 1L] > peak_pos[i]) {
    gaps <- c(gaps, peak_pos[i + 1L] - peak_pos[i])
  }
  spacing <- if (length(gaps)) as.numeric(stats::median(gaps)) else NA_real_
  denom <- if (identical(mode, "diagnostics")) 2 else 3
  radius <- if (length(gaps)) max(1L, floor(min(gaps) / denom)) else if (identical(mode, "diagnostics")) 4L else 2L
  # Diagnostics may look a bit farther for offset measurement; competition stays tight.
  max_r <- as.integer(max_trace_radius)[1]
  if (identical(mode, "diagnostics") && (!is.finite(max_r) || max_r < 12L)) max_r <- 12L
  radius <- min(max_r, radius)
  if (!is.finite(radius) || radius < 1L) radius <- 2L
  idx <- seq.int(max(1L, pos - radius), min(nrow(trace), pos + radius))
  list(
    ok = TRUE, base_index = i, called_trace = as.integer(pos),
    idx = idx, spacing = spacing, radius = as.integer(radius)
  )
}

# Per-channel Peak Position Offset, signal strength and morphology for one
# called base. Supporting evidence for Guided Review only - never an automatic
# base correction and never a rewrite of AB1 calls / quality scores.
pitax_channel_peak_diagnostics <- function(result, position, max_trace_radius = 12L) {
  empty <- data.frame(
    Channel = character(), Signal = numeric(), Peak_trace_index = integer(),
    Offset_trace = numeric(), Offset_bases = numeric(), Width_trace = numeric(),
    Morphology = character(), Position_class = character(),
    Signal_class = character(), Summary = character(),
    stringsAsFactors = FALSE
  )
  win <- pitax_local_peak_window(
    result, position, max_trace_radius = max_trace_radius, mode = "diagnostics"
  )
  cmap <- result$channel_map
  trace <- result$trace
  if (!isTRUE(win$ok) || is.null(cmap) || is.null(trace)) return(empty)

  channel_names <- c("A", "C", "G", "T")
  channel_cols <- suppressWarnings(as.integer(unname(cmap[channel_names])))
  if (length(channel_cols) != 4L || any(!is.finite(channel_cols)) ||
      any(channel_cols < 1L | channel_cols > ncol(trace))) {
    return(empty)
  }

  spacing <- win$spacing
  if (!is.finite(spacing) || spacing <= 0) spacing <- max(2 * win$radius, 1)
  called <- win$called_trace
  idx <- win$idx

  rows <- lapply(seq_along(channel_names), function(j) {
    ch <- channel_names[j]
    vals <- as.numeric(trace[idx, channel_cols[j]])
    finite <- is.finite(vals)
    if (!any(finite) || max(vals[finite], na.rm = TRUE) <= 0) {
      return(data.frame(
        Channel = ch, Signal = 0, Peak_trace_index = NA_integer_,
        Offset_trace = NA_real_, Offset_bases = NA_real_, Width_trace = NA_real_,
        Morphology = "absent", Position_class = "unavailable",
        Signal_class = "Absent", Summary = paste0(ch, ": No usable signal"),
        stringsAsFactors = FALSE
      ))
    }
    work <- vals
    work[!finite] <- -Inf
    k <- which.max(work)[1]
    peak_trace <- idx[k]
    signal <- vals[k]
    offset_trace <- as.numeric(peak_trace - called)
    offset_bases <- offset_trace / spacing

    # Half-max width (trace samples) when a local summit exists inside the window.
    half <- signal / 2
    above <- which(finite & vals >= half)
    width <- if (length(above)) as.numeric(diff(range(idx[above])) + 1) else NA_real_

    # Morphology: sharp vs broad relative to local base spacing; plateau when the
    # maximum is not a clear interior summit.
    morphology <- "broad"
    if (is.finite(width) && width <= max(2, 0.35 * spacing)) {
      morphology <- "sharp"
    } else if (is.finite(width) && width >= 0.85 * spacing) {
      morphology <- "broad"
    }
    if (k <= 1L || k >= length(idx)) {
      morphology <- "edge"
    } else {
      left_min <- suppressWarnings(min(vals[seq_len(k)][finite[seq_len(k)]], na.rm = TRUE))
      right_min <- suppressWarnings(min(vals[seq.int(k, length(idx))][finite[seq.int(k, length(idx))]], na.rm = TRUE))
      prom <- if (is.finite(left_min) && is.finite(right_min) && signal > 0) {
        (signal - max(left_min, right_min)) / signal
      } else NA_real_
      if (is.finite(prom) && prom < 0.08) morphology <- "plateau"
    }

    abs_off <- abs(offset_bases)
    position_class <- if (!is.finite(abs_off)) {
      "unavailable"
    } else if (abs_off <= 0.15) {
      "centered"
    } else if (abs_off <= 0.35) {
      "mild_shift"
    } else if (abs_off <= 0.75) {
      "shifted"
    } else {
      "far"
    }

    data.frame(
      Channel = ch, Signal = round(signal, 1), Peak_trace_index = as.integer(peak_trace),
      Offset_trace = round(offset_trace, 1), Offset_bases = round(offset_bases, 3),
      Width_trace = if (is.finite(width)) round(width, 1) else NA_real_,
      Morphology = morphology, Position_class = position_class,
      Signal_class = NA_character_, Summary = NA_character_,
      stringsAsFactors = FALSE
    )
  })

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  max_sig <- suppressWarnings(max(out$Signal, na.rm = TRUE))
  if (!is.finite(max_sig) || max_sig <= 0) max_sig <- 1
  out$Signal_class <- vapply(out$Signal, function(s) {
    if (!is.finite(s) || s <= 0) return("Absent")
    frac <- s / max_sig
    if (frac >= 0.70) "Strong" else if (frac >= 0.40) "Moderate" else "Weak"
  }, character(1))

  pos_label <- c(
    centered = "centered peak", mild_shift = "mildly shifted peak",
    shifted = "shifted peak", far = "far-shifted peak",
    unavailable = "position unavailable", absent = "no peak"
  )
  morph_label <- c(
    sharp = "narrow", broad = "broad", plateau = "plateau/overlapping",
    edge = "edge-of-window", absent = "absent"
  )
  out$Summary <- vapply(seq_len(nrow(out)), function(i) {
    ch <- out$Channel[i]
    if (identical(out$Signal_class[i], "Absent")) return(paste0(ch, ": No usable signal"))
    paste0(
      ch, ": ", out$Signal_class[i], " signal, ",
      unname(pos_label[[out$Position_class[i]]]),
      if (!is.na(out$Morphology[i]) && out$Morphology[i] %in% names(morph_label) &&
          !out$Morphology[i] %in% c("sharp", "absent")) {
        paste0(" (", morph_label[[out$Morphology[i]]], ")")
      } else {
        ""
      }
    )
  }, character(1))
  out
}

# Scientific interpretation for Guided Review. Combines signal strength, peak
# position and morphology WITHOUT preferring the strongest dye automatically
# and WITHOUT proposing an automatic base correction.
pitax_peak_scientific_interpretation <- function(diagnostics, called_base = NA_character_) {
  empty <- list(
    channel_summaries = character(),
    interpretation = "Insufficient peak evidence; keep current call or N",
    preferred_positional = NA_character_,
    strongest_channel = NA_character_,
    evidence_note = "Supporting evidence only; no automatic base correction."
  )
  if (!is.data.frame(diagnostics) || !nrow(diagnostics)) return(empty)

  usable <- diagnostics[diagnostics$Signal_class != "Absent" &
                          is.finite(diagnostics$Signal) & diagnostics$Signal > 0, , drop = FALSE]
  summaries <- as.character(diagnostics$Summary)
  if (!nrow(usable)) {
    empty$channel_summaries <- summaries
    return(empty)
  }

  strongest <- usable$Channel[which.max(usable$Signal)][1]
  # Positional support: reward centered / mild shifts and penalize far shifts;
  # signal still matters but cannot dominate a poorly placed peak.
  pos_score <- c(centered = 1.00, mild_shift = 0.70, shifted = 0.25, far = 0.05, unavailable = 0)
  morph_score <- c(sharp = 1.00, broad = 0.70, plateau = 0.40, edge = 0.35, absent = 0)
  max_sig <- max(usable$Signal)
  usable$combined <- vapply(seq_len(nrow(usable)), function(i) {
    s_frac <- usable$Signal[i] / max_sig
    p <- unname(pos_score[[usable$Position_class[i]]])
    if (!length(p) || !is.finite(p)) p <- 0
    m <- unname(morph_score[[usable$Morphology[i]]])
    if (!length(m) || !is.finite(m)) m <- 0.5
    # Position is weighted at least as strongly as height so a tall shifted peak
    # does not automatically outrank a centered moderate peak.
    0.35 * s_frac + 0.55 * p + 0.10 * m
  }, numeric(1))
  best_i <- which.max(usable$combined)[1]
  preferred <- usable$Channel[best_i]
  best_pos <- usable$Position_class[best_i]
  strong_row <- usable[usable$Channel == strongest, , drop = FALSE]
  strong_shifted <- nrow(strong_row) && strong_row$Position_class[1] %in% c("shifted", "far", "mild_shift")
  preferred_centered <- best_pos %in% c("centered", "mild_shift")

  interpretation <- if (!identical(strongest, preferred) && strong_shifted && preferred_centered) {
    paste0(
      "Unresolved; ", preferred,
      " positionally better supported than stronger ", strongest
    )
  } else if (identical(strongest, preferred) && preferred_centered) {
    paste0("Evidence favors ", preferred, " on both strength and position; confirm manually")
  } else if (sum(usable$combined >= 0.85 * max(usable$combined)) >= 2L) {
    tops <- paste(usable$Channel[order(usable$combined, decreasing = TRUE)][1:2], collapse = "/")
    paste0("Unresolved competition (", tops, "); keep N or choose an IUPAC code")
  } else if (strong_shifted) {
    paste0(
      "Strongest channel ", strongest,
      " is shifted; do not prefer signal strength alone"
    )
  } else {
    paste0("Mixed evidence; inspect traces before changing ",
           if (nzchar(as.character(called_base)[1])) as.character(called_base)[1] else "the call")
  }

  list(
    channel_summaries = summaries,
    interpretation = interpretation,
    preferred_positional = preferred,
    strongest_channel = strongest,
    evidence_note = "Supporting evidence only; no automatic base correction."
  )
}

# Session cache for per-position Guided Review diagnostics. Keyed by the same
# evidence fingerprint used for peak flags so Continue / mark-reviewed stays fast.
pitax_cached_channel_peak_diagnostics <- function(cache, sample_id, result, position,
                                                  max_trace_radius = 12L) {
  if (!is.environment(cache)) stop("Peak diagnostic cache must be a session-local environment.")
  result <- ensure_curation_state(result)
  pos <- suppressWarnings(as.integer(position)[1])
  state <- list(
    sample_id = as.character(sample_id)[1],
    position = pos,
    max_trace_radius = as.integer(max_trace_radius)[1],
    raw_seq = result$raw_seq,
    peak_pos = result$peak_pos,
    trace = result$trace,
    channel_map = result$channel_map,
    base_edits = result$curation$base_edits,
    trim_start = result$summary$trim_start,
    trim_end = result$summary$trim_end
  )
  hit <- is.list(cache$diag_state) && identical(cache$diag_state, state) &&
    is.data.frame(cache$diag_table)
  if (!hit) {
    cache$diag_table <- pitax_channel_peak_diagnostics(
      result, pos, max_trace_radius = max_trace_radius
    )
    cache$diag_state <- state
    cache$diag_compute_count <- if (is.null(cache$diag_compute_count)) 1L else
      cache$diag_compute_count + 1L
  }
  cache$diag_table
}

# Detect individual base positions where another dye channel competes strongly
# with the current curated base call. This is a REVIEW aid, not a biological
# diagnosis. Low-signal noise is suppressed using the retained-region median.
ambiguous_peak_flags <- function(result, scope = c("trimmed", "raw"), params = ambiguous_peak_defaults()) {
  scope <- match.arg(scope)
  result <- ensure_curation_state(result)

  trace <- result$trace
  peak_pos <- as.integer(result$peak_pos)
  cmap <- result$channel_map
  bases <- curated_raw_calls(result)
  n <- min(length(bases), length(peak_pos))

  empty <- data.frame(
    Position = integer(), Call = character(), Competing_channel = character(),
    Called_signal = numeric(), Competitor_signal = numeric(), Peak_ratio = numeric(),
    Competitor_percent = numeric(), Competitor_peak_offset = numeric(),
    Alternative_to_called_ratio = numeric(), Alternative_to_third_ratio = numeric(),
    Severity = character(), Flag = character(), Auto_correct_candidate = logical(),
    Top_channel = character(), Top_to_second_ratio = numeric(), Basecaller_quality = numeric(),
    Peak_prominence_percent = numeric(), Peak_separation = character(), Review_hint = character(),
    stringsAsFactors = FALSE
  )

  if (is.null(trace) || !nrow(trace) || n < 1 || is.null(cmap)) return(empty)

  sm <- result$summary
  trim_start <- suppressWarnings(as.integer(if (!is.null(sm$trim_start)) sm$trim_start[1] else NA_integer_))
  trim_end <- suppressWarnings(as.integer(if (!is.null(sm$trim_end)) sm$trim_end[1] else NA_integer_))

  if (scope == "trimmed" && is.finite(trim_start) && is.finite(trim_end) && trim_end >= trim_start) {
    positions <- seq.int(max(1L, trim_start), min(n, trim_end))
  } else {
    positions <- seq_len(n)
  }

  baseline_idx <- if (is.finite(trim_start) && is.finite(trim_end) && trim_end >= trim_start) {
    seq.int(max(1L, trim_start), min(n, trim_end))
  } else seq_len(n)
  metric_signal <- if (!is.null(result$metrics) && !is.null(result$metrics$called_signal)) result$metrics$called_signal else rep(NA_real_, n)
  baseline <- suppressWarnings(stats::median(metric_signal[baseline_idx], na.rm = TRUE))
  if (!is.finite(baseline) || baseline <= 0) baseline <- suppressWarnings(stats::median(metric_signal, na.rm = TRUE))
  if (!is.finite(baseline) || baseline <= 0) baseline <- 1
  min_signal <- baseline * as.numeric(params$min_relative_signal)
  auto_min_signal <- baseline * as.numeric(params$auto_min_relative_signal)

  channel_names <- c("A", "C", "G", "T")
  channel_cols <- unname(cmap[channel_names])
  valid_map <- is.finite(channel_cols) & channel_cols >= 1 & channel_cols <= ncol(trace)
  if (!all(valid_map)) return(empty)

  rows <- list()
  for (i in positions) {
    pos <- peak_pos[i]
    if (!is.finite(pos) || pos < 1 || pos > nrow(trace)) next
    gaps <- numeric()
    if (i > 1 && is.finite(peak_pos[i-1]) && peak_pos[i] > peak_pos[i-1]) gaps <- c(gaps, peak_pos[i] - peak_pos[i-1])
    if (i < n && is.finite(peak_pos[i+1]) && peak_pos[i+1] > peak_pos[i]) gaps <- c(gaps, peak_pos[i+1] - peak_pos[i])
    radius <- if (length(gaps)) max(1L, floor(min(gaps) / 3)) else 2L
    radius <- min(as.integer(params$max_trace_radius), radius)
    idx <- seq.int(max(1L, pos - radius), min(nrow(trace), pos + radius))

    local <- numeric(length(channel_names)); local_idx <- integer(length(channel_names))
    names(local) <- names(local_idx) <- channel_names
    for (j in seq_along(channel_names)) {
      v <- trace[idx, channel_cols[j]]
      if (!any(is.finite(v))) { local[j] <- NA_real_; local_idx[j] <- NA_integer_; next }
      k <- which.max(replace(v, !is.finite(v), -Inf))[1]
      local[j] <- v[k]
      local_idx[j] <- idx[k]
    }
    if (!any(is.finite(local))) next

    call <- bases[i]
    strongest_channel <- names(which.max(replace(local, !is.finite(local), -Inf)))[1]
    strongest_signal <- local[[strongest_channel]]
    is_n <- identical(call, "N")
    if (!is_n && (!is.finite(strongest_signal) || strongest_signal < min_signal)) next

    competitor_peak_offset <- NA_real_
    alt_to_called <- NA_real_
    alt_to_third <- NA_real_
    auto_candidate <- FALSE

    if (call %in% channel_names) {
      called_signal <- local[[call]]
      competitors <- local[setdiff(channel_names, call)]
      competitor_channel <- names(which.max(replace(competitors, !is.finite(competitors), -Inf)))[1]
      competitor_signal <- competitors[[competitor_channel]]
      if (!is.finite(called_signal)) called_signal <- 0
      if (!is.finite(competitor_signal)) competitor_signal <- 0
      ratio <- if (competitor_signal > 0) called_signal / competitor_signal else Inf
      competitor_pct <- if (called_signal > 0) 100 * competitor_signal / called_signal else Inf
      competitor_peak_offset <- if (is.finite(local_idx[[competitor_channel]])) local_idx[[competitor_channel]] - pos else NA_real_
      alt_to_called <- if (called_signal > 0) competitor_signal / called_signal else Inf
      third_channels <- setdiff(channel_names, c(call, competitor_channel))
      third_signal <- suppressWarnings(max(local[third_channels], na.rm = TRUE))
      if (!is.finite(third_signal)) third_signal <- 0
      alt_to_third <- if (third_signal > 0) competitor_signal / third_signal else Inf

      if (!identical(strongest_channel, call)) {
        severity <- "Strong"; flag <- "Called base not dominant"
      } else if (is.finite(ratio) && ratio <= as.numeric(params$strong_ratio)) {
        severity <- "Strong"; flag <- "Strong channel competition"
      } else if (is.finite(ratio) && ratio <= as.numeric(params$moderate_ratio)) {
        severity <- "Moderate"; flag <- "Moderate channel competition"
      } else next

      auto_candidate <- identical(flag, "Called base not dominant") &&
        identical(competitor_channel, strongest_channel) &&
        is.finite(alt_to_called) && alt_to_called >= as.numeric(params$auto_min_alt_to_called) &&
        is.finite(alt_to_third) && alt_to_third >= as.numeric(params$auto_min_alt_to_third) &&
        is.finite(competitor_peak_offset) && abs(competitor_peak_offset) <= as.integer(params$auto_max_peak_offset) &&
        is.finite(competitor_signal) && competitor_signal >= auto_min_signal
    } else {
      ord <- order(local, decreasing = TRUE, na.last = NA)
      if (!length(ord)) next
      first <- ord[1]; second <- if (length(ord) >= 2) ord[2] else ord[1]
      called_signal <- local[first]; competitor_signal <- local[second]
      competitor_channel <- paste0(names(local)[first], "/", names(local)[second])
      ratio <- if (is.finite(competitor_signal) && competitor_signal > 0) called_signal / competitor_signal else Inf
      competitor_pct <- if (is.finite(called_signal) && called_signal > 0) 100 * competitor_signal / called_signal else NA_real_
      severity <- if (is.finite(strongest_signal) && strongest_signal >= min_signal) "Strong" else "Review"
      flag <- if (identical(call, "N")) "Ambiguous N base call" else "IUPAC ambiguity call"
    }

    n_info <- if (is_n) pitax_n_call_evidence(result, i) else NULL

    rows[[length(rows) + 1L]] <- data.frame(
      Position = i, Call = call, Competing_channel = competitor_channel,
      Called_signal = round(called_signal, 1), Competitor_signal = round(competitor_signal, 1),
      Peak_ratio = if (is.finite(ratio)) round(ratio, 2) else Inf,
      Competitor_percent = if (is.finite(competitor_pct)) round(competitor_pct, 1) else NA_real_,
      Competitor_peak_offset = if (is.finite(competitor_peak_offset)) round(competitor_peak_offset, 1) else NA_real_,
      Alternative_to_called_ratio = if (is.finite(alt_to_called)) round(alt_to_called, 2) else alt_to_called,
      Alternative_to_third_ratio = if (is.finite(alt_to_third)) round(alt_to_third, 2) else alt_to_third,
      Severity = severity, Flag = flag, Auto_correct_candidate = isTRUE(auto_candidate),
      Top_channel = if (is_n) n_info$Top_channel else NA_character_,
      Top_to_second_ratio = if (is_n) n_info$Top_to_second_ratio else NA_real_,
      Basecaller_quality = if (is_n) n_info$Basecaller_quality else NA_real_,
      Peak_prominence_percent = if (is_n) n_info$Peak_prominence_percent else NA_real_,
      Peak_separation = if (is_n) n_info$Peak_separation else "",
      Review_hint = if (is_n) n_info$Review_hint else "",
      stringsAsFactors = FALSE
    )
  }
  if (!length(rows)) return(empty)
  out <- do.call(rbind, rows); rownames(out) <- NULL
  out[order(out$Position), , drop = FALSE]
}

# Cached peak evidence for the active read in guided QC. Mark-reviewed and
# "keep call" transactions change only reviewed_positions/revision/audit; the
# underlying trace, edited calls and trim window are unchanged. Recomputing
# every peak (including N peak-shape diagnostics) after each such click is
# unnecessary. Retain just ONE read per session to bound memory usage.
pitax_cached_peak_flags <- function(cache, sample_id, result, scope = "trimmed",
                                    params = ambiguous_peak_defaults()) {
  if (!is.environment(cache)) stop("Peak flag cache must be a session-local environment.")
  result <- ensure_curation_state(result)
  state <- list(
    sample_id = as.character(sample_id)[1],
    scope = as.character(scope)[1],
    params = params,
    raw_seq = result$raw_seq,
    peak_pos = result$peak_pos,
    trace = result$trace,
    channel_map = result$channel_map,
    metrics = result$metrics,
    ab1_evidence = result$ab1_evidence,
    trim_start = result$summary$trim_start,
    trim_end = result$summary$trim_end,
    base_edits = result$curation$base_edits
  )
  if (!identical(cache$evidence_state, state) || !is.data.frame(cache$flags)) {
    cache$flags <- ambiguous_peak_flags(result, scope = scope, params = params)
    cache$evidence_state <- state
    # Visible in unit tests / troubleshooting, not exported or persisted.
    cache$compute_count <- if (is.null(cache$compute_count)) 1L else cache$compute_count + 1L
  }
  flags <- cache$flags
  if (nrow(flags)) {
    reviewed <- as.integer(result$curation$reviewed_positions)
    flags$Review_status <- ifelse(flags$Position %in% reviewed, "Reviewed", "Active")
  } else {
    flags$Review_status <- character()
  }
  flags
}

high_confidence_autocorrections <- function(result, settings = NULL) {
  flags <- ambiguous_peak_flags(result, scope = "trimmed", params = ambiguous_peak_params_from_settings(settings))
  if (!nrow(flags)) return(flags[0, , drop = FALSE])
  flags[which(flags$Auto_correct_candidate %in% TRUE), , drop = FALSE]
}

collect_ambiguous_peak_flags <- function(results, scope = "trimmed", settings = NULL) {
  if (is.null(results) || !length(results)) return(data.frame())
  parts <- lapply(names(results), function(sample_name) {
    result <- results[[sample_name]]
    if (is.null(result)) return(NULL)
    result <- ensure_curation_state(result)
    df <- ambiguous_peak_flags(result, scope = scope, params = ambiguous_peak_params_from_settings(settings))
    if (!nrow(df)) return(NULL)
    df$Review_status <- ifelse(df$Position %in% as.integer(result$curation$reviewed_positions), "Reviewed", "Active")
    data.frame(Sample = sample_name, df, stringsAsFactors = FALSE)
  })
  parts <- Filter(Negate(is.null), parts)
  if (!length(parts)) {
    return(data.frame(
      Sample=character(), Position=integer(), Call=character(), Competing_channel=character(),
      Called_signal=numeric(), Competitor_signal=numeric(), Peak_ratio=numeric(),
      Competitor_percent=numeric(), Competitor_peak_offset=numeric(),
      Alternative_to_called_ratio=numeric(), Alternative_to_third_ratio=numeric(),
      Severity=character(), Flag=character(), Auto_correct_candidate=logical(), Review_status=character(),
      stringsAsFactors=FALSE
    ))
  }
  out <- do.call(rbind, parts); rownames(out) <- NULL; out
}


# ============================================================
# Interactive chromatogram (client-side Plotly)
# ============================================================

# Explicit empty placeholder: bare plot_ly() triggers "No trace type/mode" warnings.
pitax_empty_plotly <- function(title = "") {
  plotly::plot_ly(
    x = numeric(0),
    y = numeric(0),
    type = "scatter",
    mode = "markers",
    showlegend = FALSE,
    hoverinfo = "skip"
  ) |>
    plotly::layout(
      title = if (is.list(title)) title else list(text = as.character(title)[1], x = 0),
      xaxis = list(visible = FALSE),
      yaxis = list(visible = FALSE)
    )
}

# Build the complete chromatogram once and let Plotly perform zoom/pan/range-slider
# interactions in the browser. This avoids a Shiny server round-trip for every
# horizontal movement and keeps the X axis in called-base coordinates.
make_chromatogram_plotly <- function(result, settings, flags = NULL, show_flags = TRUE, plotly_source = NULL) {
  trace <- result$trace
  peak_pos <- as.integer(result$peak_pos)
  cmap <- result$channel_map
  n <- length(peak_pos)

  if (is.null(trace) || !nrow(trace) || n < 2) {
    return(pitax_empty_plotly("No chromatogram data available"))
  }

  valid_peaks <- which(is.finite(peak_pos) & peak_pos >= 1 & peak_pos <= nrow(trace))
  if (length(valid_peaks) < 2) {
    return(pitax_empty_plotly("Insufficient peak-position data"))
  }

  trace_idx <- seq.int(min(peak_pos[valid_peaks]), max(peak_pos[valid_peaks]))
  x_base <- trace_to_base_x(peak_pos, trace_idx)

  channel_values <- lapply(c("A", "C", "G", "T"), function(base) {
    col <- cmap[[base]]
    if (is.null(col) || is.na(col)) rep(NA_real_, length(trace_idx)) else trace[trace_idx, col]
  })
  names(channel_values) <- c("A", "C", "G", "T")

  all_vals <- unlist(channel_values, use.names = FALSE)
  all_vals <- all_vals[is.finite(all_vals)]
  ymax <- if (length(all_vals)) as.numeric(stats::quantile(all_vals, 0.995, na.rm = TRUE)) else 1
  if (!is.finite(ymax) || ymax <= 0) ymax <- max(all_vals, na.rm = TRUE)
  if (!is.finite(ymax) || ymax <= 0) ymax <- 1

  # Use conventional chromatogram colors. The lines are WebGL traces, so zooming
  # and panning occur in the browser without repeatedly rendering PNG images.
  p <- if (!is.null(plotly_source) && nzchar(as.character(plotly_source)[1])) {
    plotly::plot_ly(source = as.character(plotly_source)[1])
  } else {
    plotly::plot_ly()
  }
  colors <- c(A = "#2ca02c", C = "#1f77b4", G = "#111111", T = "#d62728")
  for (base in c("A", "C", "G", "T")) {
    p <- plotly::add_trace(
      p,
      x = x_base,
      y = channel_values[[base]],
      type = "scattergl",
      mode = "lines",
      name = base,
      line = list(color = colors[[base]], width = 1.2),
      hovertemplate = paste0(base, "<br>Base position: %{x:.2f}<br>Signal: %{y:.0f}<extra></extra>")
    )
  }

  # Base calls are separate text labels anchored to integer base positions. They
  # automatically move with the Plotly viewport and become readable as the user
  # zooms in. At a wide overview they may overlap by design; the range slider is
  # intended for navigation rather than detailed base reading.
  bases <- curated_raw_calls(result)
  # Reserve separate vertical bands for called bases and QC markers so they do
  # not collide with each other or with the legend.
  label_y <- rep(ymax * 1.055, n)
  p <- plotly::add_trace(
    p,
    x = seq_len(n),
    y = label_y,
    type = "scatter",
    mode = "text",
    text = bases,
    textfont = list(size = 10, color = "#374151"),
    hoverinfo = "skip",
    showlegend = FALSE,
    cliponaxis = FALSE
  )

  shapes <- list()
  annotations <- list()
  sm <- result$summary
  if (!is.na(sm$trim_start)) {
    shapes[[length(shapes) + 1L]] <- list(
      type = "line", x0 = sm$trim_start, x1 = sm$trim_start,
      y0 = 0, y1 = 1, yref = "paper",
      line = list(color = "#6b7280", dash = "dash", width = 1.5)
    )
  }
  if (!is.na(sm$trim_end)) {
    shapes[[length(shapes) + 1L]] <- list(
      type = "line", x0 = sm$trim_end, x1 = sm$trim_end,
      y0 = 0, y1 = 1, yref = "paper",
      line = list(color = "#6b7280", dash = "dash", width = 1.5)
    )
  }

  if (isTRUE(settings$enable_primer_mapping)) {
    pm <- primer_match_table(result, settings)
    if (nrow(pm)) {
      for (i in seq_len(nrow(pm))) {
        if (is.na(pm$Start[i]) || is.na(pm$End[i])) next
        col <- if (pm$Primer[i] == "Forward") "#d97706" else "#7e22ce"
        shapes[[length(shapes) + 1L]] <- list(
          type = "rect", x0 = pm$Start[i], x1 = pm$End[i],
          y0 = 1.045, y1 = 1.09, yref = "paper",
          fillcolor = col, opacity = 0.22,
          line = list(color = col, width = 1)
        )
        annotations[[length(annotations) + 1L]] <- list(
          x = mean(c(pm$Start[i], pm$End[i])), y = 1.095, yref = "paper",
          text = paste0(pm$Primer[i], " primer"), showarrow = FALSE,
          font = list(size = 10, color = col)
        )
      }
    }
  }

  # Ambiguous-peak flags are review markers only. The table below the plot is
  # the main inspection surface; these markers simply make suspicious positions
  # visible while navigating the chromatogram.
  if (isTRUE(show_flags) && !is.null(flags) && is.data.frame(flags) && nrow(flags)) {
    flag_colors <- ifelse(flags$Severity == "Strong", "#dc2626",
                          ifelse(flags$Severity == "Moderate", "#d97706", "#7c3aed"))
    hover <- paste0(
      "Base ", flags$Position,
      "<br>Call: ", flags$Call,
      "<br>Competitor: ", flags$Competing_channel,
      "<br>Peak ratio: ", flags$Peak_ratio,
      "<br>Competitor / called: ", flags$Competitor_percent, "%",
      "<br>", flags$Flag,
      ifelse(!is.null(flags$Review_hint) & nzchar(flags$Review_hint),
             paste0("<br>", flags$Review_hint), ""),
      ifelse(!is.null(flags$Auto_correct_candidate) & flags$Auto_correct_candidate, "<br>High-confidence auto-correction candidate", "")
    )
    p <- plotly::add_trace(
      p,
      x = flags$Position,
      y = rep(ymax * 1.155, nrow(flags)),
      type = "scatter",
      mode = "markers",
      name = "QC flags",
      marker = list(symbol = "triangle-down", size = 10, color = flag_colors,
                    line = list(color = "#ffffff", width = 0.5)),
      text = hover,
      hovertemplate = "%{text}<extra></extra>",
      showlegend = TRUE,
      cliponaxis = FALSE
    )
  }

  # Start at a useful detail range, but keep the complete read available in the
  # native Plotly range slider directly beneath the graph.
  initial_start <- if (!is.na(sm$trim_start)) max(1, sm$trim_start - 10) else 1
  initial_end <- min(n, initial_start + 79)

  p <- plotly::layout(
    p,
    # Keep the internal title to the sample ID only. The previous em dash was
    # rendered as byte markers on some Windows/R locale combinations.
    title = list(
      text = if (!is.null(result$display_name) && nzchar(as.character(result$display_name)[1])) as.character(result$display_name)[1] else as.character(result$sample_id)[1],
      x = 0
    ),
    dragmode = "pan",
    hovermode = "x unified",
    margin = list(l = 65, r = 125, t = 75, b = 55),
    legend = list(
      orientation = "v", x = 1.02, xanchor = "left",
      y = 1, yanchor = "top",
      bgcolor = "rgba(255,255,255,0.92)",
      bordercolor = "#e5e7eb", borderwidth = 1
    ),
    xaxis = list(
      title = "Base position",
      range = c(initial_start, initial_end),
      rangeslider = list(
        visible = TRUE,
        thickness = 0.055,
        bgcolor = "#f8fafc",
        bordercolor = "#cbd5e1",
        borderwidth = 1,
        # Clip base letters and QC markers from the navigator. Only the signal
        # overview remains, avoiding the dense black annotation band.
        yaxis = list(rangemode = "fixed", range = c(0, ymax))
      )
    ),
    yaxis = list(title = "Signal", range = c(0, ymax * 1.22), fixedrange = FALSE),
    shapes = shapes,
    annotations = annotations
  )

  plotly::config(
    p,
    scrollZoom = TRUE,
    displaylogo = FALSE,
    modeBarButtonsToRemove = c("select2d", "lasso2d")
  )
}

# Fast, non-interactive local preview for the guided manual review modal.
# The full QC chromatogram below remains the interactive Plotly plot. Building
# and mounting a second Plotly widget for each reviewed base was costly, even
# when only nine bases were visible; draw the same raw A/C/G/T signal with R's
# lightweight graphics device instead. This function never alters base calls.
# Display-only Y limits for the guided local chromatogram.
# Never mutates trace values. Focus ceilings on the lower peak cluster so a
# wide outlier spike cannot pull percentile-based limits up to the absolute max.
pitax_chromatogram_focus_yscale <- function(values, mode = c("focus", "full")) {
  mode <- match.arg(mode)
  if (is.null(values) || !length(dim(values)) || !nrow(values) || !ncol(values)) {
    return(list(
      mode = mode, full_max = 1, display_max = 1, focus_max = 1,
      clipped = FALSE, clip_rows = integer()
    ))
  }
  envelope <- suppressWarnings(apply(values, 1L, function(row) {
    row <- as.numeric(row)
    row <- row[is.finite(row)]
    if (!length(row)) return(NA_real_)
    max(row)
  }))
  finite <- envelope[is.finite(envelope) & envelope > 0]
  if (!length(finite)) {
    return(list(
      mode = mode, full_max = 1, display_max = 1, focus_max = 1,
      clipped = FALSE, clip_rows = integer()
    ))
  }
  full_max <- max(finite)
  # Typical competing peaks sit well below a lone spike. Ceiling on that
  # lower cluster (+ headroom). Plain high percentiles fail on wide spikes.
  lower <- finite[finite <= full_max * 0.55]
  if (length(lower) >= 2L) {
    focus_max <- max(lower) * 1.18
  } else {
    soft <- as.numeric(stats::quantile(finite, probs = 0.75, names = FALSE, type = 7))
    if (!is.finite(soft) || soft <= 0) soft <- full_max
    focus_max <- min(full_max, soft * 1.15)
  }
  if (!is.finite(focus_max) || focus_max <= 0) focus_max <- full_max
  focus_max <- min(full_max, max(focus_max, full_max * 0.12))
  use_focus <- identical(mode, "focus") && is.finite(full_max) &&
    full_max > focus_max * 1.08
  display_max <- if (use_focus) focus_max else full_max
  if (!is.finite(display_max) || display_max <= 0) display_max <- 1
  clip_rows <- if (use_focus) {
    which(is.finite(envelope) & envelope > display_max + 1e-9)
  } else {
    integer()
  }
  list(
    mode = mode,
    full_max = full_max,
    display_max = display_max,
    focus_max = focus_max,
    clipped = length(clip_rows) > 0L,
    clip_rows = as.integer(clip_rows)
  )
}

draw_chromatogram_focus_fast <- function(result, raw_position, window = 4L,
                                         yscale = c("focus", "full")) {
  empty <- function(note = "Local chromatogram unavailable") {
    graphics::plot.new()
    graphics::title(main = note, cex.main = 0.9)
    invisible(FALSE)
  }
  yscale <- match.arg(yscale)
  pos <- suppressWarnings(as.integer(raw_position)[1])
  if (!is.list(result) || !length(pos) || !is.finite(pos)) return(empty())
  # Read-only view of the stored AB1/trace matrix; never rewrite peak data.
  trace <- result$trace
  peak_pos <- suppressWarnings(as.integer(result$peak_pos))
  cmap <- result$channel_map
  n <- length(peak_pos)
  if (is.null(trace) || length(dim(trace)) != 2L || !nrow(trace) ||
      n < 2L || is.null(cmap) || pos < 1L || pos > n) return(empty())
  cols <- suppressWarnings(as.integer(cmap[c("A", "C", "G", "T")]))
  if (length(cols) != 4L || any(!is.finite(cols)) ||
      any(cols < 1L | cols > ncol(trace))) return(empty())

  half <- max(1L, as.integer(window)[1])
  left <- max(1L, pos - half)
  right <- min(n, pos + half)
  valid <- which(is.finite(peak_pos) & peak_pos >= 1 & peak_pos <= nrow(trace))
  local <- valid[valid >= left & valid <= right]
  if (!length(local)) return(empty("No local trace peaks"))
  trace_idx <- seq.int(max(1L, min(peak_pos[local]) - 4L),
                       min(nrow(trace), max(peak_pos[local]) + 4L))
  x <- trace_to_base_x(peak_pos, trace_idx)
  values <- trace[trace_idx, cols, drop = FALSE]
  scale <- pitax_chromatogram_focus_yscale(values, mode = yscale)
  ymax <- scale$display_max
  scale_label <- if (identical(yscale, "full")) "Full scale" else "Focus scale"
  palette <- c(A = "#2ca02c", C = "#1f77b4", G = "#111111", T = "#d62728")
  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par), add = TRUE)
  graphics::par(mar = c(4.0, 4.2, 2.9, 1.1))
  graphics::plot(x, values[, 1L], type = "l", col = palette[["A"]],
                 lwd = 1.5, xaxt = "n", xlab = "Base position",
                 ylab = "Signal",
                 main = paste0("Local view | ", pos, " +/- ", half, " bases | ", scale_label),
                 xlim = c(left - 0.35, right + 0.35),
                 ylim = c(0, ymax * 1.27), cex.main = 0.92)
  for (j in 2:4) graphics::lines(x, values[, j], col = palette[j], lwd = 1.5)
  graphics::axis(1, at = seq.int(left, right), labels = seq.int(left, right), cex.axis = 0.87)
  graphics::abline(v = pos, col = "#94a3b8", lty = 2, lwd = 1.2)
  if (isTRUE(scale$clipped)) {
    # Mark clipped outliers at the display ceiling without altering stored
    # intensities or hiding that a taller peak exists.
    graphics::abline(h = ymax, col = "#f59e0b", lty = 3, lwd = 1.1)
    clip_x <- x[scale$clip_rows]
    clip_x <- clip_x[is.finite(clip_x)]
    if (length(clip_x)) {
      graphics::points(clip_x, rep(ymax, length(clip_x)),
                       pch = 17, col = "#b45309", cex = 0.85)
    }
    graphics::mtext("Clipped peak(s) above Focus scale",
                    side = 3, line = 0.05, cex = 0.72, col = "#b45309")
  }
  bases <- curated_raw_calls(result)
  labels <- bases[seq.int(left, right)]
  label_colors <- ifelse(seq.int(left, right) == pos, "#b91c1c", "#334155")
  label_colors[labels %in% c("N", "B", "D", "H", "V", "R", "Y", "S", "W", "K", "M")] <- "#7c3aed"
  graphics::text(seq.int(left, right), rep(ymax * 1.09, right - left + 1L),
                 labels = labels, col = label_colors, cex = 0.92)
  # Dye legend is rendered OUTSIDE the graphics device in the modal header
  # (CSS/HTML), so it cannot occlude the called base letters above peaks.
  invisible(TRUE)
}

# Local chromatogram around one raw base position. Builds ONLY the visible
# window (not the full read) so guided QC review stays responsive.
# QC guided review uses ~4 bases each side; consensus conflict review keeps a wider view.
make_chromatogram_focus_plot <- function(result, settings, raw_position, title, window = 12L,
                                         marker_color = "#64748b", marker_width = 1.25) {
  position <- suppressWarnings(as.integer(raw_position[1]))
  if (!is.list(result) || !length(position) || !is.finite(position[1])) {
    return(pitax_empty_plotly(list(text = paste0(title, " | no linked raw position"), x = 0)))
  }
  trace <- result$trace
  peak_pos <- as.integer(result$peak_pos)
  cmap <- result$channel_map
  n <- length(peak_pos)
  if (is.null(trace) || !nrow(trace) || n < 2 || is.null(cmap) || position < 1L || position > n) {
    return(pitax_empty_plotly(list(text = paste0(title, " | no linked raw position"), x = 0)))
  }

  half <- max(1L, as.integer(window)[1])
  left <- max(1L, position - half)
  right <- min(n, position + half)
  valid_peaks <- which(is.finite(peak_pos) & peak_pos >= 1 & peak_pos <= nrow(trace))
  local_peaks <- valid_peaks[valid_peaks >= left & valid_peaks <= right]
  if (length(local_peaks) < 1L) {
    return(pitax_empty_plotly(list(text = paste0(title, " | no peaks in window"), x = 0)))
  }

  pad <- 4L
  x_from <- max(1L, min(peak_pos[local_peaks]) - pad)
  x_to <- min(nrow(trace), max(peak_pos[local_peaks]) + pad)
  trace_idx <- seq.int(x_from, x_to)
  x_base <- trace_to_base_x(peak_pos, trace_idx)

  channel_values <- lapply(c("A", "C", "G", "T"), function(base) {
    col <- cmap[[base]]
    if (is.null(col) || is.na(col)) rep(NA_real_, length(trace_idx)) else as.numeric(trace[trace_idx, col])
  })
  names(channel_values) <- c("A", "C", "G", "T")
  all_vals <- unlist(channel_values, use.names = FALSE)
  all_vals <- all_vals[is.finite(all_vals)]
  ymax <- if (length(all_vals)) max(all_vals, na.rm = TRUE) else 1
  if (!is.finite(ymax) || ymax <= 0) ymax <- 1

  colors <- c(A = "#2ca02c", C = "#1f77b4", G = "#111111", T = "#d62728")
  p <- plotly::plot_ly()
  for (base in c("A", "C", "G", "T")) {
    p <- plotly::add_trace(
      p,
      x = x_base,
      y = channel_values[[base]],
      type = "scatter",
      mode = "lines",
      name = base,
      line = list(color = colors[[base]], width = 1.6),
      hovertemplate = paste0(base, "<br>Base position: %{x:.2f}<br>Signal: %{y:.0f}<extra></extra>")
    )
  }

  bases <- curated_raw_calls(result)
  label_idx <- seq.int(left, right)
  label_text <- bases[label_idx]
  label_colors <- ifelse(label_idx == position, "#b91c1c", "#374151")
  label_colors <- ifelse(toupper(label_text) == "N", "#7c3aed", label_colors)
  p <- plotly::add_trace(
    p,
    x = label_idx,
    y = rep(ymax * 1.08, length(label_idx)),
    type = "scatter",
    mode = "text",
    text = label_text,
    textfont = list(size = 14, color = label_colors),
    hoverinfo = "skip",
    showlegend = FALSE,
    cliponaxis = FALSE
  )

  plotly::layout(
    p,
    title = list(text = as.character(title)[1], x = 0, font = list(size = 13)),
    dragmode = FALSE,
    hovermode = "x unified",
    margin = list(l = 55, r = 40, t = 48, b = 40),
    legend = list(orientation = "h", x = 0, y = 1.12),
    xaxis = list(
      title = "Base position",
      range = c(left - 0.45, right + 0.45),
      dtick = 1,
      rangeslider = list(visible = FALSE)
    ),
    yaxis = list(title = "Signal", range = c(0, ymax * 1.22), fixedrange = TRUE),
    shapes = list(list(
      type = "line", x0 = position, x1 = position, y0 = 0, y1 = 1, yref = "paper",
      line = list(color = marker_color, width = marker_width, dash = "dash")
    ))
  ) |>
    plotly::config(displayModeBar = FALSE, displaylogo = FALSE)
}

# Next Active ambiguous-peak position after current, skipping session-deferred
# positions. Returns NA_integer_ when the guided pass has no further target.
pitax_next_active_peak_position <- function(flag_df, current_position = NA_integer_, deferred = integer()) {
  if (!is.data.frame(flag_df) || !nrow(flag_df) || !"Position" %in% names(flag_df)) {
    return(NA_integer_)
  }
  pos <- suppressWarnings(as.integer(flag_df$Position))
  keep <- is.finite(pos)
  if ("Review_status" %in% names(flag_df)) {
    keep <- keep & flag_df$Review_status == "Active"
  }
  active <- sort(unique(pos[keep]))
  deferred <- unique(suppressWarnings(as.integer(deferred)))
  deferred <- deferred[is.finite(deferred)]
  if (length(deferred)) active <- active[!active %in% deferred]
  if (!length(active)) return(NA_integer_)
  current <- suppressWarnings(as.integer(current_position[1]))
  if (!is.finite(current)) return(as.integer(active[1]))
  later <- active[active > current]
  if (length(later)) return(as.integer(later[1]))
  NA_integer_
}


# ============================================================
# QC plots used both on-screen and in exported checkpoints
# ============================================================

# Display-cache fingerprint only. Does not alter metrics or drawing.
qc_plot_fingerprint <- function(result, settings) {
  revision <- if (is.list(result$curation)) {
    suppressWarnings(as.integer(result$curation$revision[1]))
  } else {
    NA_integer_
  }
  sm <- result$summary
  trim_start <- if (!is.null(sm) && is.data.frame(sm) && nrow(sm)) {
    suppressWarnings(as.integer(sm$trim_start[1]))
  } else {
    NA_integer_
  }
  trim_end <- if (!is.null(sm) && is.data.frame(sm) && nrow(sm)) {
    suppressWarnings(as.integer(sm$trim_end[1]))
  } else {
    NA_integer_
  }
  sample_id <- if (!is.null(result$sample_id) && length(result$sample_id)) {
    as.character(result$sample_id)[1]
  } else {
    ""
  }
  min_peak <- if (!is.null(settings$min_peak_ratio) && length(settings$min_peak_ratio)) {
    as.character(settings$min_peak_ratio)[1]
  } else {
    ""
  }
  abs_max <- if (!is.null(settings$absolute_max_base_index) && length(settings$absolute_max_base_index)) {
    as.character(settings$absolute_max_base_index)[1]
  } else {
    ""
  }
  paste(
    sample_id,
    if (length(revision) && is.finite(revision[1])) as.character(revision[1]) else "NA",
    if (length(trim_start) && is.finite(trim_start[1])) as.character(trim_start[1]) else "NA",
    if (length(trim_end) && is.finite(trim_end[1])) as.character(trim_end[1]) else "NA",
    min_peak,
    abs_max,
    sep = "|"
  )
}

draw_qc_metrics <- function(result, settings) {
  metrics <- result$metrics
  sm <- result$summary
  if (is.null(metrics) || !nrow(metrics)) {
    plot.new(); text(0.5, 0.5, "No QC metrics available")
    return(invisible(NULL))
  }

  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par), add = TRUE)
  par(mfrow = c(2, 1), mar = c(4, 5, 3, 2))

  plot(
    metrics$index, metrics$called_signal, type = "l",
    xlab = "Base-call index", ylab = "Called-base signal",
    main = paste0(result$sample_id, " - called-base signal")
  )
  if (!is.na(sm$trim_start)) abline(v = sm$trim_start, lty = 2)
  if (!is.na(sm$trim_end)) abline(v = sm$trim_end, lty = 2)
  if (!is.null(settings$absolute_max_base_index)) abline(v = settings$absolute_max_base_index, lty = 3)
  if (!is.na(sm$collapse_index)) abline(v = sm$collapse_index, lty = 4)

  finite_ratio <- metrics$peak_ratio[is.finite(metrics$peak_ratio)]
  ymax <- if (length(finite_ratio)) max(5, min(10, max(finite_ratio, na.rm = TRUE))) else 5
  plot(
    metrics$index, metrics$peak_ratio, type = "l",
    xlab = "Base-call index", ylab = "Called peak / second peak",
    main = paste0(result$sample_id, " - peak ratio"), ylim = c(0, ymax)
  )
  if (!is.null(settings$min_peak_ratio)) abline(h = settings$min_peak_ratio, lty = 2)
  if (!is.na(sm$trim_start)) abline(v = sm$trim_start, lty = 2)
  if (!is.na(sm$trim_end)) abline(v = sm$trim_end, lty = 2)
  if (!is.null(settings$absolute_max_base_index)) abline(v = settings$absolute_max_base_index, lty = 3)
  if (!is.na(sm$collapse_index)) abline(v = sm$collapse_index, lty = 4)
  invisible(NULL)
}

write_qc_plot_png <- function(result, settings, file) {
  grDevices::png(file, width = 1500, height = 900, res = 140)
  on.exit(grDevices::dev.off(), add = TRUE)
  draw_qc_metrics(result, settings)
  invisible(file)
}
