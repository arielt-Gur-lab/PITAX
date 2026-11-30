  # ---------------- PITAX 3.0 Stage 1: AB1 evidence audit ----------------
  output$ab1_evidence_run_table <- renderDT({
    if (!is.list(rv$results) || !length(rv$results)) {
      if (!qc_has_uploaded_ab1()) {
        return(datatable(
          data.frame(Message = qc_workspace_empty_message(), stringsAsFactors = FALSE),
          rownames = FALSE, selection = "none", options = list(dom = "t")
        ))
      }
      req(FALSE)
    }
    df <- ab1_evidence_run_summary(rv$results)
    if (!nrow(df)) {
      return(datatable(data.frame(Message = "No AB1 evidence has been captured in this run."),
                       rownames = FALSE, selection = "none", options = list(dom = "t")))
    }
    display <- df
    display$Sample <- vapply(display$Sample, qc_display_name, character(1))
    names(display) <- c(
      "Sample", "Evidence", "Quality tag", "Quality coverage (%)",
      "Auto trim start", "Auto trim end", "Auto trim length", "Median quality | auto trim",
      "Q>=20 | auto trim (%)", "Q>=30 | auto trim (%)",
      "PCON window start", "PCON window end", "PCON window length", "PCON window shift",
      "Median quality | PCON window", "Q>=20 | PCON window (%)", "Q>=30 | PCON window (%)",
      "Primary position source",
      "Primary position coverage (%)", "Primary positions different (%)", "Median |position Delta|",
      "Legacy map", "Canonical A/C/G/T map", "Maps match",
      "Legacy call is max (%)", "Canonical call is max (%)",
      "Canonical call is max | auto trim (%)", "Median called/alternative ratio | auto trim"
    )
    datatable(
      display,
      rownames = FALSE,
      filter = "top",
      selection = "single",
      options = list(pageLength = 12, scrollX = TRUE, autoWidth = TRUE, dom = "tip")
    )
  })

  # The run-audit table and the Sample dropdown now share one source of truth.
  # Clicking an audit row selects the same sample throughout the QC workspace.
  observeEvent(input$ab1_evidence_run_table_rows_selected, {
    idx <- input$ab1_evidence_run_table_rows_selected
    if (is.null(idx) || length(idx) != 1L || idx < 1L) return()
    df <- ab1_evidence_run_summary(rv$results)
    if (idx > nrow(df)) return()
    key <- pitax_result_key_for_sample(rv$results, df$Sample[idx])
    if (nzchar(key)) updateSelectInput(session, "inspect_sample", selected = key)
  }, ignoreInit = TRUE)

  output$ab1_evidence_selected_note <- renderUI({
    key <- selected_sample_key()
    r <- selected_result()
    sid <- pitax_result_sample_id(r, key)
    display_name <- qc_display_name(key)
    sample_label <- if (!identical(display_name, sid)) paste0(display_name, " (original: ", sid, ")") else sid
    ev <- r$ab1_evidence
    if (is.null(ev)) {
      return(div(class = "status-note",
                 tags$strong(paste0("Selected sample: ", sample_label, ". ")),
                 "This sample has no Stage 1 evidence object. Reprocess the original AB1 with the current build to create the audit."))
    }
    if (!is.null(ev$error) && nzchar(as.character(ev$error)[1])) {
      return(div(class = "status-error", tags$strong(paste0("Selected sample: ", sample_label, ". ")),
                 paste0("Evidence audit error: ", as.character(ev$error)[1],
                        ". The established trimming result was preserved.")))
    }
    sm <- ab1_evidence_result_summary(r)
    tagList(
      div(class = "compact-hint", tags$strong(paste0("Selected sample: ", sample_label))),
      div(class = "peak-flag-summary",
          div(class = "peak-flag-pill", tags$strong(sm$Quality_tag[1]), " quality tag"),
          div(class = "peak-flag-pill", tags$strong(ifelse(is.finite(sm$Median_quality_auto_trim[1]), sm$Median_quality_auto_trim[1], "NA")), " median quality in auto trim"),
          div(class = "peak-flag-pill", tags$strong(ifelse(is.finite(sm$Q20_auto_trim_percent[1]), paste0(sm$Q20_auto_trim_percent[1], "%"), "NA")), " Q>=20 in auto trim"),
          div(class = "peak-flag-pill", tags$strong(ifelse(is.finite(sm$Primary_position_difference_percent[1]), paste0(sm$Primary_position_difference_percent[1], "%"), "NA")), " PLOC vs legacy positions differ")),
      div(class = "compact-hint",
          "The current build retains the active legacy auto trim and a same-length PCON-only comparison. The comparison is observational and does not change the processed sequence.")
    )
  })

  output$ab1_trim_comparison_table <- renderDT({
    d <- pitax_trim_window_comparison(selected_result())
    names(d) <- c(
      "Window", "Status", "Start", "End", "Length", "Quality coverage (%)",
      "Median quality", "Q>=20 (%)", "Q>=30 (%)", "Start shift"
    )
    datatable(d, rownames = FALSE, selection = "none", options = list(dom = "t", scrollX = TRUE, autoWidth = TRUE))
  })

  output$ab1_evidence_detail_table <- renderDT({
    key <- selected_sample_key()
    r <- selected_result()
    ev <- r$ab1_evidence
    if (is.null(ev) || !is.data.frame(ev$detail) || !nrow(ev$detail)) {
      return(datatable(data.frame(Message = "No per-base Stage 1 evidence available for this sample."),
                       rownames = FALSE, selection = "none", options = list(dom = "t")))
    }
    d <- pitax_add_trim_membership(ev$detail, r)
    d$Sample_ID <- pitax_result_sample_id(r, key)
    d$Final_Name <- qc_display_name(key)
    keep <- c(
      "Sample_ID", "Final_Name", "Position", "Base", "In_auto_trim", "In_quality_proposed_window", "Basecaller_quality",
      "Legacy_primary_peak_pos", "Raw_ABIF_primary_peak_pos", "Primary_peak_pos_delta",
      "Legacy_called_signal", "Legacy_called_is_max",
      "Canonical_called_signal", "Canonical_best_alt_signal", "Canonical_called_to_alt_ratio",
      "Canonical_best_channel", "Canonical_called_is_max"
    )
    d <- d[, intersect(keep, names(d)), drop = FALSE]
    numeric_cols <- names(d)[vapply(d, is.numeric, logical(1))]
    for (nm in numeric_cols) d[[nm]] <- round(d[[nm]], 3)
    datatable(d, rownames = FALSE, filter = "top",
              options = list(pageLength = 15, scrollX = TRUE, autoWidth = TRUE, dom = "tip"))
  })

  output$primer_match_table <- renderDT({
    req(isTRUE(input$enable_primer_mapping))
    datatable(primer_match_table(selected_result(), selected_processing_settings()), rownames = FALSE,
              options = list(dom = "t", scrollX = TRUE, autoWidth = TRUE))
  })
  output$primer_alignment <- renderText({
    req(isTRUE(input$enable_primer_mapping))
    primer_alignment_text(selected_result(), selected_processing_settings())
  })
  output$amplicon_overview <- renderPlot({
    sid <- input$inspect_sample
    if (is.null(sid) || length(sid) != 1L) {
      draw_amplicon_overview_empty(if (!qc_has_uploaded_ab1()) qc_workspace_empty_message() else NULL)
      return(invisible(NULL))
    }
    sid <- as.character(sid)[1]
    if (!nzchar(sid) || !(sid %in% names(rv$results))) {
      # Missing/stale selection: quiet empty plot; do not fall back to another sample.
      draw_amplicon_overview_empty(if (!qc_has_uploaded_ab1()) qc_workspace_empty_message() else NULL)
      return(invisible(NULL))
    }
    r <- rv$results[[sid]]
    if (is.null(r)) {
      draw_amplicon_overview_empty(NULL)
      return(invisible(NULL))
    }
    draw_amplicon_overview(r, settings_for_result(r))
  })
  output$expected_amplicon_note <- renderUI({
    settings <- selected_processing_settings()
    span(class = "peak-flag-pill", title = "Assay metadata only; not a fixed coordinate on the Sanger read.",
         paste0("Expected amplicon: ", settings$expected_amplicon_len, " bp | Locus: ", settings$target))
  })

  # One cache per Shiny session, covering only the currently inspected read.
  # Review marks and audit revisions do not invalidate trace evidence; manual
  # base edits/trim changes still force recalculation (and scientific review).
  peak_flag_cache <- new.env(parent = emptyenv())
  all_current_peak_flags <- reactive({
    req(selected_result())
    scope <- if (!is.null(input$peak_flag_scope) && input$peak_flag_scope %in% c("trimmed", "raw")) input$peak_flag_scope else "trimmed"
    perf_measure("qc.peak_flags", {
      pitax_cached_peak_flags(
        peak_flag_cache,
        sample_id = selected_sample_key(),
        result = selected_result(),
        scope = scope,
        params = ambiguous_peak_params_from_settings(selected_processing_settings())
      )
    })
  })

  current_peak_flags <- reactive({
    df <- all_current_peak_flags()
    if (!nrow(df)) return(df)
    if (!isTRUE(input$show_reviewed_flags)) df <- df[df$Review_status != "Reviewed", , drop = FALSE]
    rownames(df) <- NULL
    df
  })

  center_chromatogram_at <- function(pos, half_window = 20) {
    n <- length(selected_result()$peak_pos)
    pos <- suppressWarnings(as.numeric(pos))
    if (!is.finite(pos) || n < 1) return(invisible(NULL))
    range <- c(max(1, pos - half_window), min(n, pos + half_window))
    proxy <- plotly::plotlyProxy("chromatogram_plot", session)
    plotly::plotlyProxyInvoke(proxy, "relayout", list(xaxis.range = range))
    invisible(NULL)
  }

  reset_peak_review_pass <- function() {
    rv$peak_review_deferred <- integer()
  }

  observeEvent(input$inspect_sample, {
    reset_peak_review_pass()
    rv$peak_review_open <- FALSE
    rv$peak_review_shell_open <- FALSE
  }, ignoreInit = TRUE)

  active_peak_flags_for_pass <- function() {
    df <- all_current_peak_flags()
    if (!nrow(df)) return(df)
    df[df$Review_status == "Active", , drop = FALSE]
  }

  next_peak_review_position <- function(current = NA_integer_) {
    pitax_next_active_peak_position(
      active_peak_flags_for_pass(),
      current_position = current,
      deferred = rv$peak_review_deferred
    )
  }

  close_peak_review_shell <- function() {
    rv$peak_review_open <- FALSE
    rv$peak_review_shell_open <- FALSE
    rv$context_peak_flag <- NULL
    removeModal()
  }

  open_peak_review_at <- function(pos, recenter = TRUE, reopen_shell = FALSE) {
    perf_measure(if (isTRUE(reopen_shell)) "guided.open_server" else "guided.next_server", {
    pos <- suppressWarnings(as.integer(pos[1]))
    if (!is.finite(pos)) {
      close_peak_review_shell()
      showNotification("No more active ambiguous positions in this review pass.", type = "message", duration = 5)
      return(invisible(FALSE))
    }
    df <- all_current_peak_flags()
    row <- df[df$Position == pos, , drop = FALSE]
    if (!nrow(row) && exists("pitax_site_review_as_peak_flag", mode = "function")) {
      # Automatic Resolution Audit / reassessment: open from site_review when
      # the position is not in the current ambiguous-peak flag table.
      row <- tryCatch(
        pitax_site_review_as_peak_flag(selected_result(), pos),
        error = function(e) data.frame()
      )
    }
    if (!is.data.frame(row) || !nrow(row)) {
      close_peak_review_shell()
      if (isTRUE(recenter)) center_chromatogram_at(pos)
      showNotification("That position is no longer available for review.", type = "warning", duration = 5)
      return(invisible(FALSE))
    }
    if (isTRUE(recenter)) center_chromatogram_at(pos)
    show_peak_curation_menu(row[1, , drop = FALSE], reopen_shell = reopen_shell)
    invisible(TRUE)
    })
  }

  advance_peak_review_after <- function(current_pos) {
    nxt <- next_peak_review_position(current_pos)
    if (!is.finite(nxt)) {
      close_peak_review_shell()
      showNotification("No more active ambiguous positions in this review pass.", type = "message", duration = 5)
      return(invisible(FALSE))
    }
    # Keep the open modal shell; only swap the active position content.
    open_peak_review_at(nxt, recenter = FALSE)
  }

  peak_review_base_choices <- function(flag_row) {
    call <- toupper(as.character(flag_row$Call[1]))
    comp <- as.character(flag_row$Competing_channel[1])
    comp_candidates <- unique(strsplit(gsub("[^ACGTN/]", "", toupper(comp)), "/", fixed = TRUE)[[1]])
    comp_candidates <- comp_candidates[comp_candidates %in% c("A", "C", "G", "T", "N")]
    # Quick single-base choices stay accessible in one click. A previous
    # ambiguity edit is shown as the current call and selected separately
    # below, never silently replaced with N or an inferred top dye channel.
    bases <- unique(c("A", "C", "G", "T", "N",
                      if (call %in% pitax_iupac_call_codes()) call else character()))
    labels <- vapply(bases, function(b) {
      if (identical(b, call)) paste0(b, " (current)") else b
    }, character(1))
    selected <- if (call %in% bases) call else "N"
    list(choices = stats::setNames(bases, labels), selected = selected, call = call, pair_code = {
      if (call %in% c("A", "C", "G", "T") && length(comp_candidates) && comp_candidates[1] %in% c("A", "C", "G", "T") &&
          comp_candidates[1] != call) iupac_for_pair(call, comp_candidates[1]) else NA_character_
    })
  }

  output$ambiguous_peak_summary <- renderUI({
    perf_measure("qc.ambiguous_peak_summary_render", {
    all_df <- all_current_peak_flags()
    active <- if (nrow(all_df)) all_df[all_df$Review_status == "Active", , drop = FALSE] else all_df
    total <- nrow(active)
    strong_count <- if (total) sum(active$Severity == "Strong", na.rm = TRUE) else 0L
    moderate_count <- if (total) sum(active$Severity == "Moderate", na.rm = TRUE) else 0L
    auto_count <- if (total && "Auto_correct_candidate" %in% names(active)) sum(active$Auto_correct_candidate %in% TRUE, na.rm = TRUE) else 0L
    reviewed_count <- if (nrow(all_df)) sum(all_df$Review_status == "Reviewed", na.rm = TRUE) else 0L
    r <- ensure_curation_state(selected_result())
    div(class = "peak-flag-summary",
        div(class = "peak-flag-pill", tags$strong(total), " active"),
        div(class = "peak-flag-pill", tags$strong(strong_count), " strong"),
        div(class = "peak-flag-pill", tags$strong(moderate_count), " moderate"),
        if (auto_count > 0) div(class = "peak-flag-pill", tags$strong(auto_count), " high-confidence proposals") else NULL,
        if (reviewed_count > 0) div(class = "peak-flag-pill", tags$strong(reviewed_count), " reviewed") else NULL,
        if (r$curation$revision > 0) div(class = "manual-edit-badge", paste0("Curation revision ", r$curation$revision)) else NULL)
    })
  })

  output$ambiguous_peak_table <- renderDT({
    perf_measure("qc.ambiguous_peak_table_render", {
    df <- current_peak_flags()
    if (!nrow(df)) {
      return(datatable(
        data.frame(Message = "No active ambiguous channel-competition positions in the selected scope."),
        rownames = FALSE, selection = "none", options = list(dom = "t")
      ))
    }
    show <- df[, c("Position", "Call", "Competing_channel", "Peak_ratio", "Competitor_percent",
                   "Competitor_peak_offset", "Basecaller_quality", "Top_channel",
                   "Top_to_second_ratio", "Peak_prominence_percent", "Peak_separation",
                   "Review_hint", "Severity", "Flag", "Auto_correct_candidate", "Review_status"), drop = FALSE]
    show$Auto_correct_candidate <- ifelse(show$Auto_correct_candidate %in% TRUE, "Yes", "")
    names(show) <- c("Position", "Call", "Competing channel", "Peak ratio", "Competitor / called (%)",
                     "Peak offset", "Basecaller Q (N)", "Top channel (N)",
                     "Top / next (N)", "Peak prominence % (N)", "Peak shape (N)",
                     "N review note", "Severity", "Flag", "Auto", "Status")
    datatable(
      show,
      rownames = FALSE,
      # Explicit per-click events are required: single-row DT selection
      # remains selected after closing a modal, so a second click on the same
      # row does NOT emit rows_selected. Use the actual Position in row.data()
      # (not displayed row index, which changes with sort/pagination).
      selection = "none",
      filter = "none",
      callback = JS("
        function openFlagRow(rowData, contextMenu) {
          if (!rowData || rowData.length < 1) return;
          var position = Number(rowData[0]);
          if (!Number.isInteger(position) || position < 1) return;
          Shiny.setInputValue(
            contextMenu ? 'peak_flag_context' : 'peak_flag_row_click',
            {position: position, nonce: Date.now() + Math.random()},
            {priority: 'event'}
          );
        }
        table.on('click', 'tbody tr', function(e) {
          openFlagRow(table.row(this).data(), false);
        });
        table.on('contextmenu', 'tbody tr', function(e) {
          e.preventDefault();
          openFlagRow(table.row(this).data(), true);
        });
      "),
      options = list(pageLength = 10, lengthChange = FALSE, scrollX = FALSE, autoWidth = TRUE, dom = "tip", order = list(list(0, "asc")))
    )
    })
  })

  observeEvent(input$peak_flag_row_click, {
    pos <- suppressWarnings(as.integer(input$peak_flag_row_click$position[1]))
    if (!length(pos) || !is.finite(pos)) return()
    open_peak_review_at(pos, reopen_shell = TRUE)
  }, ignoreInit = TRUE)

  flag_evidence_text <- function(flag_row) {
    if (is.null(flag_row) || !nrow(flag_row)) return("")
    paste0(
      "Call ", flag_row$Call[1], "; competitor ", flag_row$Competing_channel[1],
      "; called signal ", flag_row$Called_signal[1],
      "; competitor signal ", flag_row$Competitor_signal[1],
      "; peak ratio ", flag_row$Peak_ratio[1],
      "; competitor/called ", flag_row$Competitor_percent[1], "%",
      if ("Competitor_peak_offset" %in% names(flag_row) && is.finite(flag_row$Competitor_peak_offset[1])) paste0("; peak offset ", flag_row$Competitor_peak_offset[1]) else "",
      "; flag: ", flag_row$Flag[1]
    )
  }

  # Keep only the high-value evidence visible in the guided workflow.
  # The complete diagnostic set is one click away in a collapsed disclosure.
  # This avoids a tall, scroll-heavy modal for every N/ambiguous call.
  peak_review_metrics_ui <- function(flag_row) {
    if (is.null(flag_row) || !nrow(flag_row)) return(NULL)
    metric <- function(label, value) {
      value_text <- paste(as.character(value), collapse = " ")
      div(class = "peak-review-metric", title = paste0(label, ": ", value_text),
          span(class = "peak-review-metric-label", label),
          span(class = "peak-review-metric-value", value))
    }
    offset <- if ("Competitor_peak_offset" %in% names(flag_row) && is.finite(flag_row$Competitor_peak_offset[1])) {
      as.character(flag_row$Competitor_peak_offset[1])
    } else {
      "NA"
    }
    call <- as.character(flag_row$Call[1])
    is_n <- identical(toupper(call), "N")
    call_value <- if (is_n) tags$span(class = "peak-review-n-call", "N") else call
    fmt <- function(value, digits = 2L) {
      value <- suppressWarnings(as.numeric(value)[1])
      if (length(value) && is.finite(value)) as.character(round(value, digits)) else "Unavailable"
    }
    # Local Peak Position Offset / morphology for the open position only.
    # Cached with the same session environment as competition flags.
    pos <- suppressWarnings(as.integer(flag_row$Position[1]))
    diag <- tryCatch(
      pitax_cached_channel_peak_diagnostics(
        peak_flag_cache,
        sample_id = selected_sample_key(),
        result = selected_result(),
        position = pos
      ),
      error = function(e) data.frame()
    )
    interp <- pitax_peak_scientific_interpretation(diag, called_base = call)
    channel_note <- if (length(interp$channel_summaries)) {
      div(class = "peak-review-channel-summaries",
          lapply(interp$channel_summaries, function(line) div(class = "compact-hint", line)))
    } else NULL
    science_block <- div(
      class = "peak-review-science",
      channel_note,
      div(class = "peak-review-interpretation",
          tags$strong("Interpretation: "),
          span(as.character(interp$interpretation)[1])),
      div(class = "compact-hint", as.character(interp$evidence_note)[1])
    )
    offset_rows <- if (is.data.frame(diag) && nrow(diag)) {
      lapply(seq_len(nrow(diag)), function(i) {
        off_t <- diag$Offset_trace[i]
        off_b <- diag$Offset_bases[i]
        metric(
          paste0(diag$Channel[i], " offset"),
          if (is.finite(off_t) && is.finite(off_b)) {
            paste0(off_t, " trace / ", round(off_b, 2), " bases")
          } else {
            "Unavailable"
          }
        )
      })
    } else NULL
    primary <- if (is_n) tagList(
      metric("Basecaller Q", fmt(flag_row$Basecaller_quality[1], 0L)),
      metric("Dominant dye", flag_row$Top_channel[1]),
      metric("Top / next", fmt(flag_row$Top_to_second_ratio[1])),
      metric("Peak ratio", fmt(flag_row$Peak_ratio[1])),
      metric("Competition", paste0(fmt(flag_row$Competitor_percent[1], 1L), "%")),
      metric("Separation", flag_row$Peak_separation[1])
    ) else tagList(
      metric("Peak ratio", fmt(flag_row$Peak_ratio[1])),
      metric("Competition", paste0(fmt(flag_row$Competitor_percent[1], 1L), "%")),
      metric("Competitor", flag_row$Competing_channel[1]),
      metric("Peak offset", offset),
      metric("Called signal", fmt(flag_row$Called_signal[1], 0L)),
      metric("Other signal", fmt(flag_row$Competitor_signal[1], 0L))
    )
    tagList(
      div(class = "peak-review-callout",
          tags$strong(tagList(call_value, "  <->  ", flag_row$Competing_channel[1])),
          span(class = "peak-flag-pill", flag_row$Severity[1])),
      science_block,
      div(class = "peak-review-metrics peak-review-metrics-main", primary),
      tags$details(class = "peak-review-evidence-details",
          tags$summary("Full signal evidence"),
          div(class = "peak-review-metrics peak-review-metrics-extra",
              metric("Position", as.character(flag_row$Position[1])),
              metric("Call", call_value),
              metric("Competitor", as.character(flag_row$Competing_channel[1])),
              metric("Peak ratio", fmt(flag_row$Peak_ratio[1])),
              metric("Competitor / called", paste0(fmt(flag_row$Competitor_percent[1], 1L), "%")),
              metric("Called signal", fmt(flag_row$Called_signal[1], 0L)),
              metric("Competitor signal", fmt(flag_row$Competitor_signal[1], 0L)),
              metric("Peak offset", offset),
              offset_rows,
              if (is_n) tagList(
                metric("Dominant channel", as.character(flag_row$Top_channel[1])),
                metric("Top / next", fmt(flag_row$Top_to_second_ratio[1])),
                metric("Original basecaller Q", fmt(flag_row$Basecaller_quality[1], 0L)),
                metric("Peak prominence", paste0(fmt(flag_row$Peak_prominence_percent[1]), "%")),
                metric("Peak separation", as.character(flag_row$Peak_separation[1]))
              ) else NULL,
              metric("Flag", as.character(flag_row$Flag[1])),
              metric("Status", as.character(flag_row$Review_status[1]))),
          if (is_n) div(class = "compact-hint", as.character(flag_row$Review_hint[1])) else NULL)
    )
  }

  show_peak_review_shell <- function() {
    rv$peak_review_shell_generation <- as.integer(rv$peak_review_shell_generation) + 1L
    showModal(modalDialog(
      title = uiOutput("peak_review_modal_title"),
      # Marker lets the browser report ESC, backdrop and X dismissals,
      # with a generation token so delayed events cannot close newer shells.
      tags$span(class = "pitax-peak-review-shell-marker", style = "display:none",
                `data-generation` = rv$peak_review_shell_generation),
      easyClose = TRUE, size = "l",
      div(class = "peak-review-modal-grid",
          div(class = "peak-review-modal-plot",
              # Separate legend from chromatogram so the A/C/G/T keys never
              # overlap base letters when the display is short/compact.
              div(class = "peak-review-dye-legend", `aria-label` = "Trace dye channels",
                span(class = "dye-key dye-a", "A"),
                span(class = "dye-key dye-c", "C"),
                span(class = "dye-key dye-g", "G"),
                span(class = "dye-key dye-t", "T")),
              # Display-only Y-axis mode: action buttons update rv so the plot
              # always re-renders. Focus resists outlier spikes; Full restores
              # the absolute local maximum. Trace/QC data unchanged.
              div(class = "peak-review-yscale-toggle btn-group", role = "group",
                  `aria-label` = "Chromatogram Y scale",
                  actionButton("peak_review_yscale_focus", "Focus Scale",
                               class = "btn-default btn-sm peak-review-yscale-btn"),
                  actionButton("peak_review_yscale_full", "Full Scale",
                               class = "btn-default btn-sm peak-review-yscale-btn")),
              plotOutput("peak_review_local_plot", height = "340px"),
              # Manual left/right trims are frequent QC actions: always
              # visible and immediately accessible, no disclosure click.
              div(class = "peak-review-trim-inline",
                  uiOutput("peak_review_advanced_ui"))),
          div(class = "peak-review-modal-side", uiOutput("peak_review_side_ui"))),
      div(class = "peak-review-primary-actions",
          actionButton("peak_review_continue", "Continue", icon = icon("arrow-right"),
                       class = "btn-primary", title = "Mark reviewed (remove from active flags) and open the next position."),
          actionButton("peak_review_change", "Change base", icon = icon("edit"),
                       class = "btn-warning", title = "Choose A/C/G/T/N above, confirm the edit, then continue."),
          actionButton("peak_review_flag", "Flag & continue", icon = icon("flag"),
                       title = "Keep this position active, defer it for this pass, and open the next position.")),
      footer = actionButton("peak_review_close", "Close", class = "btn-default")
    ))
  }

  show_peak_curation_menu <- function(flag_row, reopen_shell = FALSE) {
    if (is.null(flag_row) || !nrow(flag_row)) return()
    rv$context_peak_flag <- flag_row[1, , drop = FALSE]
    rv$peak_review_open <- TRUE
    rv$peak_review_advance <- FALSE
    # A fresh user click must open the shell even if a browser-side backdrop
    # dismissal has not yet been acknowledged by the server.
    if (isTRUE(reopen_shell) || !isTRUE(rv$peak_review_shell_open)) {
      rv$peak_review_shell_open <- TRUE
      show_peak_review_shell()
    }
  }

  output$peak_review_modal_title <- renderUI({
    req(isTRUE(rv$peak_review_open), rv$context_peak_flag)
    perf_measure("qc.guided_title_render", {
      pos <- as.integer(rv$context_peak_flag$Position[1])
      call <- as.character(rv$context_peak_flag$Call[1])
      span(paste0("Guided review | position ", pos, " | call ", call))
    })
  })

  output$peak_review_side_ui <- renderUI({
    req(isTRUE(rv$peak_review_open), rv$context_peak_flag)
    perf_measure("qc.guided_side_ui_render", {
    flag_row <- rv$context_peak_flag
    pos <- as.integer(flag_row$Position[1])
    choice <- peak_review_base_choices(flag_row)
    r <- ensure_curation_state(selected_result())
    st <- as.integer(r$summary$trim_start[1]); en <- as.integer(r$summary$trim_end[1])
    in_trim <- is.finite(st) && is.finite(en) && pos >= st && pos <= en
    trim_len <- if (in_trim) en - st + 1L else NA_integer_
    edge_zone <- if (in_trim) max(8L, min(40L, ceiling(trim_len * 0.15))) else NA_integer_
    recommendation <- ""
    if (in_trim) {
      dl <- pos - st; dr <- en - pos
      if (dl <= edge_zone || dr <= edge_zone) {
        recommendation <- if (dl <= dr) "Recommended: trim the left edge through this position." else "Recommended: trim the right edge from this position."
      }
    }
    remaining_note <- {
      nxt <- next_peak_review_position(pos)
      if (is.finite(nxt)) paste0("Next active after this: ", nxt) else "Last active position in this pass"
    }
    tagList(
      peak_review_metrics_ui(flag_row),
      div(class = "peak-review-next-hint",
        span(remaining_note),
        if (nzchar(recommendation))
          span(title = recommendation, icon("info-circle"), " Edge trim available")
        else NULL),
      radioButtons(
        "manual_base_choice",
        "Single base / unresolved",
        choices = choice$choices,
        selected = choice$selected,
        inline = TRUE
      ),
      div(class = "curation-actions",
        selectInput(
          "manual_iupac_choice",
          "Or choose an IUPAC ambiguity code",
          choices = c("Choose ambiguity..." = "", pitax_iupac_ambiguity_choices()),
          selected = if (as.character(flag_row$Call[1]) %in% unname(pitax_iupac_ambiguity_choices()))
            as.character(flag_row$Call[1]) else ""
        ),
        actionButton(
          "peak_review_apply_iupac",
          "Apply ambiguity",
          icon = icon("check"),
          class = "btn-default",
          title = "Manually choose M=A/C, V=A/C/G or another valid IUPAC code. Never auto-infer an unresolved base."
        )
      ),
      div(class = "compact-hint peak-review-interpretation-note",
          "Manual IUPAC choice; keep N when evidence is unresolved. W means A or T biologically, but NCBI BLAST does not necessarily score W as a full match to A or T."),
      if (!is.na(choice$pair_code)) div(class = "curation-actions",
          actionButton("context_iupac_preview", paste0("Set ambiguity ", choice$pair_code))) else NULL
    )
    })
  })

  output$peak_review_advanced_ui <- renderUI({
    req(isTRUE(rv$peak_review_open), rv$context_peak_flag)
    perf_measure("qc.guided_advanced_ui_render", {
    pos <- as.integer(rv$context_peak_flag$Position[1])
    r <- ensure_curation_state(selected_result())
    st <- as.integer(r$summary$trim_start[1]); en <- as.integer(r$summary$trim_end[1])
    in_trim <- is.finite(st) && is.finite(en) && pos >= st && pos <= en
    if (!in_trim) {
      return(div(class = "compact-hint peak-review-trim-unavailable",
        "Manual trim is available only for bases within the retained sequence."))
    }
    div(class = "curation-actions peak-review-trim-controls",
        actionButton("context_trim_left", paste0("Trim left through ", pos),
                     title = "Exclude this base and all earlier retained bases; confirmation required."),
        actionButton("context_trim_right", paste0("Trim right from ", pos),
                     title = "Exclude this base and all later retained bases; confirmation required."))
    })
  })

  # This 9-base inset has no zoom/pan interaction. A small R graphics PNG
  # avoids allocating and mounting an entire Plotly widget at each position.
  # The full QC chromatogram remains interactive and retains its zoom state.
  output$peak_review_local_plot <- renderPlot({
    req(isTRUE(rv$peak_review_open), rv$context_peak_flag)
    yscale <- as.character(rv$peak_review_yscale)[1]
    if (!length(yscale) || is.na(yscale) || !yscale %in% c("focus", "full")) {
      yscale <- "focus"
    }
    perf_measure("qc.guided_plot_render", {
      draw_chromatogram_focus_fast(
        selected_result(),
        raw_position = as.integer(rv$context_peak_flag$Position[1]),
        window = 4L,
        yscale = yscale
      )
    })
  }, res = 96)

  observeEvent(input$peak_review_yscale_focus, {
    rv$peak_review_yscale <- "focus"
  }, ignoreInit = TRUE)

  observeEvent(input$peak_review_yscale_full, {
    rv$peak_review_yscale <- "full"
  }, ignoreInit = TRUE)

  observeEvent(input$peak_review_close, {
    close_peak_review_shell()
  }, ignoreInit = TRUE)

  observeEvent(input$peak_review_modal_dismissed, {
    # easyClose = TRUE permits closing without the Close button. Reject a
    # delayed dismissal from an older shell if a fresh click already reopened.
    generation <- suppressWarnings(as.integer(input$peak_review_modal_dismissed$generation[1]))
    if (!length(generation) || !is.finite(generation) ||
        !isTRUE(isolate(rv$peak_review_shell_open)) ||
        !identical(generation, isolate(as.integer(rv$peak_review_shell_generation)))) return()
    rv$peak_review_open <- FALSE
    rv$peak_review_shell_open <- FALSE
    rv$context_peak_flag <- NULL
  }, ignoreInit = TRUE)

  observeEvent(input$peak_flag_context, {
    pos <- suppressWarnings(as.integer(input$peak_flag_context$position))
    if (!is.finite(pos)) return()
    open_peak_review_at(pos, reopen_shell = TRUE)
  }, ignoreInit = TRUE)

  observeEvent(input$peak_review_start, {
    req(selected_result())
    reset_peak_review_pass()
    first <- next_peak_review_position(NA_integer_)
    if (!is.finite(first)) {
      showNotification("No active ambiguous positions to review.", type = "message", duration = 5)
      return()
    }
    open_peak_review_at(first, reopen_shell = TRUE)
  }, ignoreInit = TRUE)

  rv$last_qc_chrom_click_key <- ""
  observe({
    click <- plotly::event_data("plotly_click", source = "qc_chromatogram")
    if (is.null(click) || !nrow(click)) return()
    key <- paste(
      suppressWarnings(as.character(click$x[1])),
      suppressWarnings(as.character(click$curveNumber[1])),
      suppressWarnings(as.character(click$pointNumber[1])),
      sep = "|"
    )
    if (identical(key, isolate(rv$last_qc_chrom_click_key))) return()
    rv$last_qc_chrom_click_key <- key
    x <- suppressWarnings(as.numeric(click$x[1]))
    if (!is.finite(x)) return()
    pos <- as.integer(round(x))
    df <- isolate(all_current_peak_flags())
    if (!nrow(df)) return()
    if (!(pos %in% df$Position)) {
      # Prefer the nearest active flag within +/-1 base of the click.
      active <- df[df$Review_status == "Active", , drop = FALSE]
      if (!nrow(active)) return()
      dists <- abs(as.integer(active$Position) - pos)
      if (!length(dists) || min(dists) > 1L) return()
      pos <- as.integer(active$Position[which.min(dists)])
    }
    if (isTRUE(isolate(rv$peak_review_open)) &&
        !is.null(isolate(rv$context_peak_flag)) &&
        identical(as.integer(isolate(rv$context_peak_flag$Position[1])), pos)) {
      return()
    }
    isolate(open_peak_review_at(pos, reopen_shell = TRUE))
  })

  show_curation_confirmation <- function(type, position, value = NULL, advance = FALSE) {
    r <- ensure_curation_state(selected_result())
    pos <- as.integer(position)
    flag_row <- rv$context_peak_flag
    evidence <- flag_evidence_text(flag_row)
    # Confirmation replaces the guided shell; remember to rebuild it after.
    rv$peak_review_shell_open <- FALSE
    if (type == "base") {
      calls <- curated_raw_calls(r); before <- if (pos >= 1 && pos <= length(calls)) calls[pos] else ""
      choice <- if (!is.null(flag_row) && nrow(flag_row)) peak_review_base_choices(flag_row) else {
        list(choices = pitax_iupac_confirmation_choices(), selected = "N", call = before)
      }
      suggested <- toupper(as.character(value))
      if (!nzchar(suggested) || !(suggested %in% pitax_iupac_call_codes())) suggested <- if (choice$call %in% pitax_iupac_call_codes()) choice$call else "N"
      title <- "Confirm base edit"
      body <- tagList(
        h4(paste0("Position ", pos, " | current call ", before)),
        p(evidence),
        selectInput(
          "confirm_base_choice",
          "Confirm the manually chosen base / IUPAC ambiguity",
          choices = pitax_iupac_confirmation_choices(),
          selected = suggested
        ),
        div(class = "status-note", "IUPAC M means A/C and V means A/C/G; these are manual ambiguity annotations, not confident base calls. When evidence is unresolved, N remains the conservative choice. Original AB1 data are preserved."))
    } else {
      st <- as.integer(r$summary$trim_start[1]); en <- as.integer(r$summary$trim_end[1])
      side <- as.character(value)
      new_len <- if (side == "left") en - pos else pos - st
      title <- "Confirm manual trimming"
      body <- tagList(
        h4(if (side == "left") paste0("Remove positions ", st, "-", pos) else paste0("Remove positions ", pos, "-", en)),
        p(paste0("Current length: ", en - st + 1L, " bp | New length: ", max(0, new_len), " bp")),
        p(evidence),
        div(class = "status-note", "The automatic trimming boundaries remain stored separately. This manual boundary change is reversible and logged."))
    }
    rv$peak_review_advance <- isTRUE(advance)
    rv$pending_curation <- list(type = type, position = pos, value = value, evidence = evidence, advance = isTRUE(advance))
    showModal(modalDialog(
      title = title, body,
      footer = tagList(
        actionButton("cancel_curation_action", "Cancel"),
        actionButton("confirm_curation_action", "Confirm change", class = "btn-danger")
      ),
      easyClose = FALSE
    ))
  }

  observeEvent(input$cancel_curation_action, {
    pnd <- rv$pending_curation
    rv$pending_curation <- NULL
    rv$peak_review_advance <- FALSE
    if (isTRUE(rv$peak_review_open) && !is.null(rv$context_peak_flag)) {
      # Re-open the guided shell on the same position after cancel.
      show_peak_curation_menu(rv$context_peak_flag)
    } else {
      removeModal()
    }
    invisible(pnd)
  }, ignoreInit = TRUE)

  observeEvent(input$peak_review_continue, {
    req(rv$context_peak_flag, input$inspect_sample)
    r <- ensure_curation_state(selected_result())
    pos <- as.integer(rv$context_peak_flag$Position[1])
    snap <- curation_review_snapshot(r, pos)
    row <- data.frame(Action = "Mark reviewed / keep call", Position = pos,
                      Before = as.character(rv$context_peak_flag$Call[1]), After = as.character(rv$context_peak_flag$Call[1]),
                      Method = "Manual review", Evidence = flag_evidence_text(rv$context_peak_flag), Details = "No sequence change", stringsAsFactors = FALSE)
    r2 <- curation_commit(r, snap, row, selected_processing_settings(), paste0("Reviewed position ", pos))
    commit_curated_result(input$inspect_sample, r2, paste0("Reviewed position ", pos))
    advance_peak_review_after(pos)
  }, ignoreInit = TRUE)

  observeEvent(input$peak_review_change, {
    req(rv$context_peak_flag, input$manual_base_choice)
    choice <- as.character(input$manual_base_choice)[1]
    if (!choice %in% pitax_iupac_call_codes()) {
      showNotification("Select a valid base or use Apply ambiguity for IUPAC codes.", type = "warning")
      return()
    }
    show_curation_confirmation("base", rv$context_peak_flag$Position[1], choice, advance = TRUE)
  }, ignoreInit = TRUE)

  observeEvent(input$peak_review_apply_iupac, {
    req(rv$context_peak_flag)
    choice <- toupper(as.character(input$manual_iupac_choice)[1])
    if (!length(choice) || is.na(choice) || !choice %in% unname(pitax_iupac_ambiguity_choices())) {
      showNotification("Choose a specific IUPAC ambiguity code, e.g. M=A/C or V=A/C/G.", type = "warning")
      return()
    }
    show_curation_confirmation("base", rv$context_peak_flag$Position[1], choice, advance = TRUE)
  }, ignoreInit = TRUE)

  observeEvent(input$peak_review_flag, {
    req(rv$context_peak_flag)
    pos <- as.integer(rv$context_peak_flag$Position[1])
    rv$peak_review_deferred <- sort(unique(c(as.integer(rv$peak_review_deferred), pos)))
    showNotification(paste0("Position ", pos, " kept flagged; continuing."), type = "message", duration = 3)
    advance_peak_review_after(pos)
  }, ignoreInit = TRUE)

  # Legacy aliases kept for any residual UI bindings during hot reload.
  observeEvent(input$context_change_base_preview, {
    req(rv$context_peak_flag, input$manual_base_choice)
    show_curation_confirmation("base", rv$context_peak_flag$Position[1], input$manual_base_choice, advance = isTRUE(rv$peak_review_open))
  }, ignoreInit = TRUE)

  observeEvent(input$context_iupac_preview, {
    req(rv$context_peak_flag)
    call <- as.character(rv$context_peak_flag$Call[1])
    comp <- strsplit(as.character(rv$context_peak_flag$Competing_channel[1]), "/", fixed = TRUE)[[1]][1]
    code <- iupac_for_pair(call, comp)
    if (is.na(code)) { showNotification("No two-base IUPAC ambiguity code is available for this pair.", type = "warning"); return() }
    show_curation_confirmation("base", rv$context_peak_flag$Position[1], code, advance = isTRUE(rv$peak_review_open))
  }, ignoreInit = TRUE)

  observeEvent(input$context_trim_left, {
    req(rv$context_peak_flag)
    show_curation_confirmation("trim", rv$context_peak_flag$Position[1], "left", advance = FALSE)
  }, ignoreInit = TRUE)

  observeEvent(input$context_trim_right, {
    req(rv$context_peak_flag)
    show_curation_confirmation("trim", rv$context_peak_flag$Position[1], "right", advance = FALSE)
  }, ignoreInit = TRUE)

  observeEvent(input$context_mark_reviewed, {
    req(rv$context_peak_flag, input$inspect_sample)
    r <- ensure_curation_state(selected_result())
    pos <- as.integer(rv$context_peak_flag$Position[1])
    snap <- curation_review_snapshot(r, pos)
    row <- data.frame(Action = "Mark reviewed / keep call", Position = pos,
                      Before = as.character(rv$context_peak_flag$Call[1]), After = as.character(rv$context_peak_flag$Call[1]),
                      Method = "Manual review", Evidence = flag_evidence_text(rv$context_peak_flag), Details = "No sequence change", stringsAsFactors = FALSE)
    r2 <- curation_commit(r, snap, row, selected_processing_settings(), paste0("Reviewed position ", pos))
    commit_curated_result(input$inspect_sample, r2, paste0("Reviewed position ", pos))
    if (isTRUE(rv$peak_review_open)) advance_peak_review_after(pos) else removeModal()
  }, ignoreInit = TRUE)

  observeEvent(input$confirm_curation_action, {
    req(rv$pending_curation, input$inspect_sample)
    pnd <- rv$pending_curation
    r <- ensure_curation_state(selected_result())
    pos <- as.integer(pnd$position)
    calls <- curated_raw_calls(r)
    before_call <- if (pos >= 1 && pos <= length(calls)) calls[pos] else ""
    should_advance <- isTRUE(pnd$advance) || isTRUE(rv$peak_review_advance)
    if (identical(pnd$type, "base")) {
      # Prefer the explicit choice from the confirmation radios.
      chosen <- if (!is.null(input$confirm_base_choice) && nzchar(as.character(input$confirm_base_choice)[1])) {
        as.character(input$confirm_base_choice)[1]
      } else {
        pnd$value
      }
      new_base <- toupper(as.character(chosen))
      if (length(new_base) != 1L || is.na(new_base) || !new_base %in% pitax_iupac_call_codes()) {
        showNotification("Invalid base or IUPAC ambiguity code. No change was made.", type = "error")
        return()
      }
      if (identical(new_base, before_call)) {
        snap <- curation_review_snapshot(r, pos)
        row <- data.frame(Action = "Mark reviewed / keep call", Position = pos, Before = before_call, After = before_call,
                          Method = "Manual review", Evidence = pnd$evidence, Details = "Selected base equals current call; no sequence change", stringsAsFactors = FALSE)
        label <- paste0("Reviewed position ", pos)
        r2 <- curation_commit(r, snap, row, selected_processing_settings(), label)
        commit_curated_result(input$inspect_sample, r2, label)
        rv$pending_curation <- NULL
        rv$peak_review_advance <- FALSE
        showNotification(paste0(label, "."), type = "message")
        if (should_advance) advance_peak_review_after(pos) else { rv$peak_review_open <- FALSE; removeModal() }
        return()
      }
      snap <- curation_set_base_snapshot(r, pos, new_base)
      if (is.null(snap)) { showNotification("Could not apply the requested base edit.", type = "error"); return() }
      method <- if (new_base %in% unname(pitax_iupac_ambiguity_choices())) "Manual IUPAC ambiguity" else "Manual base correction"
      row <- data.frame(Action = "Base edit", Position = pos, Before = before_call, After = new_base,
                        Method = method, Evidence = pnd$evidence, Details = "Confirmed by user", stringsAsFactors = FALSE)
      label <- paste0("Base edit at ", pos, ": ", before_call, "->", new_base)
    } else {
      side <- as.character(pnd$value)
      st <- as.integer(r$summary$trim_start[1]); en <- as.integer(r$summary$trim_end[1])
      snap <- curation_trim_snapshot(r, pos, side)
      if (is.null(snap)) { showNotification("The requested trimming boundary is not valid.", type = "error"); return() }
      row <- data.frame(Action = if (side == "left") "Manual trim left" else "Manual trim right", Position = pos,
                        Before = paste0(st, "-", en), After = paste0(snap$trim_start, "-", snap$trim_end),
                        Method = "Manual chromatogram curation", Evidence = pnd$evidence,
                        Details = "Flagged position excluded from retained sequence", stringsAsFactors = FALSE)
      label <- paste0(if (side == "left") "Trim left through " else "Trim right from ", pos)
      should_advance <- FALSE
    }
    r2 <- curation_commit(r, snap, row, selected_processing_settings(), label)
    if (identical(pnd$type, "base") && exists("pitax_resync_site_review_states", mode = "function")) {
      r2 <- pitax_resync_site_review_states(r2)
    }
    commit_curated_result(input$inspect_sample, r2, label)
    rv$pending_curation <- NULL
    rv$peak_review_advance <- FALSE
    showNotification(paste0(label, "."), type = "message")
    if (should_advance) {
      advance_peak_review_after(pos)
    } else {
      rv$peak_review_open <- FALSE
      removeModal()
    }
  }, ignoreInit = TRUE)

  observeEvent(input$auto_correct_settings, {
    p <- ambiguous_peak_params_from_settings(selected_processing_settings())
    showModal(modalDialog(
      title = "Auto-correction criteria",
      div(class = "compact-help-note",
          span(icon("info-circle"), " These values control only automatic correction proposals. Flags and manual curation remain available even when a position does not meet these criteria.")),
      fluidRow(
        column(6,
          numericInput("auto_cfg_alt_called", "Alternative / current signal >=", value = p$auto_min_alt_to_called, min = 1.01, max = 10, step = 0.05),
          numericInput("auto_cfg_alt_third", "Alternative / third channel >=", value = p$auto_min_alt_to_third, min = 1.01, max = 10, step = 0.05)
        ),
        column(6,
          numericInput("auto_cfg_peak_offset", "Maximum peak offset (trace samples)", value = p$auto_max_peak_offset, min = 0, max = 10, step = 1),
          numericInput("auto_cfg_relative_signal", "Alternative signal / retained median >=", value = p$auto_min_relative_signal, min = 0.05, max = 3, step = 0.05)
        )
      ),
      footer = tagList(
        actionButton("reset_auto_correct_criteria", "Reset defaults", icon = icon("refresh")),
        modalButton("Cancel"),
        actionButton("apply_auto_correct_criteria", "Apply criteria", class = "btn-primary")
      ),
      size = "m", easyClose = TRUE
    ))
  }, ignoreInit = TRUE)

  observeEvent(input$reset_auto_correct_criteria, {
    d <- ambiguous_peak_defaults()
    updateNumericInput(session, "auto_cfg_alt_called", value = d$auto_min_alt_to_called)
    updateNumericInput(session, "auto_cfg_alt_third", value = d$auto_min_alt_to_third)
    updateNumericInput(session, "auto_cfg_peak_offset", value = d$auto_max_peak_offset)
    updateNumericInput(session, "auto_cfg_relative_signal", value = d$auto_min_relative_signal)
  }, ignoreInit = TRUE)

  observeEvent(input$apply_auto_correct_criteria, {
    vals <- c(
      alt_called = suppressWarnings(as.numeric(input$auto_cfg_alt_called)),
      alt_third = suppressWarnings(as.numeric(input$auto_cfg_alt_third)),
      peak_offset = suppressWarnings(as.numeric(input$auto_cfg_peak_offset)),
      relative_signal = suppressWarnings(as.numeric(input$auto_cfg_relative_signal))
    )
    if (any(!is.finite(vals)) || vals[["alt_called"]] <= 1 || vals[["alt_third"]] <= 1 ||
        vals[["peak_offset"]] < 0 || vals[["peak_offset"]] > 10 ||
        vals[["relative_signal"]] <= 0 || vals[["relative_signal"]] > 3) {
      showNotification("Check the auto-correction criteria values.", type = "error")
      return()
    }
    settings <- rv$settings
    settings$auto_correct_min_alt_to_called <- vals[["alt_called"]]
    settings$auto_correct_min_alt_to_third <- vals[["alt_third"]]
    settings$auto_correct_max_peak_offset <- as.integer(round(vals[["peak_offset"]]))
    settings$auto_correct_min_relative_signal <- vals[["relative_signal"]]
    rv$settings <- settings
    for (nm in names(rv$results)) {
      if (!is.list(rv$results[[nm]]$processing_settings)) rv$results[[nm]]$processing_settings <- settings
      rv$results[[nm]]$processing_settings$auto_correct_min_alt_to_called <- vals[["alt_called"]]
      rv$results[[nm]]$processing_settings$auto_correct_min_alt_to_third <- vals[["alt_third"]]
      rv$results[[nm]]$processing_settings$auto_correct_max_peak_offset <- as.integer(round(vals[["peak_offset"]]))
      rv$results[[nm]]$processing_settings$auto_correct_min_relative_signal <- vals[["relative_signal"]]
    }
    rv$auto_correct_preview_df <- data.frame()
    removeModal()
    showNotification("Auto-correction criteria updated.", type = "message")
  }, ignoreInit = TRUE)

  observeEvent(input$auto_correct_preview, {
    req(input$inspect_sample)
    r <- ensure_curation_state(selected_result())
    df <- high_confidence_autocorrections(r, selected_processing_settings())
    if (nrow(df) && length(r$curation$reviewed_positions)) df <- df[!df$Position %in% r$curation$reviewed_positions, , drop = FALSE]
    if (!nrow(df)) {
      showNotification("No positions meet the current auto-correction criteria. Use Criteria to adjust the thresholds.", type = "message")
      return()
    }
    df$Proposed_base <- df$Competing_channel
    rv$auto_correct_preview_df <- df
    showModal(modalDialog(
      title = "Preview high-confidence base corrections",
      p(paste0(nrow(df), " position(s) meet all conservative auto-correction criteria. Nothing changes until you confirm.")),
      tableOutput("auto_correct_preview_table"),
      footer = tagList(modalButton("Cancel"), actionButton("confirm_auto_correct", paste0("Apply ", nrow(df), " correction(s)"), class = "btn-danger")),
      size = "l", easyClose = FALSE
    ))
  }, ignoreInit = TRUE)

  output$auto_correct_preview_table <- renderTable({
    df <- rv$auto_correct_preview_df
    if (!is.data.frame(df) || !nrow(df)) return(NULL)
    out <- df[, c("Position","Call","Proposed_base","Alternative_to_called_ratio","Alternative_to_third_ratio","Competitor_peak_offset","Competitor_signal"), drop = FALSE]
    names(out) <- c("Position","Current","Proposed","Alternative / current","Alternative / third","Peak offset","Signal")
    out
  }, striped = TRUE, bordered = TRUE, spacing = "xs")

  observeEvent(input$confirm_auto_correct, {
    req(input$inspect_sample)
    df <- rv$auto_correct_preview_df
    if (!is.data.frame(df) || !nrow(df)) return()
    r <- ensure_curation_state(selected_result())
    temp <- r
    rows <- list()
    for (i in seq_len(nrow(df))) {
      pos <- as.integer(df$Position[i]); new_base <- as.character(df$Proposed_base[i])
      calls <- curated_raw_calls(temp); before <- calls[pos]
      snap_i <- curation_set_base_snapshot(temp, pos, new_base)
      if (is.null(snap_i)) next
      temp <- curation_restore_snapshot(temp, snap_i, selected_processing_settings())
      ev <- paste0("alternative/current=", df$Alternative_to_called_ratio[i],
                   "; alternative/third=", df$Alternative_to_third_ratio[i],
                   "; peak offset=", df$Competitor_peak_offset[i],
                   "; alternative signal=", df$Competitor_signal[i])
      rows[[length(rows)+1L]] <- data.frame(Action="Base edit", Position=pos, Before=before, After=new_base,
                                            Method="Auto high-confidence correction", Evidence=ev,
                                            Details="Applied after preview and user confirmation", stringsAsFactors=FALSE)
    }
    if (!length(rows)) { removeModal(); showNotification("No valid corrections remained to apply.", type="warning"); return() }
    action_rows <- do.call(rbind, rows)
    final_snap <- curation_snapshot(temp)
    label <- paste0("Auto-corrected ", nrow(action_rows), " high-confidence position(s)")
    r2 <- curation_commit(r, final_snap, action_rows, selected_processing_settings(), label)
    commit_curated_result(input$inspect_sample, r2, label)
    rv$auto_correct_preview_df <- data.frame()
    removeModal()
    showNotification(label, type = "message")
  }, ignoreInit = TRUE)

  observeEvent(input$curation_undo, {
    req(input$inspect_sample)
    ans <- curation_undo(selected_result(), selected_processing_settings())
    if (!isTRUE(ans$changed)) { showNotification("Nothing to undo for this sample.", type = "message"); return() }
    commit_curated_result(input$inspect_sample, ans$result, paste0("Undo: ", ans$label))
    showNotification(paste0("Undid: ", ans$label), type = "message")
  }, ignoreInit = TRUE)

  observeEvent(input$curation_redo, {
    req(input$inspect_sample)
    ans <- curation_redo(selected_result(), selected_processing_settings())
    if (!isTRUE(ans$changed)) { showNotification("Nothing to redo for this sample.", type = "message"); return() }
    commit_curated_result(input$inspect_sample, ans$result, paste0("Redo: ", ans$label))
    showNotification(paste0("Redid: ", ans$label), type = "message")
  }, ignoreInit = TRUE)

  output$curation_history_table <- renderDT({
    r <- ensure_curation_state(selected_result())
    lg <- r$curation$audit_log
    if (!is.data.frame(lg) || !nrow(lg)) return(datatable(data.frame(Message="No manual curation actions for this sample."), rownames=FALSE, options=list(dom="t")))
    datatable(lg, rownames=FALSE, options=list(pageLength=10, scrollX=TRUE, autoWidth=TRUE, order=list(list(0,"desc"))))
  })

  observeEvent(input$curation_history, {
    req(input$inspect_sample)
    showModal(modalDialog(title = paste0("Curation history - ", input$inspect_sample), DTOutput("curation_history_table"), size="l", easyClose=TRUE, footer=modalButton("Close")))
  }, ignoreInit = TRUE)

  observeEvent(input$curation_reset, {
    req(input$inspect_sample)
    r <- ensure_curation_state(selected_result())
    if (!length(r$curation$undo_stack) && !nrow(r$curation$base_edits) && identical(as.integer(r$curation$trim_start), as.integer(r$curation$auto_trim_start)) && identical(as.integer(r$curation$trim_end), as.integer(r$curation$auto_trim_end))) {
      showNotification("This sample is already at the automatic trimming/base-call state.", type="message"); return()
    }
    showModal(modalDialog(
      title="Reset sample to automatic processing?",
      p("This will restore the original automatic trim boundaries and remove all manual base edits/review marks from the active curated sequence. The reset itself is logged and can be undone."),
      footer=tagList(modalButton("Cancel"), actionButton("confirm_curation_reset", "Reset sample", class="btn-danger")), easyClose=FALSE
    ))
  }, ignoreInit = TRUE)

  observeEvent(input$confirm_curation_reset, {
    req(input$inspect_sample)
    r <- ensure_curation_state(selected_result())
    snap <- curation_reset_snapshot(r)
    row <- data.frame(Action="Reset to automatic processing", Position=NA_integer_, Before=paste0(r$summary$trim_start[1], "-", r$summary$trim_end[1]),
                      After=paste0(r$curation$auto_trim_start, "-", r$curation$auto_trim_end), Method="Manual reset", Evidence="",
                      Details="Manual trims, base edits and review marks cleared from active curation state", stringsAsFactors=FALSE)
    r2 <- curation_commit(r, snap, row, selected_processing_settings(), "Reset to automatic processing")
    commit_curated_result(input$inspect_sample, r2, "Reset to automatic processing")
    removeModal(); showNotification("Sample reset to the automatic processing state.", type="message")
  }, ignoreInit = TRUE)

  output$chromatogram_plot <- plotly::renderPlotly({
    # Freeze the expensive full-read WebGL plot while the guided editor is
    # active. Its existing view stays visible and zoomable behind the modal;
    # repaint ONCE when review closes instead of after every position/edit.
    req(!isTRUE(rv$peak_review_open), cancelOutput = TRUE)
    plot_result <- selected_result()
    plot_result$display_name <- qc_display_name(selected_sample_key())
    perf_measure("qc.full_chromatogram_build", {
      make_chromatogram_plotly(
        plot_result, selected_processing_settings(),
        flags = current_peak_flags(),
        show_flags = isTRUE(input$show_peak_flags),
        plotly_source = "qc_chromatogram"
      )
    })
  })

  # On-demand QC signal-metrics plot: session cache per sample. Curation
  # commits mark Outdated but do not redraw; Generate / Refresh rebuilds.
  qc_plot_cache_store <- reactiveVal(list())
  qc_plot_display_token <- reactiveVal(0L)
  qc_plot_empty_png <- local({
    path <- tempfile("pitax_qc_plot_empty_", fileext = ".png")
    grDevices::png(path, width = 1500, height = 900, res = 140)
    on.exit(grDevices::dev.off(), add = TRUE)
    plot.new()
    text(0.5, 0.5, "Click Generate / Refresh QC Plots")
    path
  })

  observeEvent(input$qc_plots_generate, {
    sid <- selected_sample_key()
    r <- selected_result()
    settings <- selected_processing_settings()
    safe_sid <- gsub("[^A-Za-z0-9_-]", "_", as.character(sid)[1])
    path <- tempfile(paste0("pitax_qc_", safe_sid, "_"), fileext = ".png")
    perf_measure("qc.signal_metrics_plot", {
      write_qc_plot_png(r, settings, path)
    })
    store <- isolate(qc_plot_cache_store())
    old <- store[[sid]]
    if (!is.null(old$path) && nzchar(as.character(old$path)[1]) &&
        file.exists(old$path) && !identical(old$path, path)) {
      unlink(old$path)
    }
    store[[sid]] <- list(
      path = path,
      fingerprint = qc_plot_fingerprint(r, settings),
      generated_at = Sys.time()
    )
    qc_plot_cache_store(store)
    qc_plot_display_token(isolate(qc_plot_display_token()) + 1L)
  }, ignoreInit = TRUE)

  output$qc_plot_status <- renderUI({
    qc_plot_display_token()
    sid <- selected_sample_key()
    # React to curation so Outdated appears without redrawing the PNG.
    r <- selected_result()
    settings <- selected_processing_settings()
    store <- isolate(qc_plot_cache_store())
    entry <- store[[sid]]
    if (is.null(entry) || is.null(entry$path) || !isTRUE(file.exists(entry$path))) {
      return(span(class = "qc-plot-status qc-plot-status-missing", "Not generated"))
    }
    current_fp <- qc_plot_fingerprint(r, settings)
    if (!identical(as.character(entry$fingerprint)[1], current_fp)) {
      return(span(class = "qc-plot-status qc-plot-status-outdated", "Outdated"))
    }
    span(class = "qc-plot-status qc-plot-status-current", "Current")
  })

  output$qc_plot <- renderImage({
    # Image depends only on sample selection + explicit Generate token.
    # Avoid reading the curated result object here or curation would force a redraw.
    qc_plot_display_token()
    sid <- selected_sample_key()
    store <- isolate(qc_plot_cache_store())
    entry <- store[[sid]]
    if (is.null(entry) || is.null(entry$path) || !isTRUE(file.exists(entry$path))) {
      return(list(
        src = qc_plot_empty_png,
        contentType = "image/png",
        width = "100%",
        height = 650,
        alt = "QC plot not generated"
      ))
    }
    list(
      src = entry$path,
      contentType = "image/png",
      width = "100%",
      height = 650,
      alt = "QC signal metrics"
    )
  }, deleteFile = FALSE)

  session$onSessionEnded(function() {
    store <- isolate(qc_plot_cache_store())
    for (nm in names(store)) {
      p <- store[[nm]]$path
      if (!is.null(p) && length(p) && file.exists(p)) unlink(p)
    }
    if (file.exists(qc_plot_empty_png)) unlink(qc_plot_empty_png)
  })

