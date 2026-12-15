  # ---------------- QC summary ----------------
  qc_has_uploaded_ab1 <- function() {
    (!is.null(input$ab1_files) && is.data.frame(input$ab1_files) && nrow(input$ab1_files) > 0) ||
      (is.list(rv$results) && length(rv$results) > 0)
  }

  qc_workspace_empty_message <- function() {
    "Trim & QC has nothing to show, make sure there is at least one AB1 file uploaded."
  }

  output$qc_trim_skeleton <- renderUI({
    if (!isTRUE(rv$trimming_active)) return(NULL)
    div(class = "pitax-skeleton-panel",
      div(class = "pitax-skeleton-line"),
      div(class = "pitax-skeleton-line short"),
      div(class = "compact-hint", "Trimming in progress - results will replace this placeholder when the run finishes.")
    )
  })

  output$qc_retrim_panel <- renderUI({
    elig <- pitax_retrim_eligibility(rv$results)
    if (!isTRUE(elig$ok)) return(NULL)
    tags$details(class = "panel-box saved-retrim-card saved-retrim-details",
      tags$summary(class = "saved-retrim-toggle",
        card_title("Re-trim saved project", "Reapply the current trimming algorithm to original base calls and traces already stored in this project. Reuses all saved Assay/Assign metadata and read names; no AB1 re-upload required.", "refresh")
      ),
      div(class = "curation-toolbar",
        radioButtons("saved_retrim_scope", "Which saved reads?",
          choices = c("All saved reads" = "all", "Selected read only" = "selected"),
          selected = "all", inline = TRUE),
        actionButton("open_saved_retrim", "Preview re-trim", icon = icon("refresh"), class = "btn-warning")
      ),
      div(class = "compact-hint",
          sprintf("%d of %d saved read(s) eligible for re-trim.",
                  as.integer(elig$n_eligible), as.integer(elig$n_total))),
      div(class = "compact-hint", "Preview changes and confirm before applying. Existing manual base edits are preserved, but manual trim bounds reset to the new automatic boundaries. Changed analysis sequences require rebuilding; unrelated BLAST results are retained.")
    )
  })

  output$qc_results_workspace <- renderUI({
    if (is.null(rv$summary) || !is.data.frame(rv$summary) || !nrow(rv$summary)) return(NULL)
    div(class = "panel-box stage-table-card",
      card_title("Trimming results", "Run-level summary of automatic trimming for all uploaded chromatograms.", "table"),
      DTOutput("summary_table")
    )
  })

  output$qc_inspection_workspace <- renderUI({
    # Depend on qc_inspect_keys only (not full rv$results) so Quick Review /
    # guided curation does not remount selectize with empty choices.
    keys <- as.character(rv$qc_inspect_keys)
    if (!length(keys)) return(NULL)
    labels <- vapply(keys, function(k) {
      if (exists("qc_display_name", mode = "function")) qc_display_name(k) else k
    }, character(1))
    choices <- stats::setNames(keys, labels)
    current <- isolate(input$inspect_sample)
    selected <- if (!is.null(current) && length(current) == 1L &&
                      as.character(current)[1] %in% keys) {
      as.character(current)[1]
    } else {
      keys[1]
    }
    # Re-assert choices after paint in case selectize initialized empty.
    session$onFlushed(function() {
      if (exists("sync_qc_sample_choices", mode = "function")) {
        try(sync_qc_sample_choices(selected), silent = TRUE)
      }
    }, once = TRUE)
    div(class = "qc-inspection-grid",
      div(class = "panel-box qc-sidebar-card",
        card_title("Sequence inspection", "Select a sample to inspect its current curated sequence, QC metrics and optional primer mapping.", "search"),
        selectInput("inspect_sample", "Sample", choices = choices, selected = selected),
        DTOutput("sequence_metrics"),
        conditionalPanel(
          condition = "input.enable_primer_mapping === true",
          div(class = "subsection-divider"),
          div(class = "subsection-title", "Primer-site mapping", info_tip("Experimental mapping only; it is not used as an automatic trim boundary.")),
          DTOutput("primer_match_table")
        )
      ),
      div(class = "qc-main-stack",
        div(class = "panel-box compact-plot-card",
          card_title("Read overview", "Automatic trim boundaries and optional primer context.", "arrows-h"),
          plotOutput("amplicon_overview", height = "190px"),
          uiOutput("expected_amplicon_note")
        ),
        div(class = "panel-box chromatogram-card",
          card_title("Chromatogram", "X axis = raw called-base position. Base labels show original AB1 calls plus any logged manual edits. N means the basecaller did not resolve that position; a dominant dye trace alone does not justify replacing it. Zoom, pan, or click a flagged position for guided review.", "line-chart"),
          uiOutput("qc_chromatogram_slot")
        )
      )
    )
  })

  output$qc_chromatogram_slot <- renderUI({
    sid <- input$inspect_sample
    if (is.null(sid) || !nzchar(as.character(sid)[1]) ||
        !is.list(rv$results) || !(as.character(sid)[1] %in% names(rv$results))) {
      return(div(class = "pitax-skeleton-panel",
        div(class = "pitax-skeleton-line"),
        div(class = "compact-hint", "Select a sample to load its chromatogram.")
      ))
    }
    plotly::plotlyOutput("chromatogram_plot", height = "540px")
  })

  output$qc_stage1_audit_panel <- renderUI({
    if (!is.list(rv$results) || !length(rv$results)) return(NULL)
    tags$details(class = "panel-box stage1-evidence-card stage1-audit-details",
      tags$summary(class = "stage1-audit-toggle",
        card_title("Stage 1 | AB1 evidence audit", "Observational audit of the established PITAX v2 read model against raw ABIF primary-call coordinates, basecaller quality and canonical A/C/G/T trace evidence. This panel does not alter trimming, curation, BLAST or taxonomy.", "microscope")
      ),
      div(class = "status-note",
          tags$strong("Validation mode only. "),
          "The active trimming/QC path is still the decision path. The current build keeps the same-length PCON-only comparison observational; it does not apply that proposal to the processed sequence, FASTA or BLAST output."),
      div(class = "subsection-title", "Run-level audit"),
      DTOutput("ab1_evidence_run_table"),
      div(class = "blast-action-row",
        actionButton("export_preset_qc_ab1_run", "Export run audit", class = "btn-default", icon = icon("download")),
        actionButton("export_preset_qc_ab1_detail", "Export selected-base audit", class = "btn-default", icon = icon("download"))
      ),
      div(class = "subsection-divider"),
      div(class = "subsection-title", "Selected sample | per-base evidence"),
      uiOutput("ab1_evidence_selected_note"),
      div(class = "subsection-title", "Legacy auto trim vs PCON-only comparison"),
      DTOutput("ab1_trim_comparison_table"),
      DTOutput("ab1_evidence_detail_table")
    )
  })

  output$qc_advanced_tools_workspace <- renderUI({
    if (!is.list(rv$results) || !length(rv$results)) return(NULL)
    tagList(
      tags$details(class = "panel-box peak-review-card",
        tags$summary(
          card_title("Advanced | Ambiguous peak review", "Sample-centric inspection and guided review. Shares the same curation state, audit history and Undo/Redo as Quick Review.", "flag")
        ),
        div(class = "curation-toolbar",
          radioButtons(
            "peak_flag_scope", "Positions",
            choices = c("Trimmed sequence" = "trimmed", "Entire raw read" = "raw"),
            selected = "trimmed", inline = TRUE
          ),
          checkboxInput("show_peak_flags", "Show markers", value = TRUE),
          checkboxInput("show_reviewed_flags", "Show reviewed", value = FALSE),
          div(class = "curation-actions",
            actionButton("peak_review_start", "Review next", icon = icon("play"), class = "btn-primary",
                         title = "Open a guided local review starting at the first active flagged position."),
            actionButton("auto_correct_preview", "Auto-correct high-confidence", icon = icon("magic"), title = "Preview positions that meet the current auto-correction criteria. No base is changed before confirmation."),
            actionButton("auto_correct_settings", "Criteria", icon = icon("cog"), title = "Edit the thresholds used to propose automatic base corrections."),
            actionButton("curation_undo", "Undo", icon = icon("undo"), title = "Undo the most recent curation transaction for this sample."),
            actionButton("curation_redo", "Redo", icon = icon("repeat"), title = "Redo the most recently undone curation transaction."),
            actionButton("curation_history", "History", icon = icon("history"), title = "Open the full per-sample manual curation audit log."),
            actionButton("curation_reset", "Reset to auto", icon = icon("refresh"), title = "Restore automatic trim/base calls as the active curated sequence. The reset is logged and undoable.")
          )
        ),
        uiOutput("ambiguous_peak_summary"),
        div(class = "peak-review-table-scroll", DTOutput("ambiguous_peak_table"))
      ),
      div(class = "panel-box qc-metrics-plot-card",
        card_title("QC signal metrics", "Called-base signal and called-peak / second-peak ratio. Generated on demand for display; QC exports always redraw from current results.", "area-chart"),
        div(class = "curation-toolbar qc-plot-toolbar",
          actionButton(
            "qc_plots_generate",
            "Generate / Refresh QC Plots",
            icon = icon("area-chart"),
            class = "btn-primary",
            title = "Build or refresh the on-screen QC signal metrics plot for the selected sample from current data."
          ),
          uiOutput("qc_plot_status", inline = TRUE)
        ),
        imageOutput("qc_plot", height = "650px")
      ),
      conditionalPanel(
        condition = "input.enable_primer_mapping === true",
        div(class = "panel-box",
          card_title("Experimental primer alignment", "Detailed primer alignment output for manual inspection.", "code"),
          verbatimTextOutput("primer_alignment")
        )
      ),
      div(class = "panel-box sequence-preview-card",
        card_title("Curated sequence", "This exact sequence retains its resolved sample name and is carried forward to export and BLAST.", "file-text"),
        textAreaInput("trimmed_sequence_preview", NULL, value = "", rows = 8, width = "100%")
      ),
      div(class = "panel-box checkpoint checkpoint-modern",
        div(class = "checkpoint-copy",
          card_title("Checkpoint B | Renamed and curated sequences", "Save the resolved naming and QC/curation state before export.", "save")
        ),
        actionButton("export_preset_qc_checkpoint", "Open Export (QC checkpoint)", icon = icon("download"), class = "btn-default")
      )
    )
  })

  output$qc_summary_cards <- renderUI({
    # Only warn when there is truly no AB1 evidence; do not spam after a normal upload.
    if (is.null(rv$summary) || !is.data.frame(rv$summary) || !nrow(rv$summary)) {
      if (!qc_has_uploaded_ab1()) {
        return(pitax_empty_state(
          title = "No trimming results yet",
          detail = qc_workspace_empty_message(),
          action = actionButton("qc_empty_goto_assign", "Go to Assign", icon = icon("arrow-right"), class = "btn-primary"),
          icon_name = "info-circle"
        ))
      }
      return(pitax_empty_state(
        title = "Ready to trim",
        detail = "AB1 files are present. Complete Assign if needed, then Start trimming from Assign. Charts and sample inspection appear after a finished trim run.",
        action = actionButton("qc_empty_goto_assign", "Go to Assign", icon = icon("arrow-right"), class = "btn-primary"),
        icon_name = "play"
      ))
    }
    vals <- c(
      Total=nrow(rv$summary),
      OK=sum(rv$summary$status=="OK",na.rm=TRUE),
      Warnings=sum(rv$summary$status=="SHORT_AFTER_TRIMMING",na.rm=TRUE),
      Failed=sum(rv$summary$status %in% c(
        "FAILED_TRIMMING", "ERROR", "FAIL_COMPLEX_TRACE", "FAIL_QUALITY", "FAIL_LENGTH"
      ), na.rm=TRUE)
    )
    fluidRow(lapply(names(vals), function(nm) column(3, div(class="summary-card", div(class="summary-number",vals[[nm]]), div(class="summary-label",nm)))))
  })

  observeEvent(input$qc_empty_goto_assign, {
    updateTabsetPanel(session, "pipeline_step", selected = "rename")
  }, ignoreInit = TRUE)

  output$summary_table <- renderDT({
    if (is.null(rv$summary) || !is.data.frame(rv$summary) || !nrow(rv$summary)) {
      # Empty copy lives in qc_summary_cards / empty-state UI - avoid sortable Message rows.
      req(FALSE)
    }
    df <- rv$summary[,c("sample_id","target","raw_length","trimmed_length","trim_start","trim_end","collapse_index","reason","median_peak_ratio_trimmed","status")]
    df$sample_id <- vapply(df$sample_id, qc_display_name, character(1))
    names(df) <- c("Sample","Target","Raw length","Trimmed length","Start","End","Collapse","Reason","Median peak ratio","Status")
    datatable(df, rownames=FALSE, filter="top", options=list(pageLength=15,scrollX=TRUE,autoWidth=TRUE))
  })

  selected_sample_key <- reactive({
    # Quiet empty states: never validate() here (that paints red errors on plots).
    # The upload message is shown only on summary cards/tables.
    sid <- input$inspect_sample
    if (is.null(sid) || length(sid) != 1L) req(FALSE)
    sid <- as.character(sid)[1]
    if (!nzchar(sid) || !(sid %in% names(rv$results))) req(FALSE)
    sid
  })

  selected_result <- reactive({
    sid <- selected_sample_key()
    r <- rv$results[[sid]]
    # Stale selection must not invent another sample; require an exact key match.
    if (is.null(r)) req(FALSE)
    r
  })

  selected_processing_settings <- reactive({
    settings <- settings_for_result(selected_result())
    req(is.list(settings))
    settings
  })

  observeEvent(input$inspect_sample, {
    sid <- input$inspect_sample
    if (is.null(sid) || length(sid) != 1L) return()
    sid <- as.character(sid)[1]
    if (!nzchar(sid) || !(sid %in% names(rv$results))) return()
    r <- rv$results[[sid]]
    if (is.null(r)) return()
    updateTextAreaInput(session, "trimmed_sequence_preview", value = r$seq)
  }, ignoreInit = TRUE)

  output$sequence_metrics <- renderDT({
    datatable(make_sequence_preview(selected_result()), rownames = FALSE, options = list(dom = "t"))
  })
