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

  output$qc_retrim_eligibility_note <- renderUI({
    elig <- pitax_retrim_eligibility(rv$results)
    if (isTRUE(elig$ok) && !length(elig$problems)) return(NULL)
    if (!length(rv$results) && !isTRUE(elig$ok)) {
      return(div(class = "stage-action-blocked-reason", style = "margin-top:8px;", elig$reason))
    }
    if (!isTRUE(elig$ok) || length(elig$problems)) {
      return(div(class = "stage-action-blocked-reason", style = "margin-top:8px;", elig$reason))
    }
    NULL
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
      return(NULL)
    }
    vals <- c(
      Total=nrow(rv$summary),
      OK=sum(rv$summary$status=="OK",na.rm=TRUE),
      Warnings=sum(rv$summary$status=="SHORT_AFTER_TRIMMING",na.rm=TRUE),
      Failed=sum(rv$summary$status %in% c("FAILED_TRIMMING","ERROR"),na.rm=TRUE)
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
