# ============================================================
# Shared export dialog + retained analysis-record helpers
# ============================================================

  # Analysis-record helpers remain available to BLAST/taxonomy screens.
  read_export_records <- reactive({
    req(rv$results, rv$rename)
    records <- list()
    for (original_name in names(rv$results)) {
      r <- rv$results[[original_name]]
      idx <- match(original_name, rv$rename$Original_name)
      r$final_name <- if (!is.na(idx)) rv$rename$New_name[idx] else original_name
      records[[original_name]] <- r
    }
    records
  })
  read_export_summary_df <- reactive({
    req(rv$summary, rv$rename)
    df <- rv$summary
    df$final_name <- rv$rename$New_name[match(df$sample_id, rv$rename$Original_name)]
    df
  })
  export_records <- reactive({
    req(is.null(stage3_consensus_gate_error(rv$consensus_set, rv$results)))
    stage3_analysis_records(rv$consensus_set)
  })
  export_summary_df <- reactive({
    req(is.null(stage3_consensus_gate_error(rv$consensus_set, rv$results)))
    stage3_analysis_summary(rv$consensus_set)
  })

  project_export_stem <- function() {
    if (is.list(rv$architecture) && is.data.frame(rv$architecture$loci) && "Locus" %in% names(rv$architecture$loci)) {
      locus_names <- unique(trimws(as.character(rv$architecture$loci$Locus)))
      locus_names <- locus_names[nzchar(locus_names)]
      if (length(locus_names) > 1L) return("PITAX_multi_locus")
      if (length(locus_names) == 1L) return(clean_fasta_name(locus_names))
    }
    if (!is.null(rv$settings)) return(clean_fasta_name(stage2_scalar_text(rv$settings$target, "PITAX_project")))
    "PITAX_project"
  }

  observeEvent(input$to_export, {
    e <- stage3_consensus_gate_error(rv$consensus_set, rv$results)
    if (!is.null(e)) {
      showNotification(e, type = "error", duration = 10)
      return()
    }
    workflow_mark_unlocked(also_export = TRUE)
    open_shared_export_dialog("export", pitax_export_component_ids(), "project")
  })

  output$export_summary <- renderUI({
    if (is.null(rv$summary) || is.null(rv$settings)) {
      return(div(class = "compact-hint", "Open Export from any stage. Available components depend on project progress."))
    }
    gate <- tryCatch(stage3_consensus_gate_error(rv$consensus_set, rv$results), error = function(e) conditionMessage(e))
    if (!is.null(gate)) {
      return(tagList(
        p("Analysis sequences are not ready for a full results package."),
        p(gate),
        actionButton("open_export_from_stage", "Open shared Export", icon = icon("download"), class = "btn-primary")
      ))
    }
    consensus_summary <- rv$consensus_set$summary
    loci <- unique(as.character(consensus_summary$Locus))
    architecture_summary <- stage2_architecture_summary(rv$architecture)
    tagList(
      p(strong("Gene / locus: "), paste(loci, collapse = ", ")),
      p(strong("Source architecture: "), paste0(architecture_summary$Isolates, " isolate(s), ", architecture_summary$Reads, " read(s)")),
      p(strong("Source reads processed: "), nrow(rv$summary)),
      p(strong("Isolate-level sequences: "), sum(consensus_summary$Length > 0, na.rm = TRUE)),
      actionButton("export_preset_export_package_summary", "Open shared Export package builder", icon = icon("download"), class = "btn-primary")
    )
  })

  export_dialog_state <- reactiveValues(
    snap = NULL,
    plan = NULL,
    stage_id = "export",
    last_result_message = "",
    prepared_zip = NULL,
    prepared_name = NULL
  )

  pitax_collect_export_selection_from_input <- function(stage_id) {
    scope <- if (!is.null(input$export_scope_mode)) as.character(input$export_scope_mode)[1] else {
      if (identical(stage_id, "export")) "project" else "stage"
    }
    ids <- character()
    for (cid in pitax_export_component_ids()) {
      val <- input[[paste0("export_comp_", cid)]]
      if (isTRUE(val)) ids <- c(ids, cid)
    }
    if (!length(ids)) ids <- pitax_export_default_component_ids(stage_id, scope)
    sel <- pitax_export_default_selection(
      stage_id = stage_id,
      scope = scope,
      sample_mode = if (!is.null(input$export_sample_mode)) as.character(input$export_sample_mode)[1] else "all",
      selected_samples = if (!is.null(input$export_selected_samples)) as.character(input$export_selected_samples) else character(),
      isolates = if (!is.null(input$export_filter_isolates)) as.character(input$export_filter_isolates) else character(),
      loci = if (!is.null(input$export_filter_loci)) as.character(input$export_filter_loci) else character(),
      assays = if (!is.null(input$export_filter_assays)) as.character(input$export_filter_assays) else character()
    )
    sel$component_ids <- ids
    sel$excel_layout <- if (!is.null(input$export_excel_layout)) as.character(input$export_excel_layout)[1] else "sheet_per_component"
    sel$sequence_layout <- if (!is.null(input$export_sequence_layout)) as.character(input$export_sequence_layout)[1] else "per_record"
    sel$sequence_header <- if (!is.null(input$export_sequence_header)) as.character(input$export_sequence_header)[1] else "short"
    sel$header_config <- header_builder_config()
    sel$include_plots <- if (is.null(input$export_include_plots)) TRUE else isTRUE(input$export_include_plots)
    sel
  }

  open_shared_export_dialog <- function(stage_id = NULL, preset_components = NULL, scope = NULL) {
    if (is.null(stage_id) || !nzchar(as.character(stage_id)[1])) {
      stage_id <- if (!is.null(input$pipeline_step)) as.character(input$pipeline_step)[1] else "export"
    }
    stage_id <- as.character(stage_id)[1]
    if (identical(stage_id, "help")) stage_id <- "export"
    # Previous prepared ZIPs must not be offered for a newly opened dialog.
    old_prepared <- export_dialog_state$prepared_zip
    export_dialog_state$prepared_zip <- NULL
    export_dialog_state$prepared_name <- NULL
    export_dialog_state$last_result_message <- ""
    if (!is.null(old_prepared) && file.exists(old_prepared)) unlink(old_prepared)
    snap <- pitax_export_snapshot_from_rv(rv, input, source_stage = stage_id)
    scope_mode <- if (!is.null(scope)) scope else if (identical(stage_id, "export")) "project" else "stage"
    sel <- pitax_export_default_selection(stage_id, scope_mode)
    if (!is.null(preset_components) && length(preset_components)) {
      sel$component_ids <- unique(as.character(preset_components))
      if (!is.null(scope)) sel$scope <- scope
    }
    plan <- pitax_export_build_plan(snap, sel)
    export_dialog_state$snap <- snap
    export_dialog_state$plan <- plan
    export_header_state$config <- pitax_header_coerce_config(rv$fasta_header_config)
    export_dialog_state$stage_id <- stage_id

    asg <- snap$read_assignments
    sample_choices <- if (is.data.frame(asg) && nrow(asg)) as.character(asg$Source_ID) else names(snap$results)
    isolate_choices <- if (is.data.frame(asg) && nrow(asg)) unique(as.character(asg$Isolate)) else character()
    locus_choices <- if (is.data.frame(asg) && nrow(asg)) unique(as.character(asg$Locus)) else character()
    assay_choices <- if (is.data.frame(asg) && nrow(asg) && "Assay_ID" %in% names(asg)) unique(as.character(asg$Assay_ID)) else character()
    isolate_choices <- isolate_choices[nzchar(isolate_choices)]
    locus_choices <- locus_choices[nzchar(locus_choices)]
    assay_choices <- assay_choices[nzchar(assay_choices)]

    showModal(pitax_export_dialog_ui(
      stage_id = stage_id,
      availability = plan$availability,
      default_ids = sel$component_ids,
      preview = plan$preview,
      file_plan = plan$files,
      warnings = plan$warnings,
      sample_choices = sample_choices,
      isolate_choices = isolate_choices,
      locus_choices = locus_choices,
      assay_choices = assay_choices,
      current_sample = snap$current_sample,
      header_config = export_header_state$config
    ))
    # Push structured builder state after the modal mounts so the JS UI matches
    # the authoritative project configuration (never a stale previous draft).
    header_builder_push_ui(export_header_state$config)
  }

  observeEvent(input$export_select_fasta_only, {
    availability <- export_dialog_state$plan$availability
    selected <- character()
    for (id in names(availability)) {
      component <- pitax_export_get_component(id)
      use <- !is.null(component) && identical(component$kind, "sequence") &&
        availability[[id]]$status %in% pitax_export_selectable_statuses()
      updateCheckboxInput(session, paste0("export_comp_", id), value = isTRUE(use))
      if (isTRUE(use)) selected <- c(selected, id)
    }
    if (length(selected)) {
      showNotification(paste0("Selected ", length(selected),
                              " available FASTA sequence component(s). Other exports disabled."),
                       type = "message", duration = 6)
    } else {
      showNotification("No FASTA sequence components are available for this selection.",
                       type = "warning", duration = 8)
    }
  }, ignoreInit = TRUE)

  observeEvent(input$open_export_output, {
    open_shared_export_dialog(if (!is.null(input$pipeline_step)) as.character(input$pipeline_step)[1] else "export")
  }, ignoreInit = TRUE)

  observeEvent(input$open_export_from_stage, {
    open_shared_export_dialog(if (!is.null(input$pipeline_step)) as.character(input$pipeline_step)[1] else "export")
  }, ignoreInit = TRUE)

  observeEvent(input$export_preset_assign_checkpoint, {
    open_shared_export_dialog("rename", c("assign_identity_table", "assign_rename_map", "assign_architecture"), "stage")
  }, ignoreInit = TRUE)
  observeEvent(input$export_preset_qc_checkpoint, {
    open_shared_export_dialog("qc", c(
      "qc_summary", "qc_peak_flags", "qc_active_curation", "qc_trimmed_sequences",
      "qc_metrics_plots", "assign_identity_table", "assign_rename_map"
    ), "stage")
  }, ignoreInit = TRUE)
  observeEvent(input$export_preset_qc_ab1_run, {
    open_shared_export_dialog("qc", "qc_ab1_run_evidence", "stage")
  }, ignoreInit = TRUE)
  observeEvent(input$export_preset_qc_ab1_detail, {
    open_shared_export_dialog("qc", "qc_ab1_base_evidence", "stage")
  }, ignoreInit = TRUE)
  observeEvent(input$export_preset_consensus, {
    open_shared_export_dialog("consensus", c(
      "consensus_summary", "consensus_analysis_sequences", "consensus_column_evidence",
      "consensus_pairwise_alignments", "consensus_conflicts", "consensus_active_curation"
    ), "stage")
  }, ignoreInit = TRUE)
  observeEvent(input$export_preset_consensus_fasta, {
    open_shared_export_dialog("consensus", "consensus_analysis_sequences", "stage")
  }, ignoreInit = TRUE)
  observeEvent(input$export_preset_export_package, {
    open_shared_export_dialog("export", pitax_export_component_ids(), "project")
  }, ignoreInit = TRUE)
  observeEvent(input$export_preset_export_package_summary, {
    open_shared_export_dialog("export", pitax_export_component_ids(), "project")
  }, ignoreInit = TRUE)
  observeEvent(input$export_preset_blast_jobs, {
    open_shared_export_dialog("blast", c("blast_jobs", "blast_hits"), "stage")
  }, ignoreInit = TRUE)
  observeEvent(input$export_preset_blast_selected, {
    open_shared_export_dialog("blast", "blast_query_sequences", "stage")
  }, ignoreInit = TRUE)
  observeEvent(input$export_preset_taxonomy, {
    open_shared_export_dialog("taxonomy", c(
      "taxonomy_team_summary", "taxonomy_summary", "taxonomy_hits", "taxonomy_species_evidence"
    ), "stage")
  }, ignoreInit = TRUE)
  observeEvent(input$export_preset_pitriot_import, {
    # Tables only: flat PITRIOT sheet plus the four native sheets documented by
    # PITRIOT import kind=pitax. No plots/FASTA/raw, to stay under the 4MB upload cap.
    open_shared_export_dialog("taxonomy", c(
      "taxonomy_pitriot_identifications",
      "consensus_summary",
      "taxonomy_summary",
      "taxonomy_hits",
      "assign_identity_table"
    ), "stage")
  }, ignoreInit = TRUE)
  observeEvent(input$export_preset_analysis_fasta_tile, {
    open_shared_export_dialog("export", "consensus_analysis_sequences", "project")
  }, ignoreInit = TRUE)
  observeEvent(input$export_preset_taxonomy_checkpoint, {
    open_shared_export_dialog("taxonomy", c(
      "taxonomy_team_summary", "taxonomy_summary", "taxonomy_hits", "taxonomy_species_evidence", "taxonomy_score_plot"
    ), "stage")
  }, ignoreInit = TRUE)
  observeEvent(input$export_preset_multilocus, {
    open_shared_export_dialog("multilocus", c(
      "multilocus_profiles", "multilocus_evidence", "multilocus_sources", "multilocus_sequences"
    ), "stage")
  }, ignoreInit = TRUE)

  # Prepare the whole package as an ordinary Shiny action so invalid metadata
  # is reported in the modal rather than as a bare HTTP 500 download response.
  output$export_download_status <- renderText({
    export_dialog_state$last_result_message %||% ""
  })

  output$export_prepared_download_ui <- renderUI({
    pitax_export_prepared_download_button(export_dialog_state$prepared_zip)
  })

  observeEvent(input$export_prepare_download, {
    # Preparing a new package invalidates any previous download link.
    previous <- export_dialog_state$prepared_zip
    export_dialog_state$prepared_zip <- NULL
    export_dialog_state$prepared_name <- NULL
    if (!is.null(previous) && file.exists(previous)) unlink(previous)
    export_dialog_state$last_result_message <- "Preparing export..."
    # Capture a fresh snapshot at Prepare so QC PNGs and package contents
    # reflect live project state, independent of any on-screen plot cache.
    stage_id <- export_dialog_state$stage_id
    if (is.null(stage_id) || !nzchar(as.character(stage_id)[1])) {
      stage_id <- if (!is.null(input$pipeline_step)) as.character(input$pipeline_step)[1] else "export"
    }
    snap <- pitax_export_snapshot_from_rv(rv, input, source_stage = as.character(stage_id)[1])
    export_dialog_state$snap <- snap
    if (is.null(snap)) {
      export_dialog_state$last_result_message <- "Export snapshot is missing. Re-open Export."
      showNotification(export_dialog_state$last_result_message, type = "error", duration = 12)
      return()
    }

    prepared <- tempfile("pitax_prepared_export_", fileext = ".zip")
    phase <- "selection"
    on.exit(removeNotification(id = "export_progress"), add = TRUE)
    showNotification("Preparing export: collecting selection...", id = "export_progress",
                     type = "message", duration = NULL, closeButton = FALSE)
    result <- tryCatch({
      withProgress(message = "Preparing export ZIP", value = 0, {
        sel <- pitax_collect_export_selection_from_input(export_dialog_state$stage_id)
        setProgress(value = 0.15, detail = "Selection collected")
        showNotification("Preparing export: building plan...", id = "export_progress",
                         type = "message", duration = NULL, closeButton = FALSE)
        phase <- "building export plan"
        plan <- pitax_export_build_plan(snap, sel)
        n_comp <- length(plan$included_components)
        setProgress(value = 0.35, detail = paste0("Plan ready (", n_comp, " component(s))"))
        showNotification(
          paste0("Preparing export: writing ", n_comp, " component(s)..."),
          id = "export_progress", type = "message", duration = NULL, closeButton = FALSE
        )
        if (identical(sel$sequence_header, "custom") && !length(plan$sequence_components)) {
          stop("Custom FASTA headers selected, but no FASTA sequence component is available. Select a FASTA component from the Components list.", call. = FALSE)
        }
        if (!length(plan$included_components)) {
          stop("No exportable components selected.", call. = FALSE)
        }
        phase <- "writing export package"
        outcome <- pitax_export_execute(snap, plan, prepared)
        n_fail <- length(outcome$failures)
        setProgress(
          value = 0.85,
          detail = paste0("Package written | optional failures ", n_fail)
        )
        showNotification(
          paste0("Preparing export: finalizing ZIP (", n_comp, " components",
                 if (n_fail) paste0(", ", n_fail, " optional failure(s)") else "", ")..."),
          id = "export_progress", type = "message", duration = NULL, closeButton = FALSE
        )
        if (!file.exists(prepared) || is.na(file.info(prepared)$size) || file.info(prepared)$size < 1) {
          stop("Export did not produce a usable ZIP file.", call. = FALSE)
        }
        phase <- "generating package name"
        setProgress(value = 1, detail = "ZIP ready")
        list(plan = plan, name = pitax_export_package_filename(snap, sel), outcome = outcome)
      })
    }, error = function(e) e)

    if (inherits(result, "error")) {
      if (file.exists(prepared)) unlink(prepared)
      msg <- paste0("Export not downloaded [", phase, "]: ", conditionMessage(result))
      export_dialog_state$last_result_message <- msg
      showNotification(msg, type = "error", duration = 16)
      return()
    }

    export_dialog_state$prepared_name <- result$name
    export_dialog_state$plan <- result$plan
    # Set this LAST so renderUI creates an enabled downloadButton only once
    # the ZIP, its filename and plan are all valid.
    export_dialog_state$prepared_zip <- prepared
    if (length(result$outcome$failures)) {
      export_dialog_state$last_result_message <- paste0(
        "ZIP ready (", length(result$outcome$failures),
        " optional plot failure(s) described in RUN_INFO). Click the green '2. Download ready ZIP' button."
      )
    } else {
      export_dialog_state$last_result_message <- "ZIP prepared. Click the green '2. Download ready ZIP' button to save it."
    }
    # Never trigger a hidden link via asynchronous JavaScript: Shiny may
    # suspend it, and browsers may block synthetic downloads after a delay.
  }, ignoreInit = TRUE)

  output$download_export_package <- downloadHandler(
    filename = function() export_dialog_state$prepared_name %||% "PITAX_export.zip",
    contentType = "application/zip",
    content = function(file) {
      pitax_export_transfer_prepared_zip(export_dialog_state$prepared_zip, file)
    }
  )

  # Shiny normally suspends hidden download handlers. Even if the modal is
  # transitioning, keep the content handler registered once the button exists.
  outputOptions(output, "download_export_package", suspendWhenHidden = FALSE)

  session$onSessionEnded(function() {
    p <- isolate(export_dialog_state$prepared_zip)
    if (!is.null(p) && length(p) && file.exists(p)) unlink(p)
  })
