  # ---------------- Reset ----------------
  reset_pipeline_state <- function() {
    rv$results <- list(); rv$qc_inspect_keys <- character(); rv$summary <- NULL; rv$rename <- NULL; rv$settings <- NULL
    rv$assay_profiles <- assay_default_profiles(); rv$project_defaults <- assay_project_defaults_from_legacy_settings()
    rv$locus_vocabulary <- pitax_locus_vocabulary()
    rv$fasta_header_config <- pitax_header_default_config()
    rv$read_assignments <- stage2_empty_assignments(); rv$architecture <- NULL; rv$consensus_set <- stage3_empty_consensus_set(); rv$multilocus_profile <- stage4_empty_profile(); rv$multilocus_imports <- list(); rv$project_migration_log <- ""
    rv$blast_jobs <- rv$blast_jobs[0,]; rv$blast_raw <- list(); rv$blast_ids <- data.frame(); rv$blast_hits <- data.frame()
    rv$ncbi_last_contact <- as.POSIXct(NA); rv$blast_batch_status_text <- "No batch operation has been run yet."
    rv$taxonomy_summary <- data.frame(); rv$taxonomy_hits <- data.frame(); rv$taxonomy_counts <- data.frame()
    rv$taxonomy_status_text <- "No taxonomic analysis has been run yet."
    rv$taxonomy_batch_status_text <- "No batch taxonomic analysis has been run yet."
    rv$project_status_text <- "Current session has not been saved as a project."
    rv$project_loaded_name <- ""
    rv$workflow_unlocked <- c("upload")
    rv$workflow_completed <- character(0)
    sync_assay_editor_choices()
    load_assay_editor_inputs(selected_assay_id())
    updateTabsetPanel(session,"pipeline_step",selected="upload")
  }
  observeEvent(input$reset_pipeline, reset_pipeline_state())
  observeEvent(input$reset_pipeline_tax, reset_pipeline_state())
