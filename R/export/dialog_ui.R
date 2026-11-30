# ============================================================
# Shared export dialog UI helpers
# ============================================================

# Native Shiny download link, created only after a verified ZIP exists.
# This helper is also exercised in a headless-browser integration test.
pitax_export_prepared_download_button <- function(path) {
  if (is.null(path) || length(path) != 1L || !file.exists(path)) return(NULL)
  if (is.na(file.info(path)$size) || file.info(path)$size < 1L) return(NULL)
  shiny::downloadButton("download_export_package", "2. Download ready ZIP",
                        class = "btn-success", icon = shiny::icon("download"))
}

pitax_export_dialog_ui <- function(stage_id = "export", availability = list(),
                                   default_ids = character(), preview = NULL,
                                   file_plan = list(), warnings = character(),
                                   sample_choices = character(),
                                   isolate_choices = character(),
                                   locus_choices = character(),
                                   assay_choices = character(),
                                   current_sample = NULL, header_config = pitax_header_default_config()) {
  header_config <- pitax_header_coerce_config(header_config)
  status_badge <- function(status) {
    cls <- switch(
      as.character(status)[1],
      "available" = "export-status-available",
      "partial" = "export-status-partial",
      "not_created" = "export-status-missing",
      "stale" = "export-status-stale",
      "blocked" = "export-status-blocked",
      "export-status-missing"
    )
    tags$span(class = paste("export-status-badge", cls), as.character(status))
  }

  rows <- list()
  for (id in pitax_export_component_ids()) {
    comp <- pitax_export_get_component(id)
    av <- availability[[id]]
    if (is.null(av)) next
    # Stage-scoped view still lists only stage components; project scope lists all.
    selectable <- av$status %in% pitax_export_selectable_statuses()
    rows[[length(rows) + 1L]] <- tags$div(
      class = "export-component-row",
      tags$label(
        class = "export-component-check",
        checkboxInput(
          inputId = paste0("export_comp_", id),
          label = NULL,
          value = isTRUE(id %in% default_ids) && selectable,
          width = "auto"
        )
      ),
      tags$div(
        class = "export-component-meta",
        tags$div(class = "export-component-title", comp$label, status_badge(av$status)),
        tags$div(class = "export-component-reason", av$reason),
        tags$div(class = "export-component-count", paste0("Records: ", av$record_count))
      )
    )
    # Disable non-selectable checkboxes via JS-friendly class
    if (!selectable) {
      rows[[length(rows)]] <- tagAppendAttributes(rows[[length(rows)]], class = "is-disabled")
    }
  }

  modalDialog(
    title = paste0("PITAX v", trimws(readLines("VERSION.txt", n = 1L)), " | Export | source stage: ", stage_id),
    size = "l",
    easyClose = TRUE,
    footer = div(
      class = "export-dialog-footer-sticky",
      modalButton("Cancel"),
      # A two-step download is deliberate: Shiny suspends hidden download links.
      # Never depend on a synthetic click after the server replies.
      uiOutput("export_prepare_action_ui", inline = TRUE),
      uiOutput("export_prepared_download_ui", inline = TRUE)
    ),
    div(
      class = "export-dialog",
      if (length(warnings)) div(class = "status-warning", lapply(warnings, tags$p)),
      div(class = "compact-hint", textOutput("export_download_status")),
      div(class = "export-scope-banner",
        strong("Export scope & availability"),
        span(class = "compact-hint", style = "display:block;margin-top:4px;",
             "Available components are selectable below. Unavailable items stay visible but cannot be packed.")
      ),
      radioButtons(
        "export_scope_mode", "Data scope",
        choices = c(
          "Current stage data" = "stage",
          "All available project data" = "project"
        ),
        selected = if (identical(stage_id, "export")) "project" else "stage",
        inline = TRUE
      ),
      div(
        class = "form-grid-2",
        selectInput(
          "export_sample_mode", "Samples",
          choices = c("All samples" = "all", "Current sample" = "current", "Selected samples" = "selected"),
          selected = "all"
        ),
        selectizeInput(
          "export_selected_samples", "Sample selection",
          choices = sample_choices,
          selected = if (!is.null(current_sample)) current_sample else NULL,
          multiple = TRUE
        )
      ),
      div(
        class = "form-grid-3",
        selectizeInput("export_filter_isolates", "Isolates", choices = isolate_choices, multiple = TRUE),
        selectizeInput("export_filter_loci", "Loci", choices = locus_choices, multiple = TRUE),
        selectizeInput("export_filter_assays", "Assays", choices = assay_choices, multiple = TRUE)
      ),
      div(
        class = "form-grid-2",
        selectInput(
          "export_excel_layout", "Excel layout",
          choices = c(
            "One sheet per data type" = "sheet_per_component",
            "Single sheet for one table" = "single_sheet",
            "One sheet per sample" = "sheet_per_sample",
            "One workbook per isolate" = "workbook_per_isolate"
          ),
          selected = "sheet_per_component"
        ),
        selectInput(
          "export_sequence_layout", "Sequence files",
          choices = c(
            "One FASTA per read / record (full final name)" = "per_record",
            "Combined FASTA" = "combined",
            "One FASTA per isolate (grouped)" = "per_isolate",
            "One FASTA per locus (grouped)" = "per_locus"
          ),
          selected = "per_record"
        )
      ),
      div(class = "compact-hint", "One FASTA per read uses the full assigned Final_Name (for example 320_TEF_R.fasta). Grouped FASTA files use the isolate or locus as their filename, with full record names inside the FASTA."),
      div(
        class = "form-grid-2",
        selectInput(
          "export_sequence_header", "FASTA headers",
          choices = c("Short headers" = "short", "Headers with metadata" = "rich",
                      "Custom FASTA headers (profile builder)" = "custom"),
          selected = "short"
        ),
        checkboxInput("export_include_plots", "Include selected plots as PNG", value = TRUE)
      ),
      conditionalPanel(
        condition = "input.export_sequence_header === 'custom'",
        div(class = "fasta-header-builder",
          div(class = "subsection-title", "Custom FASTA Header Builder"),
          p("Choose fields, drag to reorder, save a named profile, then populate isolate/record metadata. This changes only exported headers - never sequences, QC, assignments, or original identifiers."),
          uiOutput("fhb_persistence_status_ui"),
          div(id = "fhb_persistence_status", class = "fhb-status"),
          div(class = "fhb-toolbar",
            selectInput("export_header_saved_template", "Saved profiles",
                        choices = setNames(vapply(header_config$profiles, function(p) p$id, character(1)),
                                           vapply(header_config$profiles, function(p) p$name, character(1))),
                        selected = header_config$active_profile_id),
            textInput("export_header_template_name", "Profile name",
                      value = header_config$draft$name %||% header_config$active_template),
            selectInput("export_header_tag_style", "Tag style",
                        choices = c("Bare key=value (default)" = "bare",
                                    "Bracketed [key=value]" = "bracket"),
                        selected = header_config$draft$tag_style %||% "bare")
          ),
          div(class = "button-row",
            actionButton("export_header_load_template", "Load profile", icon = icon("folder-open")),
            actionButton("export_header_save_template", "Save profile", icon = icon("save")),
            actionButton("export_header_save_browser", "Save to this browser", icon = icon("database")),
            actionButton("export_header_duplicate_profile", "Duplicate", icon = icon("copy")),
            actionButton("export_header_delete_profile", "Delete profile",
                         class = "btn-danger", icon = icon("trash")),
            downloadButton("download_fasta_header_profiles_json", "Export profile JSON"),
            downloadButton("download_fasta_header_templates", "Export legacy CSV"),
            fileInput("import_fasta_header_profiles_json", "Import profile JSON",
                      accept = c(".json", "application/json")),
            fileInput("import_fasta_header_templates", "Import legacy CSV", accept = ".csv")
          ),
          div(class = "fhb-layout",
            div(class = "fhb-panel",
              tags$h4("Field library"),
              tags$p(class = "fhb-panel-hint",
                     "Group A = first-class Sequence Library fields. Group B = stored in Notes downstream. Group C = Custom / Extras."),
              div(id = "fhb_library"),
              div(class = "button-row", style = "margin-top:10px;",
                textInput("export_header_new_field", "New custom field", value = ""),
                actionButton("export_header_add_field", "Create custom field", icon = icon("plus")),
                actionButton("export_header_delete_field", "Delete custom field",
                             class = "btn-danger", icon = icon("trash"))
              ),
              selectInput("export_header_existing_field", "Custom fields",
                          choices = names(header_config$custom_fields))
            ),
            div(class = "fhb-panel",
              tags$h4("Header construction"),
              tags$p(class = "fhb-panel-hint",
                     "Drag fields here or use ^/v/x. Keyboard: focus a library card and press Enter. Experiment is never reinserted automatically."),
              div(id = "fhb_construction", class = "fhb-construction",
                  `aria-label` = "FASTA header construction area")
            ),
            div(class = "fhb-panel",
              tags$h4("Live structure preview"),
              div(id = "fhb_preview_template", class = "fhb-preview-box",
                  paste0(">", header_config$draft_template)),
              div(id = "fhb_structure_validation", class = "fhb-validation"),
              tags$p(class = "fhb-panel-hint",
                     "Optional empty values are omitted at export time (no bare key=). Assay requires locus.")
            )
          ),
          div(class = "subsection-title", "Metadata values | only fields in the active profile"),
          div(class = "compact-hint",
              "System-derived fields (isolate, locus, direction, molecule, assay, pitax_id) are filled automatically when available. ",
              "Overrides apply only to export annotations. Locus-specific bulk edits require an isolate+locus filter."),
          div(class = "form-grid-3",
            selectInput("export_header_bulk_field", "Field to set",
                        choices = pitax_header_active_metadata_fields(header_config)),
            textInput("export_header_bulk_value", "Value", value = ""),
            selectInput("export_header_bulk_scope", "Apply to",
                        choices = c("Selected table rows" = "selected",
                                    "All visible records" = "all",
                                    "Selected isolate (all loci)" = "isolate",
                                    "Selected isolate + locus" = "isolate_locus"),
                        selected = "selected")
          ),
          div(class = "form-grid-2",
            selectizeInput("export_header_bulk_isolate", "Isolate filter", choices = character(), multiple = FALSE),
            selectizeInput("export_header_bulk_locus", "Locus filter", choices = character(), multiple = FALSE)
          ),
          actionButton("export_header_apply_bulk", "Apply metadata value", icon = icon("check")),
          div(class = "fasta-header-table-scroll", DTOutput("export_header_values_table")),
          div(class = "subsection-title", "Live header preview with record values"),
          div(class = "fasta-header-table-scroll", DTOutput("export_header_preview_table")),
          # Hidden compatibility outputs used by older diagnostics / tests.
          tags$div(style = "display:none;",
            textOutput("export_header_active_template"),
            textOutput("export_header_validation"),
            textOutput("export_header_registered_fields"),
            textAreaInput("export_header_template", NULL,
                          value = header_config$draft_template, rows = 1)
          )
        )
      ),
      div(class = "subsection-title", "Components"),
      actionButton("export_select_fasta_only", "Select FASTA files only",
                   icon = icon("file-code")),
      div(class = "compact-hint",
          "Use FASTA-only when you need sequence files without Excel or plot exports."),
      div(class = "export-component-list", rows),
      div(class = "subsection-title", "Preview"),
      # Live outputs so scope / component / filter edits keep preview aligned with ZIP contents.
      uiOutput("export_live_preview"),
      div(class = "subsection-title", "Planned files"),
      uiOutput("export_live_file_plan")
    )
  )
}

# Shared render helpers for the live export preview panels.
pitax_export_preview_table_ui <- function(preview) {
  if (is.data.frame(preview) && nrow(preview)) {
    tags$table(
      class = "table table-condensed export-preview-table",
      tags$thead(tags$tr(lapply(names(preview), tags$th))),
      tags$tbody(lapply(seq_len(nrow(preview)), function(i) {
        tags$tr(lapply(as.character(unlist(preview[i, , drop = TRUE])), tags$td))
      }))
    )
  } else {
    div(class = "compact-hint", "No exportable components are selected.")
  }
}

pitax_export_file_plan_ui <- function(file_plan) {
  if (!length(file_plan)) {
    return(div(class = "compact-hint", "No files planned for the current selection."))
  }
  tags$ul(lapply(file_plan, function(f) tags$li(f$path)))
}
