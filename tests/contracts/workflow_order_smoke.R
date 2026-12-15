# PITAX workflow order and gated Steps UI regression tests.

get_this_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg)) return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE)))
  normalizePath(getwd(), mustWork = TRUE)
}

test_dir <- get_this_script_dir()
app_dir <- normalizePath(file.path(test_dir, "..", ".."), mustWork = TRUE)
source(file.path(app_dir, "tests", "helpers", "test_paths.R"))
app_text <- pitax_read_app_contract()
sequence_text <- pitax_read_text("R", "domain", "sanger", "sequence_tools.R")

must_contain <- function(text, value) {
  if (!grepl(value, text, fixed = TRUE)) stop("Expected workflow marker was not found: ", value)
}

must_not_contain <- function(text, value) {
  if (grepl(value, text, fixed = TRUE)) stop("Unexpected legacy workflow marker remains: ", value)
}

must_contain(app_text, 'pitax_workflow_stepper_ui')
must_contain(app_text, 'workflow_mark_unlocked')
must_contain(app_text, 'workflow_mark_completed')
must_contain(app_text, 'workspace-chrome')
must_contain(app_text, 'workflow_stage_heading')
must_contain(app_text, 'workflow_stage_actions')
must_contain(app_text, 'workflow_open_help')
must_contain(app_text, 'free_nav = TRUE')
must_contain(app_text, 'workflow_completed_steps')
must_contain(app_text, 'workflow_hide_loader')
must_contain(app_text, 'inputId = paste0("workflow_goto_"')
must_not_contain(app_text, 'step_idx < cur_idx')
must_not_contain(app_text, "Opening Help...")
must_not_contain(app_text, 'workflow_nav_step')
must_not_contain(app_text, "Loading step...")
must_not_contain(app_text, 'has_settings <- is.list(rv$settings)')
# Default assay settings alone must never paint Assay green.
must_not_contain(app_text, 'if (has_settings || has_results) done <- c(done, "settings")')
app_ui_text <- pitax_read_text("R", "ui", "app_ui.R")
if (grepl("stage_heading\\(", app_ui_text)) stop("stage_heading() must not remain inside app_ui.R tab panels")
if (grepl("stage_topbar\\(", app_ui_text)) stop("stage_topbar() must not remain inside app_ui.R tab panels")
must_contain(app_text, 'tabsetPanel(id = "pipeline_step", type = "hidden"')
must_contain(app_text, 'uiOutput("workflow_stepper")')
must_not_contain(app_text, 'tabsetPanel(id = "pipeline_step", type = "tabs"')
# Chip path must be Shiny actionButtons, not raw tags$button + JS setInputValue.
components_text <- pitax_read_text("R", "ui", "components.R")
if (!grepl('inputId = paste0\\("workflow_goto_"', components_text)) {
  stop("workflow chips must use Shiny actionButton(inputId = paste0(\"workflow_goto_\"...))")
}
if (grepl('tags\\$button', components_text) && grepl('workflow_goto_', components_text) &&
    grepl('tags\\$button\\([\\s\\S]{0,200}workflow_goto_', components_text, perl = TRUE)) {
  stop("workflow chips must not use tags$button for workflow_goto_ navigation")
}
js_text <- pitax_read_text("www", "pitax.js")
if (grepl("workflow_nav_step", js_text, fixed = TRUE)) {
  stop("pitax.js must not set workflow_nav_step for chip navigation")
}
if (grepl("Loading step...", js_text, fixed = TRUE)) {
  stop("pitax.js must not show a blocking loader on step chip clicks")
}
must_contain(app_text, 'tabPanel("Assay", value = "settings"')
must_contain(app_text, 'tabPanel("Assign", value = "rename"')
must_contain(app_text, 'tabPanel("QC Overview", value = "qc"')
must_contain(app_text, 'tabPanel("Quick Review", value = "qc_review"')
# Assign must appear before QC Overview in the tabset source order.
assign_pos <- regexpr('tabPanel("Assign", value = "rename"', app_text, fixed = TRUE)[1]
qc_pos <- regexpr('tabPanel("QC Overview", value = "qc"', app_text, fixed = TRUE)[1]
qr_pos <- regexpr('tabPanel("Quick Review", value = "qc_review"', app_text, fixed = TRUE)[1]
if (assign_pos < 1 || qc_pos < 1 || assign_pos > qc_pos) {
  stop("Assign tabPanel must be declared before QC Overview in app_ui.R")
}
if (qr_pos < 1 || qc_pos > qr_pos) {
  stop("QC Overview must be declared before Quick Review in app_ui.R")
}
must_contain(app_text, 'uiOutput("assignment_editor")')
must_not_contain(app_text, 'DTOutput("assignment_upload_table")')
must_contain(app_text, 'actionButton("to_rename", "Continue to Assign"')
must_contain(app_text, 'actionButton("run_trimming", "Start trimming"')
qr_text <- pitax_read_text("R", "domain", "sanger", "site_decision.R")
must_contain(qr_text, "pitax_quick_review_screen_state")
must_contain(qr_text, "pitax_build_auto_resolved_audit")
must_contain(qr_text, "Initial_state")
must_contain(qr_text, "morph-v2.2")
must_contain(qr_text, "GENUINE_COMPETITION")
must_contain(app_text, 'uiOutput("qc_auto_resolved_audit_panel")')
must_contain(app_text, "SangerQC 0.5.0 independent apex (default)")
must_contain(app_text, "v1 intensity triage")
must_contain(app_text, "v2 morphology-aware (opt-in)")
must_contain(app_text, "Modified Mott (default; requires valid PCON)")
must_contain(app_text, "mott_error_cutoff")
must_contain(app_text, "max_reviews_before_read_quarantine")
qr_ui_text <- pitax_read_text("R", "server", "stages", "45_quick_review.R")
must_contain(qr_ui_text, "toggle_auto_resolved_audit")
must_contain(qr_ui_text, "auto_resolved_audit_row_click")
must_contain(pitax_read_text("R", "export", "catalog.R"), "Automatic_Resolution_Audit")
# Software default is SangerQC 0.5.0; legacy v1 and opt-in v2 remain selectable.
must_contain(qr_text, 'engine = "sqc050"')
must_contain(qr_text, "pitax_site_decision_sqc050")
must_contain(qr_text, "FAIL_COMPLEX_TRACE")
must_contain(qr_text, "sangerqc-0.5.0")
# Numeric competition FWHM ceiling remains defined but is not a hard dismisser.
must_contain(qr_text, "morph_max_rel_fwhm = 0.50")
retrim_text <- pitax_read_text("R", "domain", "sanger", "retrim_saved.R")
must_contain(retrim_text, "pitax_retrim_eligibility")
wf_text <- pitax_read_text("R", "server", "stages", "05_workflow.R")
must_contain(wf_text, '"qc_review"')
must_contain(wf_text, "pitax_start_trimming_block_reason")
must_contain(app_text, 'updateTabsetPanel(session,"pipeline_step",selected="qc")')
must_contain(app_text, 'actionButton("to_blast", "Continue to NCBI BLAST"')
must_contain(app_text, 'actionButton("open_export_output"')
must_contain(app_text, 'assay_add_profile')
must_not_contain(app_text, 'renameTab.insertBefore(qcTab)')
must_contain(app_text, 'open_shared_export_dialog')
must_contain(app_text, 'export_preset_assign_checkpoint')
must_contain(app_text, 'export_preset_qc_checkpoint')
must_contain(app_text, 'df$sample_id <- vapply(df$sample_id, qc_display_name, character(1))')
must_contain(sequence_text, 'result$display_name')
must_contain(sequence_text, 'yaxis = list(rangemode = "fixed", range = c(0, ymax))')

must_not_contain(app_text, 'actionButton("to_qc"')
must_not_contain(app_text, 'actionButton("run_trimming", "Run trimming"')
must_not_contain(app_text, 'Loading Rename workspace')
must_not_contain(app_text, 'Continue to Export')

cat("Workflow order and gated Steps UI tests passed.\n")
