# ============================================================
# UI helpers
# ============================================================

panel_box <- function(...) div(class = "panel-box", ...)
section_title <- function(x) div(class = "section-title", x)
info_tip <- function(text) tags$span(class = "info-tip", title = text, "(i)")

stage_heading <- function(icon_name, title, subtitle, badge = NULL) {
  div(
    class = "stage-heading",
    div(class = "stage-heading-icon", icon(icon_name)),
    div(
      class = "stage-heading-copy",
      h3(title),
      div(class = "stage-heading-subtitle", subtitle)
    ),
    if (!is.null(badge)) div(class = "stage-heading-badge", badge) else NULL
  )
}

pitax_workflow_stage_heading <- function(step, project_mode = "simple") {
  simple <- identical(as.character(project_mode)[1], "simple")
  meta <- switch(
    as.character(step)[1],
    "upload" = list("upload", "Upload chromatograms", "Keep the sequencer barcode and source filename unchanged. Biological identity is assigned later in Assign.", "SETUP | 1"),
    "settings" = list("sliders", "Assay setup", "Define one or more assay profiles and shared project trimming defaults. Trimming starts only after Assign.", "SETUP | 2"),
    "rename" = list("tags", "Assign read identity", "Assign isolate, assay and Forward/Reverse direction here, after Upload and Assay and before trimming. The upload barcode remains unchanged.", "SETUP | 3"),
    "qc" = list("bar-chart", "QC Overview", "Run-level trim summary, intervention statistics, and advanced sample-centric inspection.", "PROCESS | 4"),
    "qc_review" = list("keyboard", "Quick Review", "Run-wide flagged-site queue with single-click decisions and keyboard shortcuts. Enter = Skip (stays N).", "PROCESS | 5"),
    "consensus" = list("random", "Forward/Reverse consensus", "Build the auditable analysis sequence used for BLAST according to the Paired project read model.", if (simple) "PROCESS" else "PROCESS | 6"),
    "export" = list("download", "Export analysis sequences", "Export unlocks after PROCESS is complete: Trim & QC in Simple mode, or Consensus in Paired Forward/Reverse mode, once analysis sequences are ready.", "OUTPUT"),
    "blast" = list("search", "NCBI BLAST workspace", "Submit analysis sequences, retrieve accession-level hits, and keep each RID linked to the active sequence revision.", if (simple) "IDENTIFY | 6" else "IDENTIFY | 7"),
    "taxonomy" = list("sitemap", "Taxonomic interpretation", "Identify the best molecular match, inspect close alternatives and report the most conservative supported taxonomic level.", if (simple) "IDENTIFY | 7" else "IDENTIFY | 8"),
    "multilocus" = list("th", "Multi-locus isolate profile", "Integrate Isolate + Locus evidence from the current multi-locus project and/or imported projects, without flat voting.", if (simple) "INTEGRATE | 8" else "INTEGRATE | 9"),
    "help" = list("question-circle", "Help / About", "Documentation for the laboratory workflow, BLAST/taxonomy interpretation logic, and the scientific sources used to guide the application.", "DOCS"),
    list("flask", "PITAX", "Taxonomic identification workspace.", NULL)
  )
  stage_heading(meta[[1]], meta[[2]], meta[[3]], meta[[4]])
}

card_title <- function(title, tip = NULL, icon_name = NULL) {
  div(
    class = "card-title-row",
    if (!is.null(icon_name)) div(class = "card-title-icon", icon(icon_name)) else NULL,
    div(class = "card-title-text", title),
    if (!is.null(tip)) info_tip(tip) else NULL
  )
}

# Compact empty / blocked state: short copy + optional next-action control.
# Prefer this over sortable DT Message rows or tall empty plot cards.
pitax_empty_state <- function(title, detail = NULL, action = NULL, icon_name = "info-circle") {
  div(
    class = "pitax-empty-state",
    div(class = "pitax-empty-state-icon", icon(icon_name)),
    div(
      class = "pitax-empty-state-copy",
      div(class = "pitax-empty-state-title", title),
      if (!is.null(detail) && nzchar(as.character(detail)[1])) {
        div(class = "pitax-empty-state-detail", detail)
      } else {
        NULL
      },
      if (!is.null(action)) div(class = "pitax-empty-state-action", action) else NULL
    )
  )
}

# Shared Start-trimming gate reason for Assign topbar and server observer.
# Returns NULL when ready; otherwise a short operator-facing string.
pitax_start_trimming_block_reason <- function(ab1_files,
                                              read_assignments,
                                              assay_profiles = NULL,
                                              expected_source_ids = NULL,
                                              has_saved_results = FALSE) {
  has_files <- is.data.frame(ab1_files) && nrow(ab1_files) > 0
  if (!has_files) {
    if (isTRUE(has_saved_results)) {
      return("No newly uploaded AB1 files. Use Re-trim saved project when chromatogram input is embedded.")
    }
    return("Upload at least one AB1 file, then complete Assign before Start trimming.")
  }
  if (!is.data.frame(read_assignments) || !nrow(read_assignments)) {
    return("Assign isolate, assay and direction to every uploaded read before Start trimming.")
  }
  name_error <- tryCatch(stage2_identity_error(read_assignments), error = function(e) conditionMessage(e))
  if (!is.null(name_error) && nzchar(as.character(name_error)[1])) {
    return(paste0("Finish Assign: ", name_error))
  }
  assignment_error <- tryCatch(
    stage2_validate_assignments(read_assignments, expected_source_ids, assay_profiles),
    error = function(e) conditionMessage(e)
  )
  if (!is.null(assignment_error) && nzchar(as.character(assignment_error)[1])) {
    return(paste0("Finish Assign: ", assignment_error))
  }
  NULL
}

rbind_fill <- function(a, b) {
  if (is.null(a) || !is.data.frame(a) || !nrow(a)) return(b)
  if (is.null(b) || !is.data.frame(b) || !nrow(b)) return(a)
  cols <- union(names(a), names(b))
  for (nm in setdiff(cols, names(a))) a[[nm]] <- NA
  for (nm in setdiff(cols, names(b))) b[[nm]] <- NA
  a <- a[, cols, drop = FALSE]
  b <- b[, cols, drop = FALSE]
  rbind(a, b)
}

stage_topbar <- function(...) {
  div(class = "stage-topbar", ...)
}

# Kept as a no-op stub so older help/docs references do not crash if called.
pipeline_stage_footer <- function(current_step = NULL) {
  NULL
}

pitax_workflow_catalog <- function(project_mode = "simple") {
  paired <- identical(as.character(project_mode)[1], "paired_consensus")
  steps <- list(
    list(id = "upload", label = "Upload", number = 1L, category = "SETUP"),
    list(id = "settings", label = "Assay", number = 2L, category = "SETUP"),
    list(id = "rename", label = "Assign", number = 3L, category = "SETUP"),
    list(id = "qc", label = "QC Overview", number = 4L, category = "PROCESS"),
    list(id = "qc_review", label = "Quick Review", number = 5L, category = "PROCESS")
  )
  if (paired) {
    steps[[length(steps) + 1L]] <- list(id = "consensus", label = "Consensus", number = 6L, category = "PROCESS")
    blast_n <- 7L
    tax_n <- 8L
    multi_n <- 9L
  } else {
    blast_n <- 6L
    tax_n <- 7L
    multi_n <- 8L
  }
  steps[[length(steps) + 1L]] <- list(id = "blast", label = "BLAST", number = blast_n, category = "IDENTIFY")
  steps[[length(steps) + 1L]] <- list(id = "taxonomy", label = "Taxonomy", number = tax_n, category = "IDENTIFY")
  steps[[length(steps) + 1L]] <- list(id = "multilocus", label = "Multi-locus", number = multi_n, category = "INTEGRATE")
  steps
}

pitax_workflow_category_order <- c("SETUP", "PROCESS", "IDENTIFY", "INTEGRATE")

pitax_workflow_stepper_ui <- function(current, unlocked, project_mode = "simple",
                                      completed = character(), needs_input = character(),
                                      free_nav = TRUE) {
  current <- as.character(current)[1]
  unlocked <- unique(as.character(unlocked))
  completed <- unique(as.character(completed))
  needs_input <- unique(as.character(needs_input))
  catalog <- pitax_workflow_catalog(project_mode)
  current_category <- {
    hit <- Filter(function(s) identical(s$id, current), catalog)
    if (length(hit)) hit[[1]]$category else NA_character_
  }

  render_step_chip <- function(step) {
    is_current <- identical(step$id, current)
    is_unlocked <- isTRUE(free_nav) || step$id %in% unlocked || is_current
    # Green = real completion only (caller supplies completed); never "visited earlier".
    is_done <- !is_current && step$id %in% completed
    waiting <- !is_current && !is_done && step$id %in% needs_input
    state <- if (is_current) {
      "current"
    } else if (is_done) {
      "done"
    } else if (waiting) {
      "needs-input"
    } else if (is_unlocked) {
      "available"
    } else {
      "locked"
    }
    # Shiny actionButton - no custom JS / overlay path for navigation.
    actionButton(
      inputId = paste0("workflow_goto_", step$id),
      label = tagList(
        span(class = "workflow-chip-num", as.character(step$number)),
        span(class = "workflow-chip-label", step$label)
      ),
      class = paste("workflow-chip", state),
      `aria-current` = if (is_current) "step" else NULL
    )
  }

  render_category_column <- function(cat) {
    cat_steps <- Filter(function(s) identical(s$category, cat), catalog)
    if (!length(cat_steps)) return(NULL)
    chips <- lapply(cat_steps, render_step_chip)
    div(
      class = paste("workflow-col", if (identical(cat, current_category)) "is-active" else NULL),
      div(class = "workflow-col-label", cat),
      div(class = "workflow-col-steps", chips)
    )
  }

  export_current <- identical(current, "export")
  export_ok <- isTRUE(free_nav) || "export" %in% unlocked || export_current
  export_done <- !export_current && "export" %in% completed
  export_state <- if (export_current) {
    "current"
  } else if (export_done) {
    "done"
  } else if (export_ok) {
    "available"
  } else {
    "locked"
  }

  output_col <- div(
    class = paste("workflow-col", "workflow-col-output", if (export_current) "is-active" else NULL),
    div(class = "workflow-col-label", "OUTPUT"),
    div(
      class = "workflow-col-steps",
      actionButton(
        inputId = "workflow_goto_export",
        label = tagList(
          icon("download"),
          span(class = "workflow-chip-label", "Export")
        ),
        class = paste("workflow-chip", export_state)
      )
    )
  )

  columns <- c(
    lapply(pitax_workflow_category_order, render_category_column),
    list(output_col)
  )

  # Help lives as a static actionButton in the app header (under the version badge),
  # so stepper re-renders cannot break it.
  div(
    class = "workflow-nav",
    div(class = "workflow-nav-grid", columns)
  )
}

# Push stage progress to the browser immediately (works inside a synchronous
# observer where reactive UI would otherwise only flush at the end).
pitax_push_stage_progress <- function(session,
                                      button_id,
                                      label,
                                      done = 0L,
                                      total = 0L,
                                      detail = NULL,
                                      disabled = TRUE,
                                      phase = NULL) {
  if (is.null(session)) return(invisible(NULL))
  done <- suppressWarnings(as.integer(done)[1]); if (!is.finite(done)) done <- 0L
  total <- suppressWarnings(as.integer(total)[1]); if (!is.finite(total)) total <- 0L
  pct <- if (total > 0L) max(0, min(100, round(100 * done / total))) else 35
  if (is.null(detail) || !nzchar(as.character(detail)[1])) {
    detail <- if (total > 0L) {
      sprintf("%d of %d%s", done, total, if (!is.null(phase) && nzchar(phase)) paste0(" | ", phase) else "")
    } else if (!is.null(phase) && nzchar(phase)) {
      paste0("Working: ", phase)
    } else {
      as.character(label)[1]
    }
  }
  tryCatch(
    session$sendCustomMessage(
      "pitax-stage-progress",
      list(
        buttonId = as.character(button_id)[1],
        label = as.character(label)[1],
        disabled = isTRUE(disabled),
        pct = as.integer(pct),
        detail = as.character(detail)[1]
      )
    ),
    error = function(e) invisible(NULL)
  )
  invisible(NULL)
}
