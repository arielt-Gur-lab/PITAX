  # ---------------- Quick Review Wizard (run-wide PENDING queue) ----------------
  # Shares curation / audit / Undo-Redo with advanced sample inspection via
  # commit_curated_result + pitax_site_review_apply_decision / curation_undo.

  rv$quick_review_cursor <- 0L
  rv$quick_review_pass_deferred <- character()
  rv$quick_review_complete <- FALSE
  rv$quick_review_last_sample <- ""
  rv$quick_review_yscale <- "focus"
  # When TRUE, operator expanded a PENDING cluster for one-by-one review.
  rv$quick_review_expand_individual <- FALSE
  rv$auto_resolved_audit_open <- FALSE
  rv$auto_resolved_audit_pending_open <- NULL

  quick_review_settings_for <- function(sample) {
    r <- rv$results[[sample]]
    if (is.null(r)) return(NULL)
    if (exists("settings_for_result", mode = "function")) settings_for_result(r) else r$processing_settings
  }

  quick_review_screen <- reactive({
    pitax_quick_review_screen_state(
      rv$results,
      complete_flag = isTRUE(rv$quick_review_complete),
      trimming_active = isTRUE(rv$trimming_active)
    )
  })

  quick_review_queue <- reactive({
    pitax_build_pending_queue(rv$results)
  })

  quick_review_active_job <- reactive({
    q <- quick_review_queue()
    if (!is.data.frame(q) || !nrow(q)) return(NULL)
    # Exclude deferred skips from this pass only; they remain PENDING/SKIPPED in data.
    # Queue itself only contains PENDING, so deferred is unused for SKIPPED states.
    cur <- suppressWarnings(as.integer(rv$quick_review_cursor)[1])
    if (!is.finite(cur) || cur < 1L) cur <- 1L
    if (cur > nrow(q)) return(NULL)
    q[cur, , drop = FALSE]
  })

  # Enter Quick Review without treating an empty queue as "complete".
  open_quick_review_panel <- function() {
    q <- pitax_build_pending_queue(rv$results)
    if (is.data.frame(q) && nrow(q) > 0) {
      rv$quick_review_cursor <- 1L
      rv$quick_review_complete <- FALSE
    } else {
      rv$quick_review_cursor <- 0L
      # Preserve a prior completed pass; otherwise leave false so empty!=complete.
      if (!isTRUE(rv$quick_review_complete)) rv$quick_review_complete <- FALSE
    }
    rv$quick_review_expand_individual <- FALSE
    workflow_mark_unlocked("qc", "qc_review")
    updateTabsetPanel(session, "pipeline_step", selected = "qc_review")
  }

  sync_quick_review_cursor <- function() {
    q <- pitax_build_pending_queue(rv$results)
    if (!is.data.frame(q) || !nrow(q)) {
      rv$quick_review_cursor <- 0L
      # Empty queue after Undo of the last decision must clear complete so the
      # restored PENDING site re-enters the active queue on the next sync.
      # When the queue is empty because triage never produced PENDING, leave
      # complete FALSE. When the user truly finished, advance_quick_review already
      # set complete TRUE while the last item was still being cleared - keep it.
      # Rule: if a PENDING row reappears later, the non-empty branch clears it.
      return(invisible(NULL))
    }
    # Non-empty queue always means review is active again (incl. Undo after complete).
    rv$quick_review_complete <- FALSE
    cur <- suppressWarnings(as.integer(rv$quick_review_cursor)[1])
    if (!is.finite(cur) || cur < 1L) cur <- 1L
    if (cur > nrow(q)) {
      rv$quick_review_cursor <- nrow(q)
    } else {
      rv$quick_review_cursor <- cur
    }
    invisible(NULL)
  }

  advance_quick_review <- function() {
    q <- pitax_build_pending_queue(rv$results)
    if (!is.data.frame(q) || !nrow(q)) {
      # Only mark complete when a non-empty pass just emptied via a decision.
      rv$quick_review_complete <- TRUE
      rv$quick_review_cursor <- 0L
      return(invisible(NULL))
    }
    # After a decision the previous PENDING row is gone; stay at same index
    # (which now points at the next pending) or complete if past end.
    cur <- suppressWarnings(as.integer(rv$quick_review_cursor)[1])
    if (!is.finite(cur) || cur < 1L) cur <- 1L
    if (cur > nrow(q)) {
      rv$quick_review_complete <- TRUE
      rv$quick_review_cursor <- 0L
    } else {
      rv$quick_review_cursor <- cur
      rv$quick_review_complete <- FALSE
    }
    invisible(NULL)
  }

  observeEvent(input$open_quick_review, {
    open_quick_review_panel()
  }, ignoreInit = TRUE)

  observeEvent(input$to_quick_review, {
    open_quick_review_panel()
  }, ignoreInit = TRUE)

  observeEvent(input$back_qc_from_review, {
    updateTabsetPanel(session, "pipeline_step", selected = "qc")
  }, ignoreInit = TRUE)

  observeEvent(input$to_consensus_from_review, {
    if (!length(rv$results)) {
      showNotification("Run trimming and review QC before building analysis sequences.", type = "error")
      return()
    }
    if (identical(rv$project_mode, "simple")) {
      if (exists("build_analysis_sequences", mode = "function") &&
          isTRUE(build_analysis_sequences(notify = TRUE))) {
        workflow_mark_unlocked("qc", "qc_review", "blast", also_export = TRUE)
        updateTabsetPanel(session, "pipeline_step", selected = "blast")
      }
      return()
    }
    workflow_mark_unlocked("qc", "qc_review", "consensus")
    updateTabsetPanel(session, "pipeline_step", selected = "consensus")
  }, ignoreInit = TRUE)

  output$qc_quick_review_status <- renderUI({
    st <- pitax_run_site_review_stats(rv$results)
    pending <- st$PENDING
    if (!length(rv$results)) {
      return(div(class = "compact-hint", "No trimmed reads yet."))
    }
    missing <- sum(vapply(rv$results, function(r) {
      !is.data.frame(r$site_review) || !isTRUE(r$site_review_meta$frozen)
    }, logical(1)))
    tagList(
      div(class = "compact-hint",
          sprintf("%d PENDING site(s) remain. Frozen PENDING_initial = %d. AUTO_RESOLVED = %d (separate from RETAINED = %d).",
                  pending, st$PENDING_initial, st$AUTO_RESOLVED_initial, st$RETAINED_initial)),
      if (missing > 0) div(class = "status-warning",
        sprintf("%d read(s) lack frozen site decisions. Use Rebuild site decisions to apply explicitly - never silent on load.", missing))
    )
  })

  output$qc_intervention_cards <- renderUI({
    if (!length(rv$results)) return(NULL)
    st <- pitax_run_site_review_stats(rv$results)
    tip <- "% avoided = AUTO_RESOLVED_initial / (AUTO_RESOLVED_initial + PENDING_initial). RETAINED is counted separately. Completely failed reads (FAILED_TRIMMING/ERROR) are excluded from these base-level counts but remain in run-level failure reporting. PENDING_initial is frozen at end of automation. Click AUTO_RESOLVED to open the Automatic Resolution Audit (all initially auto-resolved sites, including after manual override)."
    card <- function(nm, value, clickable = FALSE) {
      body <- tagList(
        div(class = "summary-number", value),
        div(class = "summary-label",
            if (isTRUE(clickable)) {
              actionLink("toggle_auto_resolved_audit", nm, title = "Open Automatic Resolution Audit")
            } else {
              nm
            })
      )
      div(
        class = paste(
          "summary-card", "intervention-stat-card",
          if (isTRUE(clickable)) "intervention-stat-card-clickable" else NULL
        ),
        body
      )
    }
    tagList(
      div(class = "compact-hint intervention-stat-tip", tip),
      div(class = "intervention-stat-grid",
        card("RETAINED", st$RETAINED),
        card("AUTO_RESOLVED", st$AUTO_RESOLVED, clickable = TRUE),
        card("PENDING", st$PENDING),
        card("RESOLVED", st$RESOLVED),
        card("SKIPPED", st$SKIPPED),
        card("PENDING_initial", st$PENDING_initial),
        card("% avoided", if (is.finite(st$pct_intervention_avoided)) {
          paste0(st$pct_intervention_avoided, "%")
        } else {
          "-"
        })
      )
    )
  })

  observeEvent(input$toggle_auto_resolved_audit, {
    rv$auto_resolved_audit_open <- !isTRUE(rv$auto_resolved_audit_open)
  }, ignoreInit = TRUE)

  auto_resolved_audit_df <- reactive({
    scope <- if (!is.null(input$auto_resolved_audit_scope) &&
                 identical(as.character(input$auto_resolved_audit_scope)[1], "sample")) {
      sid <- as.character(input$inspect_sample)[1]
      if (nzchar(sid) && sid %in% names(rv$results)) sid else character()
    } else {
      character()
    }
    pitax_build_auto_resolved_audit(
      rv$results,
      read_assignments = rv$read_assignments,
      sample_filter = if (length(scope)) scope else NULL
    )
  })

  output$qc_auto_resolved_audit_panel <- renderUI({
    if (!isTRUE(rv$auto_resolved_audit_open) || !length(rv$results)) return(NULL)
    st <- pitax_run_site_review_stats(rv$results)
    n_audit <- tryCatch(nrow(auto_resolved_audit_df()), error = function(e) 0L)
    div(
      class = "panel-box auto-resolved-audit-panel",
      card_title(
        "Automatic Resolution Audit",
        sprintf(
          "Sites whose Initial_state was AUTO_RESOLVED (frozen at automation). Live AUTO_RESOLVED count = %d; audit rows = %d (includes later manual overrides). Click a row to open Guided Review at that position.",
          st$AUTO_RESOLVED, as.integer(n_audit)
        ),
        "list"
      ),
      div(
        class = "auto-resolved-audit-toolbar",
        radioButtons(
          "auto_resolved_audit_scope",
          "Scope",
          choices = c("Run-wide" = "run", "Selected sample" = "sample"),
          selected = if (!is.null(input$auto_resolved_audit_scope)) input$auto_resolved_audit_scope else "run",
          inline = TRUE
        ),
        downloadButton("download_auto_resolved_audit_csv", "Download CSV", class = "btn-default"),
        actionButton("close_auto_resolved_audit", "Collapse", icon = icon("chevron-up"), class = "btn-default")
      ),
      DTOutput("auto_resolved_audit_table"),
      tags$details(
        class = "qr-tech-stats-details",
        tags$summary("Morphology columns (advanced)"),
        DTOutput("auto_resolved_audit_morphology_table")
      )
    )
  })

  output$auto_resolved_audit_table <- renderDT({
    df <- auto_resolved_audit_df()
    if (!is.data.frame(df) || !nrow(df)) {
      return(datatable(
        data.frame(Message = "No initially AUTO_RESOLVED sites in this scope."),
        rownames = FALSE, selection = "none", options = list(dom = "t")
      ))
    }
    show <- df[, c(
      "Sample", "Isolate", "Locus", "Direction", "Final_Name",
      "Original_AB1_position", "Trimmed_position",
      "Original_base", "Secondary_base", "Automated_base", "Final_base",
      "Phred_quality", "Raw_secondary_ratio", "Baseline_corrected_ratio",
      "Artifact_class", "Decision_rule", "Resolution_reason",
      "Review_status", "Initial_state"
    ), drop = FALSE]
    names(show) <- c(
      "Sample", "Isolate", "Locus", "Direction", "Final name",
      "AB1 position", "Trimmed position",
      "Original", "Secondary", "Automated", "Final",
      "Phred Q", "Raw ratio", "Baseline-corrected ratio",
      "Artifact class", "Rule", "Reason",
      "Review status", "Initial state"
    )
    datatable(
      show,
      rownames = FALSE,
      selection = "none",
      filter = "top",
      callback = JS("
        table.on('click', 'tbody tr', function() {
          var rowData = table.row(this).data();
          if (!rowData || rowData.length < 7) return;
          var sample = rowData[0];
          var position = Number(rowData[5]);
          if (!sample || !Number.isInteger(position) || position < 1) return;
          Shiny.setInputValue(
            'auto_resolved_audit_row_click',
            {sample: sample, position: position, nonce: Date.now() + Math.random()},
            {priority: 'event'}
          );
        });
      "),
      options = list(
        pageLength = 15, scrollX = TRUE, autoWidth = TRUE,
        order = list(list(0, "asc"), list(5, "asc"))
      )
    )
  })

  output$auto_resolved_audit_morphology_table <- renderDT({
    df <- auto_resolved_audit_df()
    if (!is.data.frame(df) || !nrow(df)) {
      return(datatable(
        data.frame(Message = "No morphology rows."),
        rownames = FALSE, selection = "none", options = list(dom = "t")
      ))
    }
    show <- df[, c(
      "Sample", "Original_AB1_position",
      "Peak_offset", "Primary_prominence", "Secondary_prominence",
      "Primary_rel_fwhm", "Secondary_rel_fwhm",
      "Baseline_primary", "Baseline_secondary",
      "Secondary_aligned", "Secondary_exists",
      "Neighbor_interference", "Regional_noise",
      "Called_signal", "Alternate_signal"
    ), drop = FALSE]
    datatable(
      show, rownames = FALSE, selection = "none", filter = "top",
      options = list(pageLength = 10, scrollX = TRUE, autoWidth = TRUE, dom = "tip")
    )
  })

  output$download_auto_resolved_audit_csv <- downloadHandler(
    filename = function() {
      paste0("PITAX_Automatic_Resolution_Audit_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv")
    },
    content = function(file) {
      df <- auto_resolved_audit_df()
      if (!is.data.frame(df)) df <- data.frame()
      utils::write.csv(df, file, row.names = FALSE, fileEncoding = "UTF-8", na = "")
    }
  )

  observeEvent(input$close_auto_resolved_audit, {
    rv$auto_resolved_audit_open <- FALSE
  }, ignoreInit = TRUE)

  observeEvent(input$auto_resolved_audit_row_click, {
    click <- input$auto_resolved_audit_row_click
    if (is.null(click)) return()
    sample <- as.character(click$sample)[1]
    pos <- suppressWarnings(as.integer(click$position)[1])
    if (!nzchar(sample) || !(sample %in% names(rv$results)) || !is.finite(pos)) return()
    updateTabsetPanel(session, "pipeline_step", selected = "qc")
    current <- as.character(input$inspect_sample)[1]
    if (!identical(current, sample)) {
      rv$auto_resolved_audit_pending_open <- list(sample = sample, position = pos)
      try(updateSelectInput(session, "inspect_sample", selected = sample), silent = TRUE)
      return()
    }
    if (exists("open_peak_review_at", mode = "function")) {
      open_peak_review_at(pos, reopen_shell = TRUE)
    }
  }, ignoreInit = TRUE)

  observe({
    pending <- rv$auto_resolved_audit_pending_open
    if (is.null(pending)) return()
    sid <- as.character(input$inspect_sample)[1]
    if (!identical(sid, as.character(pending$sample)[1])) return()
    pos <- suppressWarnings(as.integer(pending$position)[1])
    isolate({
      rv$auto_resolved_audit_pending_open <- NULL
      if (is.finite(pos) && exists("open_peak_review_at", mode = "function")) {
        open_peak_review_at(pos, reopen_shell = TRUE)
      }
    })
  })

  # Coarse shell mode: stay "active" across queue advances so the action
  # chrome is not remounted (avoids full-page scroll jump on each decision).
  quick_review_shell_mode <- reactive({
    screen <- quick_review_screen()
    if (identical(screen$state, "active")) "active" else as.character(screen$state)[1]
  })

  output$quick_review_header <- renderUI({
    mode <- quick_review_shell_mode()
    if (mode %in% c("trimming_not_started", "trimming_in_progress", "processed_no_reviewable")) {
      return(NULL)
    }
    # Stable shell; counts update in nested outputs without remounting cards.
    tagList(
      uiOutput("qr_header_hint"),
      div(class = "intervention-stat-grid",
        div(class = "summary-card intervention-stat-card",
            div(class = "summary-number", textOutput("qr_stat_decided", inline = TRUE)),
            div(class = "summary-label", "Decided")),
        div(class = "summary-card intervention-stat-card",
            div(class = "summary-number", textOutput("qr_stat_skipped", inline = TRUE)),
            div(class = "summary-label", "Skipped")),
        div(class = "summary-card intervention-stat-card",
            div(class = "summary-number", textOutput("qr_stat_remaining", inline = TRUE)),
            div(class = "summary-label", "Remaining"))
      ),
      tags$details(class = "qr-tech-stats-details",
        tags$summary("Technical triage counts"),
        uiOutput("qr_header_tech_stats")
      )
    )
  })

  output$qr_header_hint <- renderUI({
    st <- pitax_run_site_review_stats(rv$results)
    screen <- quick_review_screen()
    queue_n <- if (identical(screen$state, "active")) screen$queue_n else st$PENDING
    div(class = "compact-hint",
        sprintf("Review counters: decided %d | skipped %d | remaining in queue %d.",
                st$RESOLVED, st$SKIPPED, as.integer(queue_n)))
  })
  output$qr_stat_decided <- renderText({
    as.character(pitax_run_site_review_stats(rv$results)$RESOLVED)
  })
  output$qr_stat_skipped <- renderText({
    as.character(pitax_run_site_review_stats(rv$results)$SKIPPED)
  })
  output$qr_stat_remaining <- renderText({
    screen <- quick_review_screen()
    st <- pitax_run_site_review_stats(rv$results)
    as.character(if (identical(screen$state, "active")) screen$queue_n else st$PENDING)
  })
  output$qr_header_tech_stats <- renderUI({
    st <- pitax_run_site_review_stats(rv$results)
    secondary <- c(
      "RETAINED" = st$RETAINED,
      "AUTO_RESOLVED" = st$AUTO_RESOLVED,
      "PENDING_initial" = st$PENDING_initial,
      "% avoided" = if (is.finite(st$pct_intervention_avoided)) {
        paste0(st$pct_intervention_avoided, "%")
      } else {
        "-"
      }
    )
    div(class = "intervention-stat-grid",
      lapply(names(secondary), function(nm) {
        div(class = "summary-card intervention-stat-card",
            div(class = "summary-number", secondary[[nm]]),
            div(class = "summary-label", nm))
      })
    )
  })

  output$quick_review_body <- renderUI({
    mode <- quick_review_shell_mode()
    if (!identical(mode, "active")) {
      screen <- isolate(quick_review_screen())
      st <- isolate(pitax_run_site_review_stats(rv$results))
      stats_line <- if (mode %in% c("completed", "queue_empty")) {
        sprintf(
          "RESOLVED=%d, SKIPPED(unresolved N)=%d, remaining PENDING=%d. PENDING_initial frozen at %d.",
          st$RESOLVED, st$SKIPPED, st$PENDING, st$PENDING_initial
        )
      } else {
        ""
      }
      icon_nm <- switch(
        mode,
        "completed" = "check",
        "queue_empty" = "check-circle",
        "trimming_in_progress" = "hourglass-half",
        "processed_no_reviewable" = "exclamation-circle",
        "info-circle"
      )
      has_files <- (!is.null(input$ab1_files) && is.data.frame(input$ab1_files) && nrow(input$ab1_files) > 0) ||
        (is.list(isolate(rv$results)) && length(isolate(rv$results)) > 0)
      next_btn <- if (identical(mode, "trimming_not_started")) {
        if (!has_files) {
          actionButton("qr_goto_upload", "Go to Upload", icon = icon("arrow-right"), class = "btn-primary")
        } else {
          actionButton("qr_goto_assign", "Go to Assign", icon = icon("arrow-right"), class = "btn-primary")
        }
      } else {
        actionButton("back_qc_from_review_done", "Back to QC Overview", icon = icon("arrow-left"), class = "btn-primary")
      }
      detail <- if (nzchar(stats_line)) paste(screen$detail, stats_line, sep = " ") else screen$detail
      return(div(class = "panel-box",
        pitax_empty_state(
          title = screen$title,
          detail = detail,
          action = next_btn,
          icon_name = icon_nm
        )
      ))
    }
    # Stable active shell: site text/plot/region update in nested outputs.
    # Action buttons stay mounted so the page does not jump on each decision.
    tagList(
      uiOutput("qr_region_slot"),
      div(class = "panel-box qr-active-site-card", id = "qr_active_site_card",
        uiOutput("qr_site_title"),
        uiOutput("qr_site_hint"),
        div(class = "peak-review-dye-legend qr-dye-legend", `aria-label` = "Trace dye channels",
            span(class = "dye-key dye-a", "A"),
            span(class = "dye-key dye-c", "C"),
            span(class = "dye-key dye-g", "G"),
            span(class = "dye-key dye-t", "T")),
        div(class = "peak-review-yscale-toggle btn-group qr-yscale-toggle", role = "group",
            `aria-label` = "Chromatogram Y scale",
            actionButton("qr_yscale_focus", "Focus Scale",
                         class = "btn-default btn-sm peak-review-yscale-btn"),
            actionButton("qr_yscale_full", "Full Scale",
                         class = "btn-default btn-sm peak-review-yscale-btn")),
        uiOutput("quick_review_plot_slot"),
        div(class = "curation-actions",
          actionButton("qr_confirm", "Confirm original (O)", class = "btn-success"),
          actionButton("qr_A", "A"), actionButton("qr_C", "C"),
          actionButton("qr_G", "G"), actionButton("qr_T", "T"),
          actionButton("qr_N", "N"),
          actionButton("qr_iupac", "IUPAC (I)", class = "btn-info"),
          actionButton("qr_skip", "Skip / Enter", class = "btn-warning"),
          actionButton("qr_prev", "Prev", icon = icon("arrow-left")),
          actionButton("qr_next", "Next", icon = icon("arrow-right"))
        )
      ),
      div(class = "panel-box",
        card_title("Pending queue", "Cross-sample PENDING sites. Selecting a row jumps without saving.", "table"),
        DTOutput("quick_review_queue_table")
      )
    )
  })

  output$qr_site_title <- renderUI({
    job <- quick_review_active_job()
    q <- quick_review_queue()
    cur <- as.integer(rv$quick_review_cursor)[1]
    if (is.null(job) || !nrow(job) || !is.data.frame(q) || !nrow(q) ||
        !is.finite(cur)) {
      return(card_title(
        "No active review item",
        "The PENDING queue changed. Use Back to QC Overview and reopen Quick Review.",
        "info-circle"
      ))
    }
    card_title(
      sprintf("Site %d of %d pending | %s @ %s",
              cur, nrow(q), as.character(job$Sample[1]), as.integer(job$Position[1])),
      "O=confirm original; A/C/G/T/N=assign; I=IUPAC; Enter/S=Skip (stays N, unresolved). Arrows navigate without saving. No loop after the last item.",
      "edit"
    )
  })

  output$qr_site_hint <- renderUI({
    job <- quick_review_active_job()
    if (is.null(job) || !nrow(job)) {
      return(div(class = "compact-hint", "No active PENDING site."))
    }
    art <- if ("Artifact_class" %in% names(job) && !is.na(job$Artifact_class[1]) &&
                nzchar(job$Artifact_class[1])) {
      job$Artifact_class[1]
    } else {
      "n/a"
    }
    div(class = "compact-hint",
        sprintf("Original=%s | Reason=%s | Rule=%s | Artifact=%s | Secondary=%s | Ratio=%s | Q=%s",
                job$Original[1], job$Reason[1], job$Rule[1], art, job$Secondary_base[1],
                signif(job$Ratio[1], 3),
                if (is.finite(job$Quality[1])) job$Quality[1] else "NA (no valid PCON)"))
  })

  output$qr_region_slot <- renderUI({
    job <- quick_review_active_job()
    if (is.null(job) || !nrow(job)) return(NULL)
    sample <- as.character(job$Sample[1])
    pos <- as.integer(job$Position[1])
    r <- rv$results[[sample]]
    cluster_info <- NULL
    if (!is.null(r) && is.data.frame(r$site_review)) {
      lo <- suppressWarnings(as.integer(r$curation$trim_start)[1])
      hi <- suppressWarnings(as.integer(r$curation$trim_end)[1])
      cluster_info <- pitax_cluster_for_position(r$site_review, pos, lo, hi)
    }
    show_region <- !isTRUE(rv$quick_review_expand_individual) &&
      !is.null(cluster_info) && length(cluster_info$positions) > 1L
    if (!show_region) return(NULL)
    cl <- cluster_info$cluster
    degraded <- isTRUE(cluster_info$read_degraded) ||
      (is.list(r$site_review_meta) && isTRUE(r$site_review_meta$read_degraded_hint))
    div(class = "panel-box qr-region-box",
      card_title(
        sprintf("Region cluster %s | %s-%s (%d sites)", cl$Cluster_id[1], cl$Start[1], cl$End[1], cl$N[1]),
        "Regional grouping complements morphology triage. Actions audit each base; bulk confirm of originals is not offered.",
        "layer-group"
      ),
      div(class = "compact-hint",
          sprintf("Artifacts=%s | Suggest trim=%s | Degraded-read hint=%s",
                  if (nzchar(cl$Artifact_mix[1])) cl$Artifact_mix[1] else "n/a",
                  if (isTRUE(cl$Suggest_trim[1])) "yes (cluster near trim end)" else "no",
                  if (degraded) "yes" else "no")),
      div(class = "curation-actions qr-region-actions",
        actionButton("qr_region_skip", "Skip region", class = "btn-warning",
                     title = "Skip every PENDING site in this cluster; stays N / unresolved."),
        actionButton("qr_region_keep_n", "Keep unresolved as N", class = "btn-default",
                     title = "Explicitly keep all cluster sites masked as N (same sequence outcome as Skip region)."),
        if (isTRUE(cl$Suggest_trim[1])) {
          actionButton("qr_region_suggest_trim", "Suggest trim (open Overview)", class = "btn-info",
                       title = "Cluster touches a trim end. Opens QC Overview for left/right trim tools; does not silent-trim.")
        },
        if (degraded) {
          actionButton("qr_region_flag_reseq", "Flag for resequencing", class = "btn-danger",
                       title = "Flag this read as severely degraded. Does not invent bases.")
        },
        actionButton("qr_region_expand", "Expand for individual review", class = "btn-default",
                     title = "Leave cluster mode and review bases one-by-one.")
      )
    )
  })

  observeEvent(input$back_qc_from_review_done, {
    updateTabsetPanel(session, "pipeline_step", selected = "qc")
  }, ignoreInit = TRUE)

  observeEvent(input$qr_goto_assign, {
    updateTabsetPanel(session, "pipeline_step", selected = "rename")
  }, ignoreInit = TRUE)

  observeEvent(input$qr_goto_upload, {
    updateTabsetPanel(session, "pipeline_step", selected = "upload")
  }, ignoreInit = TRUE)

  output$quick_review_queue_table <- renderDT({
    q <- quick_review_queue()
    req(is.data.frame(q), nrow(q) > 0)
    datatable(q, selection = "single", rownames = FALSE,
              options = list(pageLength = 10, scrollX = TRUE, autoWidth = TRUE, dom = "ftip"))
  })

  observeEvent(input$quick_review_queue_table_rows_selected, {
    idx <- input$quick_review_queue_table_rows_selected
    if (!length(idx)) return()
    rv$quick_review_cursor <- as.integer(idx[1])
    rv$quick_review_complete <- FALSE
  }, ignoreInit = TRUE)

  observeEvent(input$qr_yscale_focus, {
    rv$quick_review_yscale <- "focus"
  }, ignoreInit = TRUE)

  observeEvent(input$qr_yscale_full, {
    rv$quick_review_yscale <- "full"
  }, ignoreInit = TRUE)

  # Remount plot under a sample/position/yscale key so a prior chromatogram is
  # never left visible under a newly selected site identity.
  output$quick_review_plot_slot <- renderUI({
    job <- quick_review_active_job()
    if (is.null(job) || nrow(job) != 1L) {
      return(div(class = "pitax-skeleton-panel",
        div(class = "pitax-skeleton-line"),
        div(class = "pitax-skeleton-line short"),
        div(class = "compact-hint", "Select a pending site to load its chromatogram.")
      ))
    }
    sample <- as.character(job$Sample[1])
    pos <- as.integer(job$Position[1])
    yscale <- as.character(rv$quick_review_yscale)[1]
    if (!length(yscale) || is.na(yscale) || !yscale %in% c("focus", "full")) {
      yscale <- "focus"
    }
    if (!is.list(rv$results) || !(sample %in% names(rv$results))) {
      return(div(class = "pitax-skeleton-panel",
        div(class = "pitax-skeleton-line"),
        div(class = "compact-hint", sprintf("Loading %s...", sample))
      ))
    }
    pid <- paste0(
      "qr_local_",
      gsub("[^A-Za-z0-9]+", "_", sample),
      "_", pos, "_", yscale
    )
    local({
      .sample <- sample
      .pos <- pos
      .yscale <- yscale
      output[[pid]] <- renderPlot({
        r <- rv$results[[.sample]]
        req(!is.null(r))
        if (exists("draw_chromatogram_focus_fast", mode = "function")) {
          draw_chromatogram_focus_fast(r, raw_position = .pos, window = 4L, yscale = .yscale)
        } else {
          trace <- r$trace
          peak <- as.integer(r$peak_pos)[.pos]
          req(is.finite(peak), !is.null(trace))
          lo <- max(1L, peak - 40L); hi <- min(nrow(trace), peak + 40L)
          matplot(lo:hi, trace[lo:hi, 1:min(4L, ncol(trace))], type = "l", lty = 1,
                  xlab = "Trace sample", ylab = "Signal",
                  main = paste0(.sample, " @ base ", .pos))
          abline(v = peak, lty = 2)
        }
      })
    })
    plotOutput(pid, height = "320px")
  })

  apply_quick_review_action <- function(action, new_base = NULL) {
    job <- {
      q <- pitax_build_pending_queue(rv$results)
      cur <- suppressWarnings(as.integer(rv$quick_review_cursor)[1])
      if (!is.data.frame(q) || !nrow(q) || !is.finite(cur) || cur < 1L || cur > nrow(q)) return(invisible(NULL))
      q[cur, , drop = FALSE]
    }
    if (is.null(job) || !nrow(job)) return(invisible(NULL))
    sample <- as.character(job$Sample[1])
    pos <- as.integer(job$Position[1])
    r <- rv$results[[sample]]
    if (is.null(r)) return(invisible(NULL))
    settings <- quick_review_settings_for(sample)
    r2 <- tryCatch(
      pitax_site_review_apply_decision(r, pos, action, new_base = new_base, settings = settings),
      error = function(e) {
        showNotification(conditionMessage(e), type = "error", duration = 8)
        NULL
      }
    )
    if (is.null(r2)) return(invisible(NULL))
    rv$quick_review_last_sample <- sample
    # Shared commit path invalidates consensus/BLAST/taxonomy when sequence changes.
    commit_curated_result(sample, r2, paste0("Quick Review: ", action, " @ ", pos))
    advance_quick_review()
    invisible(NULL)
  }

  observeEvent(input$qr_confirm, { apply_quick_review_action("O") }, ignoreInit = TRUE)
  observeEvent(input$qr_A, { apply_quick_review_action("A") }, ignoreInit = TRUE)
  observeEvent(input$qr_C, { apply_quick_review_action("C") }, ignoreInit = TRUE)
  observeEvent(input$qr_G, { apply_quick_review_action("G") }, ignoreInit = TRUE)
  observeEvent(input$qr_T, { apply_quick_review_action("T") }, ignoreInit = TRUE)
  observeEvent(input$qr_N, { apply_quick_review_action("N") }, ignoreInit = TRUE)
  observeEvent(input$qr_skip, { apply_quick_review_action("SKIP") }, ignoreInit = TRUE)

  quick_review_active_cluster <- function() {
    job <- {
      q <- pitax_build_pending_queue(rv$results)
      cur <- suppressWarnings(as.integer(rv$quick_review_cursor)[1])
      if (!is.data.frame(q) || !nrow(q) || !is.finite(cur) || cur < 1L || cur > nrow(q)) return(NULL)
      q[cur, , drop = FALSE]
    }
    if (is.null(job) || !nrow(job)) return(NULL)
    sample <- as.character(job$Sample[1])
    pos <- as.integer(job$Position[1])
    r <- rv$results[[sample]]
    if (is.null(r) || !is.data.frame(r$site_review)) return(NULL)
    lo <- suppressWarnings(as.integer(r$curation$trim_start)[1])
    hi <- suppressWarnings(as.integer(r$curation$trim_end)[1])
    info <- pitax_cluster_for_position(r$site_review, pos, lo, hi)
    if (is.null(info)) return(NULL)
    info$sample <- sample
    info
  }

  apply_quick_review_region <- function(action) {
    info <- quick_review_active_cluster()
    if (is.null(info) || !length(info$positions)) {
      showNotification("No PENDING cluster for regional action.", type = "warning", duration = 5)
      return(invisible(NULL))
    }
    sample <- info$sample
    r <- rv$results[[sample]]
    settings <- quick_review_settings_for(sample)
    r2 <- tryCatch(
      pitax_site_review_apply_region(r, info$positions, action, settings = settings),
      error = function(e) {
        showNotification(conditionMessage(e), type = "error", duration = 8)
        NULL
      }
    )
    if (is.null(r2)) return(invisible(NULL))
    rv$quick_review_last_sample <- sample
    rv$quick_review_expand_individual <- FALSE
    commit_curated_result(sample, r2, paste0("Quick Review region: ", action))
    sync_quick_review_cursor()
    invisible(NULL)
  }

  observeEvent(input$qr_region_skip, {
    apply_quick_review_region("SKIP_REGION")
  }, ignoreInit = TRUE)
  observeEvent(input$qr_region_keep_n, {
    apply_quick_review_region("KEEP_N")
  }, ignoreInit = TRUE)
  observeEvent(input$qr_region_flag_reseq, {
    apply_quick_review_region("FLAG_RESEQUENCE")
    showNotification("Read flagged for resequencing (audit logged).", type = "message", duration = 6)
  }, ignoreInit = TRUE)
  observeEvent(input$qr_region_expand, {
    rv$quick_review_expand_individual <- TRUE
    showNotification("Expanded to individual base review for this cluster.", type = "message", duration = 5)
  }, ignoreInit = TRUE)
  observeEvent(input$qr_region_suggest_trim, {
    info <- quick_review_active_cluster()
    if (is.null(info)) return()
    sample <- info$sample
    if (exists("updateSelectInput", mode = "function")) {
      try(updateSelectInput(session, "inspect_sample", selected = sample), silent = TRUE)
    }
    updateTabsetPanel(session, "pipeline_step", selected = "qc")
    showNotification(
      "Cluster touches a trim end. Use left/right trim tools on QC Overview for this sample. No silent trim was applied.",
      type = "message", duration = 10
    )
  }, ignoreInit = TRUE)
  observeEvent(input$qr_iupac, {
    job <- quick_review_active_job()
    if (is.null(job) || !nrow(job)) return()
    code <- iupac_for_pair(job$Original[1], job$Secondary_base[1])
    if (is.na(code) || !nzchar(code)) {
      showNotification("No two-base IUPAC code available for this site.", type = "warning", duration = 6)
      return()
    }
    apply_quick_review_action("I", new_base = code)
  }, ignoreInit = TRUE)

  observeEvent(input$qr_prev, {
    cur <- suppressWarnings(as.integer(rv$quick_review_cursor)[1])
    if (is.finite(cur) && cur > 1L) {
      rv$quick_review_cursor <- cur - 1L
      rv$quick_review_complete <- FALSE
    }
  }, ignoreInit = TRUE)

  observeEvent(input$qr_next, {
    q <- quick_review_queue()
    cur <- suppressWarnings(as.integer(rv$quick_review_cursor)[1])
    if (!is.data.frame(q) || !nrow(q) || !is.finite(cur)) return()
    if (cur >= nrow(q)) {
      # Navigate-only at end: complete, do not wrap.
      rv$quick_review_complete <- TRUE
    } else {
      rv$quick_review_cursor <- cur + 1L
    }
  }, ignoreInit = TRUE)

  observeEvent(input$quick_review_hotkey, {
    hk <- input$quick_review_hotkey
    if (is.null(hk) || is.null(hk$key)) return()
    key <- as.character(hk$key)[1]
    if (identical(key, "PREV")) {
      cur <- suppressWarnings(as.integer(rv$quick_review_cursor)[1])
      if (is.finite(cur) && cur > 1L) {
        rv$quick_review_cursor <- cur - 1L
        rv$quick_review_complete <- FALSE
      }
      return()
    }
    if (identical(key, "NEXT")) {
      q <- pitax_build_pending_queue(rv$results)
      cur <- suppressWarnings(as.integer(rv$quick_review_cursor)[1])
      if (is.data.frame(q) && nrow(q) && is.finite(cur) && cur < nrow(q)) {
        rv$quick_review_cursor <- cur + 1L
      } else {
        rv$quick_review_complete <- TRUE
      }
      return()
    }
    if (identical(key, "ENTER") || identical(key, "S")) {
      apply_quick_review_action("SKIP")
      return()
    }
    if (identical(key, "I")) {
      job <- {
        q <- pitax_build_pending_queue(rv$results)
        cur <- suppressWarnings(as.integer(rv$quick_review_cursor)[1])
        if (!is.data.frame(q) || !nrow(q) || !is.finite(cur) || cur > nrow(q)) NULL else q[cur, , drop = FALSE]
      }
      if (is.null(job)) return()
      code <- iupac_for_pair(job$Original[1], job$Secondary_base[1])
      if (is.na(code) || !nzchar(code)) {
        showNotification("No two-base IUPAC code available for this site.", type = "warning", duration = 6)
        return()
      }
      apply_quick_review_action("I", new_base = code)
      return()
    }
    if (key %in% c("O", "A", "C", "G", "T", "N")) {
      apply_quick_review_action(key)
    }
  }, ignoreInit = TRUE)

  observeEvent(input$quick_review_undo, {
    sample <- as.character(rv$quick_review_last_sample)[1]
    if (!nzchar(sample) || !(sample %in% names(rv$results))) {
      # Fall back to inspect_sample if set.
      sample <- as.character(input$inspect_sample)[1]
    }
    if (!nzchar(sample) || !(sample %in% names(rv$results))) {
      showNotification("No sample context for Undo.", type = "warning", duration = 5)
      return()
    }
    settings <- quick_review_settings_for(sample)
    ans <- curation_undo(rv$results[[sample]], settings)
    if (!isTRUE(ans$changed)) {
      showNotification("Nothing to undo for this sample.", type = "message", duration = 4)
      return()
    }
    # Best-effort: restore site_review state is not fully reversed from audit alone;
    # re-sync Final from curated calls for touched positions when possible.
    ans$result <- pitax_resync_site_review_states(ans$result)
    commit_curated_result(sample, ans$result, paste0("Undo: ", ans$label))
    sync_quick_review_cursor()
  }, ignoreInit = TRUE)

  observeEvent(input$quick_review_redo, {
    sample <- as.character(rv$quick_review_last_sample)[1]
    if (!nzchar(sample) || !(sample %in% names(rv$results))) {
      sample <- as.character(input$inspect_sample)[1]
    }
    if (!nzchar(sample) || !(sample %in% names(rv$results))) {
      showNotification("No sample context for Redo.", type = "warning", duration = 5)
      return()
    }
    settings <- quick_review_settings_for(sample)
    ans <- curation_redo(rv$results[[sample]], settings)
    if (!isTRUE(ans$changed)) {
      showNotification("Nothing to redo for this sample.", type = "message", duration = 4)
      return()
    }
    ans$result <- pitax_resync_site_review_states(ans$result)
    commit_curated_result(sample, ans$result, paste0("Redo: ", ans$label))
    sync_quick_review_cursor()
  }, ignoreInit = TRUE)

  # Explicit rebuild for legacy projects - never silent on load.
  observeEvent(input$rebuild_site_decisions_preview, {
    if (!length(rv$results)) {
      showNotification("No trimmed reads available.", type = "warning", duration = 6)
      return()
    }
    preview <- lapply(names(rv$results), function(nm) {
      r <- rv$results[[nm]]
      old_seq <- if (!is.null(r$seq)) as.character(r$seq) else ""
      trial <- tryCatch(
        pitax_apply_site_decisions(r, settings = settings_for_result(r), commit_audit = FALSE),
        error = function(e) e
      )
      if (inherits(trial, "error")) {
        return(data.frame(Sample = nm, Status = "ERROR", Detail = conditionMessage(trial),
                          Old_len = nchar(old_seq), New_len = NA_integer_, Seq_changed = NA,
                          PENDING = NA_integer_, stringsAsFactors = FALSE))
      }
      new_seq <- if (!is.null(trial$seq)) as.character(trial$seq) else ""
      st <- pitax_site_review_stats(trial$site_review, trial$site_review_meta)
      eng <- if (is.list(trial$site_review_meta) && !is.null(trial$site_review_meta$engine)) {
        as.character(trial$site_review_meta$engine)[1]
      } else {
        NA_character_
      }
      data.frame(
        Sample = nm, Status = "OK", Detail = "", Engine = eng,
        Old_len = nchar(old_seq), New_len = nchar(new_seq),
        Seq_changed = !identical(old_seq, new_seq),
        PENDING = st$PENDING_initial,
        AUTO_RESOLVED = st$AUTO_RESOLVED_initial,
        RETAINED = st$RETAINED_initial,
        stringsAsFactors = FALSE
      )
    })
    pdf <- do.call(rbind, preview)
    n_changed <- sum(isTRUE(pdf$Seq_changed) | pdf$Seq_changed %in% TRUE, na.rm = TRUE)
    rv$site_decision_rebuild_preview <- pdf
    showModal(modalDialog(
      title = "Rebuild site decisions?",
      div(
        p("This explicitly rebuilds per-site triage and may change approved curated sequences (N-masking PENDING sites). Downstream consensus, BLAST and taxonomy for affected reads will be invalidated."),
        p("Engine follows current Assay settings (v1 intensity triage or opt-in v2 morphology-aware). Default remains v1 until validated."),
        p(strong(sprintf("%d of %d reads would change sequence.", n_changed, nrow(pdf)))),
        DT::datatable(pdf, rownames = FALSE, options = list(pageLength = 8, scrollX = TRUE, autoWidth = TRUE, dom = "tip"))
      ),
      footer = tagList(
        modalButton("Cancel"),
        actionButton("rebuild_site_decisions_confirm", "Rebuild and apply", class = "btn-danger")
      ),
      size = "l", easyClose = FALSE
    ))
  }, ignoreInit = TRUE)

  observeEvent(input$rebuild_site_decisions_confirm, {
    removeModal()
    ids <- names(rv$results)
    withProgress(message = "Rebuilding site decisions", value = 0, {
      for (i in seq_along(ids)) {
        nm <- ids[i]
        incProgress(1 / length(ids), detail = nm)
        r <- rv$results[[nm]]
        settings <- settings_for_result(r)
        r2 <- tryCatch(
          pitax_apply_site_decisions(r, settings = settings, commit_audit = TRUE),
          error = function(e) {
            showNotification(paste0(nm, ": ", conditionMessage(e)), type = "error", duration = 8)
            NULL
          }
        )
        if (!is.null(r2)) {
          commit_curated_result(nm, r2, "Explicit site-decision rebuild")
        }
      }
    })
    showNotification("Site decisions rebuilt for confirmed reads.", type = "message", duration = 6)
    sync_quick_review_cursor()
  }, ignoreInit = TRUE)
