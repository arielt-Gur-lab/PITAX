  # ---------------- Quick Review Wizard (run-wide PENDING queue) ----------------
  # Shares curation / audit / Undo-Redo with advanced sample inspection via
  # commit_curated_result + pitax_site_review_apply_decision / curation_undo.

  rv$quick_review_cursor <- 0L
  rv$quick_review_pass_deferred <- character()
  rv$quick_review_complete <- FALSE
  rv$quick_review_last_sample <- ""
  rv$quick_review_yscale <- "focus"

  quick_review_settings_for <- function(sample) {
    r <- rv$results[[sample]]
    if (is.null(r)) return(NULL)
    if (exists("settings_for_result", mode = "function")) settings_for_result(r) else r$processing_settings
  }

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

  sync_quick_review_cursor <- function() {
    q <- pitax_build_pending_queue(rv$results)
    if (!is.data.frame(q) || !nrow(q)) {
      rv$quick_review_cursor <- 0L
      rv$quick_review_complete <- TRUE
      return(invisible(NULL))
    }
    cur <- suppressWarnings(as.integer(rv$quick_review_cursor)[1])
    if (!is.finite(cur) || cur < 1L) cur <- 1L
    if (cur > nrow(q)) {
      # Do not wrap - mark complete.
      rv$quick_review_complete <- TRUE
      rv$quick_review_cursor <- nrow(q)
    } else {
      rv$quick_review_complete <- FALSE
      rv$quick_review_cursor <- cur
    }
    invisible(NULL)
  }

  advance_quick_review <- function() {
    q <- pitax_build_pending_queue(rv$results)
    if (!is.data.frame(q) || !nrow(q)) {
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
      rv$quick_review_cursor <- nrow(q)
    } else {
      rv$quick_review_cursor <- cur
      rv$quick_review_complete <- FALSE
    }
    invisible(NULL)
  }

  observeEvent(input$open_quick_review, {
    q <- pitax_build_pending_queue(rv$results)
    rv$quick_review_cursor <- if (nrow(q)) 1L else 0L
    rv$quick_review_complete <- !nrow(q)
    workflow_mark_unlocked("qc", "qc_review")
    updateTabsetPanel(session, "pipeline_step", selected = "qc_review")
  }, ignoreInit = TRUE)

  observeEvent(input$to_quick_review, {
    q <- pitax_build_pending_queue(rv$results)
    rv$quick_review_cursor <- if (nrow(q)) 1L else 0L
    rv$quick_review_complete <- !nrow(q)
    workflow_mark_unlocked("qc", "qc_review")
    updateTabsetPanel(session, "pipeline_step", selected = "qc_review")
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
    vals <- c(
      "RETAINED" = st$RETAINED,
      "AUTO_RESOLVED" = st$AUTO_RESOLVED,
      "PENDING" = st$PENDING,
      "RESOLVED" = st$RESOLVED,
      "SKIPPED" = st$SKIPPED,
      "PENDING_initial" = st$PENDING_initial,
      "% avoided" = if (is.finite(st$pct_intervention_avoided)) {
        paste0(st$pct_intervention_avoided, "%")
      } else {
        "-"
      }
    )
    tip <- "% avoided = AUTO_RESOLVED_initial / (AUTO_RESOLVED_initial + PENDING_initial). RETAINED is counted separately and is never folded into AUTO_RESOLVED. PENDING_initial is frozen at end of automation."
    tagList(
      div(class = "compact-hint intervention-stat-tip", tip),
      div(class = "intervention-stat-grid",
        lapply(names(vals), function(nm) {
          div(class = "summary-card intervention-stat-card",
              div(class = "summary-number", vals[[nm]]),
              div(class = "summary-label", nm))
        })
      )
    )
  })

  output$quick_review_header <- renderUI({
    st <- pitax_run_site_review_stats(rv$results)
    vals <- c(
      "RETAINED" = st$RETAINED,
      "AUTO_RESOLVED" = st$AUTO_RESOLVED,
      "PENDING" = st$PENDING,
      "RESOLVED" = st$RESOLVED,
      "SKIPPED" = st$SKIPPED,
      "PENDING_initial" = st$PENDING_initial,
      "% avoided" = if (is.finite(st$pct_intervention_avoided)) {
        paste0(st$pct_intervention_avoided, "%")
      } else {
        "-"
      }
    )
    div(class = "intervention-stat-grid",
      lapply(names(vals), function(nm) {
        div(class = "summary-card intervention-stat-card",
            div(class = "summary-number", vals[[nm]]),
            div(class = "summary-label", nm))
      })
    )
  })

  output$quick_review_body <- renderUI({
    if (isTRUE(rv$quick_review_complete) || !nrow(quick_review_queue())) {
      st <- pitax_run_site_review_stats(rv$results)
      return(div(class = "panel-box",
        card_title("Quick Review complete", "Queue finished - no wrap back to the start.", "check"),
        div(class = "compact-hint",
            sprintf("RESOLVED=%d, SKIPPED(unresolved N)=%d, remaining PENDING=%d. PENDING_initial frozen at %d.",
                    st$RESOLVED, st$SKIPPED, st$PENDING, st$PENDING_initial)),
        div(class = "curation-toolbar",
          actionButton("back_qc_from_review_done", "Back to QC Overview", icon = icon("arrow-left"), class = "btn-primary")
        )
      ))
    }
    job <- quick_review_active_job()
    if (is.null(job) || !nrow(job)) {
      return(div(class = "panel-box", "No active review item."))
    }
    q <- quick_review_queue()
    cur <- as.integer(rv$quick_review_cursor)[1]
    tagList(
      div(class = "panel-box",
        card_title(
          sprintf("Site %d of %d pending | %s @ %s", cur, nrow(q), job$Sample[1], job$Position[1]),
          "O=confirm original; A/C/G/T/N=assign; I=IUPAC; Enter/S=Skip (stays N, unresolved). Arrows navigate without saving. No loop after the last item.",
          "edit"
        ),
        div(class = "compact-hint",
            sprintf("Original=%s | Reason=%s | Rule=%s | Secondary=%s | Ratio=%s | Q=%s",
                    job$Original[1], job$Reason[1], job$Rule[1], job$Secondary_base[1],
                    signif(job$Ratio[1], 3),
                    if (is.finite(job$Quality[1])) job$Quality[1] else "NA (no valid PCON)")),
        # Dye key outside the plot (same as Guided Review) so A/C/G/T
        # colors never cover called bases when the panel is compact.
        div(class = "peak-review-dye-legend qr-dye-legend", `aria-label` = "Trace dye channels",
            span(class = "dye-key dye-a", "A"),
            span(class = "dye-key dye-c", "C"),
            span(class = "dye-key dye-g", "G"),
            span(class = "dye-key dye-t", "T")),
        # Display-only Y-axis mode, same semantics as Guided Review:
        # Focus resists outlier spikes; Full restores absolute local max.
        div(class = "peak-review-yscale-toggle btn-group qr-yscale-toggle", role = "group",
            `aria-label` = "Chromatogram Y scale",
            actionButton("qr_yscale_focus", "Focus Scale",
                         class = "btn-default btn-sm peak-review-yscale-btn"),
            actionButton("qr_yscale_full", "Full Scale",
                         class = "btn-default btn-sm peak-review-yscale-btn")),
        plotOutput("quick_review_local_plot", height = "320px"),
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

  observeEvent(input$back_qc_from_review_done, {
    updateTabsetPanel(session, "pipeline_step", selected = "qc")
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

  output$quick_review_local_plot <- renderPlot({
    job <- quick_review_active_job()
    req(!is.null(job), nrow(job) == 1L)
    sample <- as.character(job$Sample[1])
    pos <- as.integer(job$Position[1])
    r <- rv$results[[sample]]
    req(!is.null(r))
    yscale <- as.character(rv$quick_review_yscale)[1]
    if (!length(yscale) || is.na(yscale) || !yscale %in% c("focus", "full")) {
      yscale <- "focus"
    }
    if (exists("draw_chromatogram_focus_fast", mode = "function")) {
      draw_chromatogram_focus_fast(r, raw_position = pos, window = 4L, yscale = yscale)
    } else {
      trace <- r$trace
      peak <- as.integer(r$peak_pos)[pos]
      req(is.finite(peak), !is.null(trace))
      lo <- max(1L, peak - 40L); hi <- min(nrow(trace), peak + 40L)
      matplot(lo:hi, trace[lo:hi, 1:min(4L, ncol(trace))], type = "l", lty = 1,
              xlab = "Trace sample", ylab = "Signal",
              main = paste0(sample, " @ base ", pos))
      abline(v = peak, lty = 2)
    }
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
      data.frame(
        Sample = nm, Status = "OK", Detail = "",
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
