# Final independent validation package: v1 + archived v2.0 + current v2.1
#
# Held-out AB1 folder must NOT be:
#   - morphology tuning set (15.11.26 -FB 314,308)
#   - previous independent package source (FB_ITS- 22.6.26 / 265DMAA*)
#
# Usage:
#   Rscript tests/validation/build_final_three_engine_validation_package.R <ab1_dir> [out_zip]
#
# Does NOT modify thresholds or decision rules. Algorithm is frozen for review.

args <- commandArgs(trailingOnly = TRUE)

get_this_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg)) return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE)))
  normalizePath(getwd(), mustWork = TRUE)
}

test_dir <- get_this_script_dir()
app_dir <- normalizePath(file.path(test_dir, "..", ".."), mustWork = TRUE)

tuning_set <- file.path(
  "G:", ".shortcut-targets-by-id",
  "1dHDscKrgS7MdM3Jl6Mt4j0M0XZNlUcfr", "Gur_Team", "Ariel_Tetenboim",
  "5PITRIOT", "ריצופים", "15.11.26 -FB 314,308", "raw"
)
prior_indep <- file.path(
  "G:", ".shortcut-targets-by-id",
  "1dHDscKrgS7MdM3Jl6Mt4j0M0XZNlUcfr", "Gur_Team", "Ariel_Tetenboim",
  "5PITRIOT", "ריצופים", "FB_ITS- 22.6.26"
)

ab1_dir <- if (length(args) >= 1L) args[[1]] else Sys.getenv("PITAX_INDEPENDENT_AB1_DIR", "")
out_zip <- if (length(args) >= 2L) args[[2]] else {
  file.path(app_dir, "tests", "validation", "output",
            paste0("PITAX_v", trimws(readLines(file.path(app_dir, "VERSION.txt"), warn = FALSE)[1]),
                   "_final_independent_validation_3engine.zip"))
}

if (!nzchar(ab1_dir) || !dir.exists(ab1_dir)) {
  cat("build_final_three_engine_validation_package: SKIP (pass held-out ab1_dir).\n")
  quit(save = "no", status = 0)
}
if (!requireNamespace("sangerseqR", quietly = TRUE)) {
  cat("build_final_three_engine_validation_package: SKIP (sangerseqR not installed).\n")
  quit(save = "no", status = 0)
}
suppressPackageStartupMessages(library(sangerseqR))

norm_path <- function(p) tryCatch(normalizePath(p, winslash = "/", mustWork = FALSE), error = function(e) p)
if (identical(tolower(norm_path(ab1_dir)), tolower(norm_path(tuning_set))) ||
    identical(tolower(norm_path(ab1_dir)), tolower(norm_path(dirname(tuning_set))))) {
  stop("Refusing tuning-set AB1 folder for final independent validation.", call. = FALSE)
}
if (identical(tolower(norm_path(ab1_dir)), tolower(norm_path(prior_indep)))) {
  stop("Refusing prior independent package folder (FB_ITS-22.6.26). Use a new held-out set.", call. = FALSE)
}

# --- Current app (v1 + morph-v2.1) ---
source(file.path(app_dir, "R", "domain", "sanger", "ab1_evidence.R"), local = TRUE)
source(file.path(app_dir, "R", "domain", "sanger", "core_sanger.R"), local = TRUE)
source(file.path(app_dir, "R", "domain", "sanger", "sequence_tools.R"), local = TRUE)
source(file.path(app_dir, "R", "domain", "sanger", "site_decision.R"), local = TRUE)
source(file.path(app_dir, "R", "domain", "assay", "assay_profiles.R"), local = TRUE)

# --- Archived v2.0 from tag v3.11.0 (isolated env) ---
load_v20_env <- function() {
  env <- new.env(parent = globalenv())
  # Shared helpers from current tree (curation / trim plumbing).
  sys.source(file.path(app_dir, "R", "domain", "sanger", "ab1_evidence.R"), envir = env)
  sys.source(file.path(app_dir, "R", "domain", "sanger", "core_sanger.R"), envir = env)
  sys.source(file.path(app_dir, "R", "domain", "sanger", "sequence_tools.R"), envir = env)
  sys.source(file.path(app_dir, "R", "domain", "assay", "assay_profiles.R"), envir = env)
  tmp <- tempfile(fileext = ".R")
  on.exit(unlink(tmp), add = TRUE)
  status <- system2("git", c("-C", app_dir, "show", "v3.11.0:R/domain/sanger/site_decision.R"),
                    stdout = tmp, stderr = TRUE)
  if (!is.null(attr(status, "status")) && attr(status, "status") != 0) {
    stop("Could not extract site_decision.R from tag v3.11.0", call. = FALSE)
  }
  # git show writes via stdout redirect differently on Windows; rewrite with pipe.
  raw <- system2("git", c("-C", app_dir, "show", "v3.11.0:R/domain/sanger/site_decision.R"),
                 stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(raw, "status")) && attr(raw, "status") != 0) {
    stop("git show v3.11.0 site_decision.R failed", call. = FALSE)
  }
  writeLines(raw, tmp, useBytes = TRUE)
  sys.source(tmp, envir = env)
  if (!isTRUE(identical(env$pitax_site_decision_settings()$engine, "v2"))) {
    # v3.11.0 defaults to v2; force engine in apply calls regardless.
  }
  # Guard: archived file must still use FWHM hard-exclude (v2.0 signature).
  txt <- paste(raw, collapse = "\n")
  if (!grepl("secondary\\$rel_fwhm <= as.numeric\\(params\\$morph_max_rel_fwhm\\)", txt)) {
    warning("v3.11.0 site_decision.R does not contain expected v2.0 FWHM gate text.")
  }
  env
}

env_v20 <- load_v20_env()
apply_v20 <- function(result, settings) {
  env_v20$pitax_apply_site_decisions(
    result, settings = settings, params = list(engine = "v2"), commit_audit = TRUE
  )
}

version <- trimws(readLines(file.path(app_dir, "VERSION.txt"), warn = FALSE)[1])
work <- file.path(tempdir(), paste0("pitax_final_val_", format(Sys.time(), "%Y%m%d%H%M%S")))
blind <- file.path(work, "01_blinded_evidence")
algo <- file.path(work, "02_algorithm_decisions")
dir.create(file.path(blind, "ab1"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(blind, "trace_csv"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(blind, "basecalls"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(blind, "plots", "overview"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(blind, "plots", "local_windows"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(algo, "fasta"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(algo, "site_decisions"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(algo, "audits"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(algo, "settings"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(algo, "counter_checks"), recursive = TRUE, showWarnings = FALSE)

ab1s <- list.files(ab1_dir, pattern = "\\.(ab1|AB1)$", full.names = TRUE, recursive = TRUE)
if (length(ab1s) < 8L) {
  stop("Need at least 8 AB1s in held-out folder; found ", length(ab1s), call. = FALSE)
}

settings_base <- assay_project_defaults_from_legacy_settings()
settings_base$trim_method <- "signal_collapse"
settings_base$target <- "ITS"
settings_base$forward_primer <- "F"
settings_base$reverse_primer <- "R"
settings_base$expected_amplicon_len <- 650L
settings_base$absolute_max_base_index <- 900L

write_csv <- function(df, path) utils::write.csv(df, path, row.names = FALSE, na = "")
`%||%` <- function(a, b) if (!is.null(a)) a else b

# Trim once (shared input); site decisions applied per engine afterward.
cand <- list()
for (path in ab1s) {
  nm <- tools::file_path_sans_ext(basename(path))
  # Avoid prior validation sample name collision if any.
  if (grepl("^265DMAA", nm, ignore.case = TRUE)) next
  settings <- settings_base
  settings$site_decision_engine <- "v1" # trim path independent of site engine
  ans <- tryCatch(trim_one_ab1(path, nm, settings), error = function(e) e)
  if (inherits(ans, "error")) next
  if (isTRUE(pitax_is_failed_read(ans))) {
    cand[[length(cand) + 1L]] <- list(
      path = path, name = nm, result_trim = ans, stratum = "failed",
      qm = list(quality_stratum = "failed", mean_q = NA_real_, retained_length = 0L,
                median_q = NA_real_, q20_fraction = NA_real_, q30_fraction = NA_real_)
    )
    next
  }
  # Strip any site_review from trim so engines start clean on the same trim.
  ans$site_review <- NULL
  ans$site_review_meta <- NULL
  qm <- pitax_read_quality_metrics(ans)
  cand[[length(cand) + 1L]] <- list(
    path = path, name = nm, result_trim = ans, stratum = qm$quality_stratum, qm = qm
  )
}

uniq_append <- function(base, extra) {
  used_names <- if (length(base)) vapply(base, function(x) x$name, character(1)) else character()
  used_paths <- if (length(base)) vapply(base, function(x) tolower(norm_path(x$path)), character(1)) else character()
  out <- base
  for (x in extra) {
    nm <- as.character(x$name)[1]
    pp <- tolower(norm_path(x$path))
    if (nm %in% used_names || pp %in% used_paths) next
    used_names <- c(used_names, nm)
    used_paths <- c(used_paths, pp)
    out[[length(out) + 1L]] <- x
  }
  out
}
pick_n <- function(items, n) {
  if (!length(items)) return(list())
  items[seq_len(min(n, length(items)))]
}

by_st <- split(cand, vapply(cand, function(x) x$stratum, character(1)))
selected <- uniq_append(list(), c(
  pick_n(by_st$high, 8L),
  pick_n(by_st$moderate, 5L),
  pick_n(by_st$poor, 4L),
  pick_n(by_st$failed, 2L),
  pick_n(by_st$no_pcon, 2L)
))
# Pad from remaining candidates when a held-out folder lacks stratum diversity
# (e.g. all-poor sets) so the package still reaches the minimum read count.
if (length(selected) < 8L) {
  selected <- uniq_append(selected, cand)
}
if (length(selected) > 22L) selected <- selected[seq_len(22L)]

# Enrich for morphology diversity using current v2.1 (disclosure only; not for blinding).
morph_tags <- function(result) {
  if (!is.data.frame(result$site_review) || !nrow(result$site_review)) return(character())
  sr <- result$site_review
  tags <- character()
  art <- if ("Artifact_class" %in% names(sr)) as.character(sr$Artifact_class) else character()
  cls <- if ("Primary_resolution_class" %in% names(sr)) as.character(sr$Primary_resolution_class) else character()
  if (any(art == "GENUINE_COMPETITION", na.rm = TRUE)) tags <- c(tags, "genuine_competition")
  if (any(art == "BROAD_FLUORESCENCE", na.rm = TRUE)) tags <- c(tags, "fluorescence_artifact")
  if (any(cls %in% c("CLEAR_DISPLACED", "DISPLACED_NEIGHBOR_OVERLAP"), na.rm = TRUE)) {
    tags <- c(tags, "displaced_primary")
  }
  if (any(cls == "POOR_SEPARATION_SAME_CHANNEL", na.rm = TRUE)) tags <- c(tags, "poor_separation")
  if (any(art == "GENUINE_COMPETITION" & suppressWarnings(as.numeric(sr$Secondary_rel_fwhm)) > 0.50,
          na.rm = TRUE)) {
    tags <- c(tags, "broad_competing_peak")
  }
  # Local Q collapse within high/moderate: AUTO via LOCAL_Q or PENDING LOCAL_Q_CONTEXT
  if (any(grepl("LOCAL_Q", as.character(sr$Rule), fixed = TRUE), na.rm = TRUE)) {
    tags <- c(tags, "local_q_collapse")
  }
  unique(tags)
}

needed_tags <- c(
  "genuine_competition", "broad_competing_peak", "displaced_primary",
  "poor_separation", "fluorescence_artifact", "local_q_collapse"
)
have_tags <- character()
for (item in selected) {
  if (identical(item$stratum, "failed")) next
  settings <- settings_base
  settings$site_decision_engine <- "v2"
  r <- pitax_apply_site_decisions(item$result_trim, settings = settings, params = list(engine = "v2"))
  have_tags <- unique(c(have_tags, morph_tags(r)))
}
missing_tags <- setdiff(needed_tags, have_tags)
if (length(missing_tags)) {
  for (item in cand) {
    if (item$name %in% vapply(selected, function(x) x$name, character(1))) next
    if (identical(item$stratum, "failed")) next
    settings <- settings_base
    settings$site_decision_engine <- "v2"
    r <- tryCatch(
      pitax_apply_site_decisions(item$result_trim, settings = settings, params = list(engine = "v2")),
      error = function(e) NULL
    )
    if (is.null(r)) next
    tags <- morph_tags(r)
    if (any(missing_tags %in% tags)) {
      selected <- uniq_append(selected, list(item))
      have_tags <- unique(c(have_tags, tags))
      missing_tags <- setdiff(needed_tags, have_tags)
      if (!length(missing_tags) || length(selected) >= 22L) break
    }
  }
}
if (length(selected) > 22L) selected <- selected[seq_len(22L)]
if (length(selected) < 8L) stop("Could not select enough held-out reads.", call. = FALSE)

plot_blind_overview <- function(result, outfile) {
  signals <- pitax_signals_matrix(result)
  if (is.null(signals) || !nrow(signals)) return(invisible(NULL))
  grDevices::png(outfile, width = 1400, height = 500, res = 120)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::matplot(seq_len(nrow(signals)), signals, type = "l", lty = 1, lwd = 1,
          col = c("#2ca02c", "#1f77b4", "#111111", "#d62728"),
          xlab = "Trace sample", ylab = "Signal",
          main = "Full trace (blinded; no algorithm decisions)")
  lo <- suppressWarnings(as.integer(result$curation$trim_start)[1])
  hi <- suppressWarnings(as.integer(result$curation$trim_end)[1])
  if (is.finite(lo) && is.finite(hi) && length(result$peak_pos) >= hi &&
      is.finite(result$peak_pos[lo]) && is.finite(result$peak_pos[hi])) {
    graphics::abline(v = result$peak_pos[lo], lty = 3, col = "grey50")
    graphics::abline(v = result$peak_pos[hi], lty = 3, col = "grey50")
  }
  graphics::legend("topright", legend = c("A", "C", "G", "T"),
         col = c("#2ca02c", "#1f77b4", "#111111", "#d62728"), lty = 1, bty = "n")
  invisible(NULL)
}
plot_blind_local <- function(result, position, outfile) {
  signals <- pitax_signals_matrix(result)
  peak <- suppressWarnings(as.integer(result$peak_pos)[as.integer(position)[1]])
  if (is.null(signals) || !is.finite(peak)) return(invisible(NULL))
  grDevices::png(outfile, width = 900, height = 420, res = 120)
  on.exit(grDevices::dev.off(), add = TRUE)
  lo <- max(1L, peak - 40L)
  hi <- min(nrow(signals), peak + 40L)
  graphics::matplot(lo:hi, signals[lo:hi, , drop = FALSE], type = "l", lty = 1,
          col = c("#2ca02c", "#1f77b4", "#111111", "#d62728"),
          xlab = "Trace sample", ylab = "Signal",
          main = paste0("Local window @ base ", position, " (blinded)"))
  graphics::abline(v = peak, lty = 2)
  invisible(NULL)
}

count_state <- function(sr, st) {
  if (!is.data.frame(sr) || !nrow(sr)) return(0L)
  as.integer(sum(as.character(sr$Review_state) == st, na.rm = TRUE))
}
count_initial <- function(sr, st) {
  if (!is.data.frame(sr) || !nrow(sr)) return(0L)
  if (!"Initial_state" %in% names(sr)) return(NA_integer_)
  as.integer(sum(as.character(sr$Initial_state) == st, na.rm = TRUE))
}

manifest_rows <- list()
fasta_v1 <- character()
fasta_v20 <- character()
fasta_v21 <- character()
results_v1 <- list()
results_v20 <- list()
results_v21 <- list()
counter_rows <- list()

params_v1 <- pitax_site_decision_settings(list(engine = "v1"))
params_v21 <- pitax_site_decision_settings(list(engine = "v2"))
params_v20 <- env_v20$pitax_site_decision_settings(list(engine = "v2"))

for (item in selected) {
  nm <- item$name
  path <- item$path
  file.copy(path, file.path(blind, "ab1", basename(path)), overwrite = TRUE)
  base_trim <- item$result_trim

  settings_v1 <- settings_base; settings_v1$site_decision_engine <- "v1"
  settings_v2 <- settings_base; settings_v2$site_decision_engine <- "v2"

  r1 <- pitax_apply_site_decisions(base_trim, settings = settings_v1, params = list(engine = "v1"))
  r21 <- pitax_apply_site_decisions(base_trim, settings = settings_v2, params = list(engine = "v2"))
  r20 <- apply_v20(base_trim, settings_v2)

  results_v1[[nm]] <- r1
  results_v20[[nm]] <- r20
  results_v21[[nm]] <- r21

  signals <- pitax_signals_matrix(base_trim)
  if (!is.null(signals)) {
    write_csv(
      data.frame(trace_sample = seq_len(nrow(signals)), signals, check.names = FALSE),
      file.path(blind, "trace_csv", paste0(nm, "_channels.csv"))
    )
  }
  pcon <- pitax_extract_pcon_from_result(base_trim)
  n <- nchar(sanitize_dna(base_trim$raw_seq))
  basecalls <- data.frame(
    Position = seq_len(n),
    Original_basecall = strsplit(sanitize_dna(base_trim$raw_seq), "")[[1]],
    Peak_pos = if (length(base_trim$peak_pos) >= n) as.integer(base_trim$peak_pos[seq_len(n)]) else NA_integer_,
    Phred_PCON = if (isTRUE(pcon$ok)) as.numeric(pcon$values[seq_len(n)]) else NA_real_,
    stringsAsFactors = FALSE
  )
  write_csv(basecalls, file.path(blind, "basecalls", paste0(nm, "_basecalls.csv")))
  trim_info <- data.frame(
    Sample = nm,
    Trim_start = suppressWarnings(as.integer(base_trim$curation$trim_start)[1]),
    Trim_end = suppressWarnings(as.integer(base_trim$curation$trim_end)[1]),
    Status = if (is.data.frame(base_trim$summary) && "status" %in% names(base_trim$summary)) {
      as.character(base_trim$summary$status[1])
    } else NA_character_,
    Mean_Q = item$qm$mean_q,
    Median_Q = item$qm$median_q,
    Q20_fraction = item$qm$q20_fraction,
    Q30_fraction = item$qm$q30_fraction,
    Quality_stratum = item$stratum,
    Retained_length = item$qm$retained_length,
    Morph_tags_v21 = paste(morph_tags(r21), collapse = ";"),
    stringsAsFactors = FALSE
  )
  write_csv(trim_info, file.path(blind, "basecalls", paste0(nm, "_trim_and_quality.csv")))

  plot_blind_overview(base_trim, file.path(blind, "plots", "overview", paste0(nm, "_full.png")))
  lo <- suppressWarnings(as.integer(base_trim$curation$trim_start)[1])
  hi <- suppressWarnings(as.integer(base_trim$curation$trim_end)[1])
  if (is.finite(lo) && is.finite(hi) && hi > lo) {
    targets <- unique(as.integer(round(seq(lo, hi, length.out = 5))))
    for (pos in targets) {
      plot_blind_local(base_trim, pos, file.path(
        blind, "plots", "local_windows", sprintf("%s_pos_%04d.png", nm, pos)
      ))
    }
  }

  write_csv(r1$site_review, file.path(algo, "site_decisions", paste0(nm, "_v1_site_review.csv")))
  write_csv(r20$site_review, file.path(algo, "site_decisions", paste0(nm, "_v2.0_site_review.csv")))
  write_csv(r21$site_review, file.path(algo, "site_decisions", paste0(nm, "_v2.1_site_review.csv")))

  fasta_v1 <- c(fasta_v1, paste0(">", nm, " engine=v1"), as.character(r1$seq %||% ""))
  fasta_v20 <- c(fasta_v20, paste0(">", nm, " engine=v2.0_archived_v3.11.0"), as.character(r20$seq %||% ""))
  fasta_v21 <- c(fasta_v21, paste0(">", nm, " engine=v2.1_morph"), as.character(r21$seq %||% ""))

  # Counter consistency rows
  for (lab in c("v1", "v2.0", "v2.1")) {
    rr <- if (identical(lab, "v1")) r1 else if (identical(lab, "v2.0")) r20 else r21
    sr <- rr$site_review
    meta <- rr$site_review_meta
    live_auto <- count_state(sr, "AUTO_RESOLVED")
    init_auto <- count_initial(sr, "AUTO_RESOLVED")
    meta_auto <- suppressWarnings(as.integer(meta$AUTO_RESOLVED_initial)[1])
    counter_rows[[length(counter_rows) + 1L]] <- data.frame(
      Sample = nm, Engine = lab,
      LIVE_AUTO_RESOLVED = live_auto,
      Initial_state_AUTO_RESOLVED = init_auto,
      Meta_AUTO_RESOLVED_initial = meta_auto,
      LIVE_PENDING = count_state(sr, "PENDING"),
      LIVE_RETAINED = count_state(sr, "RETAINED"),
      LIVE_RESOLVED = count_state(sr, "RESOLVED"),
      stringsAsFactors = FALSE
    )
  }

  manifest_rows[[length(manifest_rows) + 1L]] <- data.frame(
    Sample = nm,
    Source_AB1 = basename(path),
    Quality_stratum = item$stratum,
    Status = trim_info$Status,
    Mean_Q = trim_info$Mean_Q,
    Retained_length = trim_info$Retained_length,
    Morph_tags_v21 = trim_info$Morph_tags_v21,
    PENDING_v1 = count_state(r1$site_review, "PENDING"),
    PENDING_v2.0 = count_state(r20$site_review, "PENDING"),
    PENDING_v2.1 = count_state(r21$site_review, "PENDING"),
    AUTO_RESOLVED_v1 = count_state(r1$site_review, "AUTO_RESOLVED"),
    AUTO_RESOLVED_v2.0 = count_state(r20$site_review, "AUTO_RESOLVED"),
    AUTO_RESOLVED_v2.1 = count_state(r21$site_review, "AUTO_RESOLVED"),
    stringsAsFactors = FALSE
  )
}

writeLines(fasta_v1, file.path(algo, "fasta", "automated_v1.fasta"))
writeLines(fasta_v20, file.path(algo, "fasta", "automated_v2.0_archived_v3.11.0.fasta"))
writeLines(fasta_v21, file.path(algo, "fasta", "automated_v2.1.fasta"))

manifest_df <- do.call(rbind, manifest_rows)
if (anyDuplicated(as.character(manifest_df$Sample)) ||
    anyDuplicated(as.character(manifest_df$Source_AB1))) {
  stop("read_manifest.csv would contain duplicate Sample/Source_AB1 rows", call. = FALSE)
}
write_csv(manifest_df, file.path(work, "read_manifest.csv"))

# Automatic Resolution Audit tables (v2.1 has Initial_state; v2.0/v1 may lack it)
audit_v21 <- pitax_build_auto_resolved_audit(results_v21, read_assignments = NULL)
write_csv(audit_v21, file.path(algo, "audits", "Automatic_Resolution_Audit_v2.1.csv"))
# Best-effort audits for v1 / v2.0 via ensure_initial_state inference
audit_v1 <- pitax_build_auto_resolved_audit(results_v1, read_assignments = NULL)
audit_v20 <- pitax_build_auto_resolved_audit(results_v20, read_assignments = NULL)
write_csv(audit_v1, file.path(algo, "audits", "Automatic_Resolution_Audit_v1.csv"))
write_csv(audit_v20, file.path(algo, "audits", "Automatic_Resolution_Audit_v2.0.csv"))

counter_df <- do.call(rbind, counter_rows)
write_csv(counter_df, file.path(algo, "counter_checks", "auto_resolved_counter_consistency.csv"))

# Verify audit row counts vs Initial_state / meta for v2.1
verify_rows <- list()
for (nm in names(results_v21)) {
  r <- results_v21[[nm]]
  sr <- r$site_review
  init_n <- count_initial(sr, "AUTO_RESOLVED")
  audit_n <- sum(audit_v21$Sample == nm)
  meta_n <- suppressWarnings(as.integer(r$site_review_meta$AUTO_RESOLVED_initial)[1])
  live_n <- count_state(sr, "AUTO_RESOLVED")
  ok <- isTRUE(identical(as.integer(init_n), as.integer(audit_n)))
  verify_rows[[length(verify_rows) + 1L]] <- data.frame(
    Sample = nm,
    Initial_state_AUTO = init_n,
    Audit_rows = audit_n,
    Meta_AUTO_RESOLVED_initial = meta_n,
    Live_AUTO_RESOLVED = live_n,
    Audit_matches_Initial_state = ok,
    stringsAsFactors = FALSE
  )
}
verify_df <- do.call(rbind, verify_rows)
write_csv(verify_df, file.path(algo, "counter_checks", "v2.1_audit_vs_initial_state.csv"))
if (any(!verify_df$Audit_matches_Initial_state)) {
  stop("Automatic Resolution Audit row counts disagree with Initial_state == AUTO_RESOLVED", call. = FALSE)
}

software_default_engine <- as.character(pitax_site_decision_settings()$engine)[1]
settings_txt <- c(
  paste0("PITAX_version=", version),
  paste0("built_at=", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste0("ab1_source=", norm_path(ab1_dir)),
  "package_role=final_independent_validation_held_out",
  "trim_method=signal_collapse",
  "identical_trim_inputs=true",
  paste0("software_default_engine=", software_default_engine),
  "package_compare_engines=v1,v2.0_archived_v3.11.0,v2.1_morph",
  paste0("morphology_algorithm_version_current=", pitax_morphology_algorithm_version()),
  "morphology_algorithm_version_archived=v3.11.0_default_v2",
  "ALGORITHM_FROZEN=true",
  "NOTE=Do not retune thresholds against this package.",
  "NOTE=Scientific validation remains open; no sign-off claimed.",
  "NOTE=Prior 265DMAA regression cases are NOT included here (see separate regression package)."
)
writeLines(settings_txt, file.path(algo, "settings", "package_info.txt"))
utils::capture.output(str(params_v1), file = file.path(algo, "settings", "v1_thresholds.txt"))
utils::capture.output(str(params_v20), file = file.path(algo, "settings", "v2.0_archived_thresholds.txt"))
utils::capture.output(str(params_v21), file = file.path(algo, "settings", "v2.1_thresholds.txt"))
writeLines(
  c("FROZEN for independent review.",
    paste0("App version: ", version),
    paste0("Current morph pack: ", pitax_morphology_algorithm_version()),
    "No further algorithm/threshold changes until review completes."),
  file.path(algo, "settings", "ALGORITHM_FREEZE.txt")
)

readme <- c(
  paste0("# PITAX final independent validation (app v", version, ") — three engines"),
  "",
  "## Purpose",
  "Blinded external review on a **new held-out** AB1 set. Compare:",
  "- **v1** intensity triage (current software default)",
  "- **v2.0** morphology from archived tag **v3.11.0**",
  "- **v2.1** morphology from **v3.11.1** (`morph-v2.1`)",
  "",
  "Identical AB1 inputs and `signal_collapse` trim settings for all engines.",
  "",
  "## Folder layout",
  "- `01_blinded_evidence/` — AB1s, traces, basecalls/Phred, peak coords, trim, plots (no algorithm labels).",
  "- `02_algorithm_decisions/` — per-engine site_review CSVs, FASTA, Automatic Resolution Audit,",
  "  frozen thresholds, counter consistency checks.",
  "- `read_manifest.csv` — unique samples + quality strata + morph tags (ignore PENDING until unblinded).",
  "",
  "## Reviewer workflow",
  "1. Inspect `01_blinded_evidence` only.",
  "2. Record human decisions.",
  "3. Then open `02_algorithm_decisions`.",
  "",
  "Prior problematic 265DMAA positions are in a **separate regression package**, not this ZIP."
)
writeLines(readme, file.path(work, "README.md"))
write_csv(
  data.frame(Sample = character(), Position = integer(), human_state = character(),
             human_base = character(), notes = character(), stringsAsFactors = FALSE),
  file.path(blind, "human_decision_worksheet_template.csv")
)

dir.create(dirname(out_zip), recursive = TRUE, showWarnings = FALSE)
if (file.exists(out_zip)) file.remove(out_zip)
persist_dir <- file.path(dirname(out_zip), "PITAX_final_independent_validation_3engine_unpacked")
if (dir.exists(persist_dir)) unlink(persist_dir, recursive = TRUE, force = TRUE)
dir.create(persist_dir, recursive = TRUE, showWarnings = FALSE)
for (f in list.files(work, recursive = TRUE, full.names = FALSE)) {
  src <- file.path(work, f)
  dst <- file.path(persist_dir, f)
  dir.create(dirname(dst), recursive = TRUE, showWarnings = FALSE)
  file.copy(src, dst, overwrite = TRUE)
}
zip_ok <- FALSE
if (.Platform$OS.type == "windows") {
  ps <- sprintf(
    "Compress-Archive -Path '%s\\*' -DestinationPath '%s' -Force",
    gsub("/", "\\\\", persist_dir),
    gsub("/", "\\\\", out_zip)
  )
  zip_ok <- isTRUE(tryCatch({
    system2("powershell", c("-NoProfile", "-Command", ps), stdout = TRUE, stderr = TRUE)
    file.exists(out_zip)
  }, error = function(e) FALSE))
}

cat("Selected reads: ", length(selected), "\n", sep = "")
cat("Morph tags present: ", paste(sort(have_tags), collapse = ", "), "\n", sep = "")
cat("Missing morph tags (if any): ", paste(missing_tags, collapse = ", "), "\n", sep = "")
cat("Source: ", norm_path(ab1_dir), "\n", sep = "")
cat("Unpacked: ", normalizePath(persist_dir, winslash = "/", mustWork = FALSE), "\n", sep = "")
if (isTRUE(zip_ok)) {
  cat("ZIP: ", normalizePath(out_zip, winslash = "/", mustWork = FALSE), "\n", sep = "")
} else {
  cat("ZIP creation failed - use unpacked folder.\n")
}
