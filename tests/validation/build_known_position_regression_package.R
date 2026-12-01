# Separate regression package for previously identified problematic positions.
# NOT independent validation evidence.
#
# Usage:
#   Rscript tests/validation/build_known_position_regression_package.R [ab1_dir] [out_zip]
# Default ab1_dir: prior independent set FB_ITS-22.6.26 (or env PITAX_REGRESSION_AB1_DIR)

args <- commandArgs(trailingOnly = TRUE)
get_this_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg)) return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE)))
  normalizePath(getwd(), mustWork = TRUE)
}
test_dir <- get_this_script_dir()
app_dir <- normalizePath(file.path(test_dir, "..", ".."), mustWork = TRUE)

default_dir <- file.path(
  "G:", ".shortcut-targets-by-id",
  "1dHDscKrgS7MdM3Jl6Mt4j0M0XZNlUcfr", "Gur_Team", "Ariel_Tetenboim",
  "5PITRIOT", "ריצופים", "FB_ITS- 22.6.26"
)
ab1_dir <- if (length(args) >= 1L) args[[1]] else {
  env <- Sys.getenv("PITAX_REGRESSION_AB1_DIR", "")
  if (nzchar(env)) env else if (dir.exists(default_dir)) default_dir else ""
}
out_zip <- if (length(args) >= 2L) args[[2]] else {
  file.path(app_dir, "tests", "validation", "output",
            paste0("PITAX_v", trimws(readLines(file.path(app_dir, "VERSION.txt"), warn = FALSE)[1]),
                   "_known_position_regression.zip"))
}

cases <- data.frame(
  Sample = c(
    "265DMAA007_customer", "265DMAA004_customer", "265DMAA011_customer", "265DMAA008_customer",
    "265DMAA007_customer", "265DMAA002_customer", "265DMAA002_customer", "265DMAA010_customer",
    "265DMAA012_customer",
    # v3.11.1 attribution regressors (from held-out set; regression only)
    "2789MAA000_customer", "2789MAA000_customer", "2789MAA003_customer",
    "2789MAA004_customer", "2789MAA005_customer",
    "2789MAA014_customer", "2789MAA014_customer"
  ),
  Position = c(
    92L, 47L, 746L, 354L, 30L, 776L, 30L, 30L, 29L,
    62L, 375L, 217L, 161L, 553L, 378L, 494L
  ),
  Expected = c(
    "review", "review", "review", "review",
    "retain", "retain", "review", "review", "review",
    "retain", "retain", "retain", "retain", "retain", "review", "review"
  ),
  Note = c(
    "genuine A/C competition", "genuine A/G competition", "genuine G/C competition",
    "genuine G/T competition",
    "clear displaced retain", "clear displaced retain",
    "displaced/poor-sep review", "poor-sep review", "weak/displaced review",
    "owned AA doublet retain", "owned TT doublet retain", "owned GG doublet retain",
    "owned GG doublet retain", "owned CC doublet retain",
    "poor CLEAR_DISPLACED LOCAL_Q review", "poor CLEAR_DISPLACED LOCAL_Q review"
  ),
  stringsAsFactors = FALSE
)

if (!nzchar(ab1_dir) || !dir.exists(ab1_dir)) {
  cat("build_known_position_regression_package: SKIP (AB1 dir missing).\n")
  quit(save = "no", status = 0)
}
if (!requireNamespace("sangerseqR", quietly = TRUE)) {
  cat("build_known_position_regression_package: SKIP (sangerseqR not installed).\n")
  quit(save = "no", status = 0)
}
suppressPackageStartupMessages(library(sangerseqR))

source(file.path(app_dir, "R", "domain", "sanger", "ab1_evidence.R"), local = TRUE)
source(file.path(app_dir, "R", "domain", "sanger", "core_sanger.R"), local = TRUE)
source(file.path(app_dir, "R", "domain", "sanger", "sequence_tools.R"), local = TRUE)
source(file.path(app_dir, "R", "domain", "sanger", "site_decision.R"), local = TRUE)
source(file.path(app_dir, "R", "domain", "assay", "assay_profiles.R"), local = TRUE)

# Archived v2.0
env_v20 <- new.env(parent = globalenv())
sys.source(file.path(app_dir, "R", "domain", "sanger", "ab1_evidence.R"), envir = env_v20)
sys.source(file.path(app_dir, "R", "domain", "sanger", "core_sanger.R"), envir = env_v20)
sys.source(file.path(app_dir, "R", "domain", "sanger", "sequence_tools.R"), envir = env_v20)
sys.source(file.path(app_dir, "R", "domain", "assay", "assay_profiles.R"), envir = env_v20)
raw_v20 <- system2("git", c("-C", app_dir, "show", "v3.11.0:R/domain/sanger/site_decision.R"),
                   stdout = TRUE, stderr = TRUE)
tmp <- tempfile(fileext = ".R")
writeLines(raw_v20, tmp, useBytes = TRUE)
sys.source(tmp, envir = env_v20)
unlink(tmp)

version <- trimws(readLines(file.path(app_dir, "VERSION.txt"), warn = FALSE)[1])
work <- file.path(tempdir(), paste0("pitax_regr_", format(Sys.time(), "%Y%m%d%H%M%S")))
dir.create(file.path(work, "site_decisions"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(work, "audits"), recursive = TRUE, showWarnings = FALSE)
write_csv <- function(df, path) utils::write.csv(df, path, row.names = FALSE, na = "")

settings_base <- assay_project_defaults_from_legacy_settings()
settings_base$trim_method <- "signal_collapse"
settings_base$target <- "ITS"
settings_base$forward_primer <- "F"
settings_base$reverse_primer <- "R"
settings_base$expected_amplicon_len <- 650L
settings_base$absolute_max_base_index <- 900L

needed <- unique(cases$Sample)
results_v1 <- list(); results_v20 <- list(); results_v21 <- list()
rows <- list()

for (nm in needed) {
  path <- list.files(ab1_dir, pattern = paste0("^", nm, "\\.(ab1|AB1)$"),
                     full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
  if (!length(path)) {
    warning("Missing AB1 for ", nm)
    next
  }
  path <- path[1]
  settings <- settings_base
  settings$site_decision_engine <- "v1"
  base <- trim_one_ab1(path, nm, settings)
  base$site_review <- NULL
  base$site_review_meta <- NULL
  settings_v1 <- settings_base; settings_v1$site_decision_engine <- "v1"
  settings_v2 <- settings_base; settings_v2$site_decision_engine <- "v2"
  r1 <- pitax_apply_site_decisions(base, settings = settings_v1, params = list(engine = "v1"))
  r21 <- pitax_apply_site_decisions(base, settings = settings_v2, params = list(engine = "v2"))
  r20 <- env_v20$pitax_apply_site_decisions(base, settings = settings_v2, params = list(engine = "v2"))
  results_v1[[nm]] <- r1; results_v20[[nm]] <- r20; results_v21[[nm]] <- r21
  write_csv(r1$site_review, file.path(work, "site_decisions", paste0(nm, "_v1_site_review.csv")))
  write_csv(r20$site_review, file.path(work, "site_decisions", paste0(nm, "_v2.0_site_review.csv")))
  write_csv(r21$site_review, file.path(work, "site_decisions", paste0(nm, "_v2.2_site_review.csv")))
}

pick_row <- function(sr, pos) {
  if (!is.data.frame(sr) || !nrow(sr)) return(NULL)
  sr[as.integer(sr$Position) == as.integer(pos), , drop = FALSE]
}
outcome <- function(sr, pos) {
  row <- pick_row(sr, pos)
  if (is.null(row) || !nrow(row)) return(list(state = NA_character_, rule = NA_character_,
                                              artifact = NA_character_, class = NA_character_))
  list(
    state = as.character(row$Review_state[1]),
    rule = as.character(row$Rule[1]),
    artifact = if ("Artifact_class" %in% names(row)) as.character(row$Artifact_class[1]) else NA_character_,
    class = if ("Primary_resolution_class" %in% names(row)) as.character(row$Primary_resolution_class[1]) else NA_character_
  )
}
is_review <- function(state) identical(state, "PENDING")
is_retain <- function(state) state %in% c("RETAINED", "AUTO_RESOLVED")

for (i in seq_len(nrow(cases))) {
  nm <- cases$Sample[i]; pos <- cases$Position[i]; exp <- cases$Expected[i]
  if (is.null(results_v21[[nm]])) {
    warning("Skipping case without loaded result: ", nm, "@", pos)
    next
  }
  o1 <- outcome(results_v1[[nm]]$site_review, pos)
  o20 <- outcome(results_v20[[nm]]$site_review, pos)
  o21 <- outcome(results_v21[[nm]]$site_review, pos)
  pass21 <- if (identical(exp, "review")) is_review(o21$state) else is_retain(o21$state)
  rows[[length(rows) + 1L]] <- data.frame(
    Sample = nm, Position = pos, Expected = exp, Note = cases$Note[i],
    v1_state = o1$state, v1_rule = o1$rule,
    v2.0_state = o20$state, v2.0_rule = o20$rule, v2.0_artifact = o20$artifact,
    v2.2_state = o21$state, v2.2_rule = o21$rule, v2.2_artifact = o21$artifact,
    v2.2_Primary_resolution_class = o21$class,
    v2.2_matches_expected = isTRUE(pass21),
    stringsAsFactors = FALSE
  )
}
summary_df <- do.call(rbind, rows)
write_csv(summary_df, file.path(work, "regression_summary.csv"))

audit <- pitax_build_auto_resolved_audit(results_v21)
write_csv(audit, file.path(work, "audits", "Automatic_Resolution_Audit_v2.2.csv"))

# Consistency: audit rows for each sample == Initial_state AUTO count
cons <- lapply(names(results_v21), function(nm) {
  sr <- results_v21[[nm]]$site_review
  init_n <- if ("Initial_state" %in% names(sr)) sum(sr$Initial_state == "AUTO_RESOLVED", na.rm = TRUE) else NA_integer_
  data.frame(
    Sample = nm,
    Initial_AUTO = as.integer(init_n),
    Audit_rows = as.integer(sum(audit$Sample == nm)),
    Live_AUTO = as.integer(sum(sr$Review_state == "AUTO_RESOLVED", na.rm = TRUE)),
    Meta_AUTO_initial = suppressWarnings(as.integer(results_v21[[nm]]$site_review_meta$AUTO_RESOLVED_initial)[1]),
    stringsAsFactors = FALSE
  )
})
cons_df <- do.call(rbind, cons)
cons_df$Audit_matches_Initial <- cons_df$Initial_AUTO == cons_df$Audit_rows
write_csv(cons_df, file.path(work, "audits", "audit_counter_consistency.csv"))
if (any(!cons_df$Audit_matches_Initial, na.rm = TRUE)) {
  stop("Regression audit counters inconsistent with Initial_state", call. = FALSE)
}

writeLines(c(
  paste0("# Known-position regression (NOT independent validation) — PITAX ", version),
  "",
  "Previously identified cases (265DMAA + 2789MAA attribution regressors).",
  "Engines: v1, archived v2.0 (tag v3.11.0), current morph-v2.2.",
  "Do not count these rows as independent validation evidence."
), file.path(work, "README.md"))

dir.create(dirname(out_zip), recursive = TRUE, showWarnings = FALSE)
if (file.exists(out_zip)) file.remove(out_zip)
persist <- file.path(dirname(out_zip), "PITAX_known_position_regression_unpacked")
if (dir.exists(persist)) unlink(persist, recursive = TRUE, force = TRUE)
dir.create(persist, recursive = TRUE, showWarnings = FALSE)
for (f in list.files(work, recursive = TRUE, full.names = FALSE)) {
  dst <- file.path(persist, f)
  dir.create(dirname(dst), recursive = TRUE, showWarnings = FALSE)
  file.copy(file.path(work, f), dst, overwrite = TRUE)
}
if (.Platform$OS.type == "windows") {
  ps <- sprintf("Compress-Archive -Path '%s\\*' -DestinationPath '%s' -Force",
                gsub("/", "\\\\", persist), gsub("/", "\\\\", out_zip))
  system2("powershell", c("-NoProfile", "-Command", ps), stdout = TRUE, stderr = TRUE)
}

cat("Regression cases: ", nrow(summary_df), "\n", sep = "")
cat("v2.2 pass: ", sum(summary_df$v2.2_matches_expected, na.rm = TRUE), "/", nrow(summary_df), "\n", sep = "")
print(summary_df[, c("Sample", "Position", "Expected", "v2.0_state", "v2.2_state", "v2.2_matches_expected")])
cat("Unpacked: ", normalizePath(persist, winslash = "/", mustWork = FALSE), "\n", sep = "")
if (file.exists(out_zip)) cat("ZIP: ", normalizePath(out_zip, winslash = "/", mustWork = FALSE), "\n", sep = "")
if (!all(summary_df$v2.2_matches_expected, na.rm = TRUE)) {
  stop("One or more regression cases failed under v2.2", call. = FALSE)
}
