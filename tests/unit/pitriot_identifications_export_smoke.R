# PITRIOT flat identification export join smoke test.

get_this_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg)) return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE)))
  frames <- sys.frames()
  if (length(frames)) {
    for (i in rev(seq_along(frames))) {
      ofile <- frames[[i]]$ofile
      if (!is.null(ofile) && nzchar(ofile)) return(dirname(normalizePath(ofile, mustWork = TRUE)))
    }
  }
  normalizePath(getwd(), mustWork = TRUE)
}

test_dir <- get_this_script_dir()
app_dir <- normalizePath(file.path(test_dir, "..", ".."), mustWork = TRUE)
setwd(app_dir)
source(file.path("tests", "helpers", "test_paths.R"))

sys.source(file.path("R", "domain", "assay", "assay_profiles.R"), envir = environment())
sys.source(file.path("R", "domain", "assignment", "stage2_architecture.R"), envir = environment())
sys.source(file.path("R", "domain", "consensus", "stage3_consensus.R"), envir = environment())
sys.source(file.path("R", "domain", "multilocus", "stage4_multilocus.R"), envir = environment())
sys.source(file.path("R", "export", "export_tools.R"), envir = environment())
sys.source(file.path("R", "export", "catalog.R"), envir = environment())
sys.source(file.path("R", "export", "snapshot.R"), envir = environment())
sys.source(file.path("R", "export", "availability.R"), envir = environment())
sys.source(file.path("R", "export", "header_templates.R"), envir = environment())
sys.source(file.path("R", "export", "plan.R"), envir = environment())
sys.source(file.path("R", "export", "writers.R"), envir = environment())
sys.source(file.path("R", "export", "execute.R"), envir = environment())

fail <- function(...) stop(paste0(...), call. = FALSE)
check <- function(cond, msg) if (!isTRUE(cond)) fail(msg)

asg <- data.frame(
  Read_ID = c("r1", "r2"),
  Source_ID = c("S1", "S2"),
  File = c("S1_F.ab1", "S2_R.ab1"),
  Final_Name = c("ISO1_ITS_F", "ISO1_ITS_R"),
  Isolate = c("ISO1", "ISO1"),
  Assay_ID = c("assay-its", "assay-its"),
  Locus = c("ITS", "ITS"),
  Direction = c("Forward", "Reverse"),
  Primer = c("ITS1", "ITS4"),
  Inference = c("", ""),
  Notes = c("", ""),
  stringsAsFactors = FALSE
)

cs <- stage3_empty_consensus_set()
cs$records <- list(
  ISO1_ITS = list(
    consensus_id = "ISO1_ITS", final_name = "ISO1_ITS", isolate = "ISO1", locus = "ITS",
    status = "READY", sequence = "ACGTACGTACGT", source_read_ids = c("S1", "S2"),
    source_sequences = list(S1 = "ACGTACGTACGT", S2 = "ACGTACGTACGA"),
    curation = list(revision = 2L, audit_log = data.frame()),
    evidence = data.frame(),
    alignment = list()
  )
)
cs$summary <- data.frame(
  Consensus_ID = "ISO1_ITS", Final_Name = "ISO1_ITS", Isolate = "ISO1", Locus = "ITS",
  Status = "READY", Length = 12L, Revision = 2L, stringsAsFactors = FALSE
)
cs$schema <- "pitax-consensus-set-v1"
cs$algorithm <- "pitax-overlap-consensus-v1"

tax_summary <- data.frame(
  final_name = "ISO1_ITS",
  original_name = "ISO1_ITS",
  rid = "RIDTEST01",
  target = "ITS",
  recommended_identification = "Amanita muscaria",
  recommended_level = "species",
  confidence = "High",
  taxonomic_support = "Strong",
  reference_support = "Curated reference context",
  best_molecular_match = "Amanita muscaria",
  best_match_accession = "NR_123456",
  best_match_identity_percent = 99.2,
  best_match_query_coverage_percent = 98.5,
  closest_alternative_species = "Amanita pantherina",
  locus_discrimination = "Good",
  decision_reason = "Best molecular match is well separated from close alternatives.",
  algorithm_version = "evidence-first-v2.14.2",
  app_version = "3.8.13",
  analyzed_at = "2026-11-30 10:00:00",
  stringsAsFactors = FALSE
)

tax_hits <- data.frame(
  final_name = "ISO1_ITS",
  original_name = "ISO1_ITS",
  rid = "RIDTEST01",
  rank = 1L,
  accession = "NR_123456",
  organism = "Amanita muscaria",
  identity_percent = 99.2,
  query_coverage_percent = 98.5,
  evalue = 1e-80,
  bit_score = 512.4,
  alignment_length = 620L,
  kingdom = "Fungi",
  phylum = "Basidiomycota",
  class = "Agaricomycetes",
  order = "Agaricales",
  family = "Amanitaceae",
  genus = "Amanita",
  species = "Amanita muscaria",
  is_best_molecular_match = TRUE,
  analysis_rank = 1L,
  stringsAsFactors = FALSE
)

state <- list(
  results = list(),
  summary = data.frame(),
  rename = data.frame(Original_name = asg$Source_ID, New_name = asg$Final_Name, stringsAsFactors = FALSE),
  settings = list(target = "ITS"),
  assay_profiles = assay_default_profiles(),
  project_defaults = assay_project_defaults_from_legacy_settings(),
  read_assignments = asg,
  architecture = stage2_build_architecture(asg, assay_profiles = assay_default_profiles()),
  consensus_set = cs,
  blast_jobs = data.frame(),
  blast_hits = data.frame(),
  blast_ids = data.frame(),
  blast_raw = list(),
  taxonomy_summary = tax_summary,
  taxonomy_hits = tax_hits,
  taxonomy_counts = data.frame(),
  multilocus_profile = stage4_empty_profile()
)

snap <- pitax_export_capture_snapshot(
  state,
  source_stage = "taxonomy",
  project_mode = "paired_consensus",
  app_version = "3.8.13"
)

check(
  identical(pitax_export_get_component("taxonomy_pitriot_identifications")$id, "taxonomy_pitriot_identifications"),
  "PITRIOT component must be registered in the export catalog"
)

df <- pitax_export_build_pitriot_identifications(snap)
expected_headers <- pitax_export_pitriot_identification_headers()
check(nrow(df) == 1L, "PITRIOT join must emit one row for the analysis sequence")
check(identical(names(df), expected_headers), "PITRIOT headers must match the English schema labels")
check(identical(df[["Isolate code"]][1], "ISO1"), "Isolate code must come from consensus summary")
check(identical(df[["Locus"]][1], "ITS"), "Locus must come from consensus summary")
check(identical(df[["Consensus ID"]][1], "ISO1_ITS"), "Consensus ID must be preserved")
check(identical(df[["Read IDs"]][1], "S1;S2"), "Read IDs must join consensus source_read_ids")
check(identical(df[["Accession"]][1], "NR_123456"), "Accession must come from taxonomy summary")
check(identical(df[["Kingdom"]][1], "Fungi"), "Lineage must come from the best taxonomy hit")
check(identical(df[["Species"]][1], "Amanita muscaria"), "Species must come from the best taxonomy hit")
check(identical(as.integer(df[["Alignment length"]][1]), 620L), "Alignment length must come from the best hit")
check(isTRUE(abs(as.numeric(df[["Bit score"]][1]) - 512.4) < 1e-8), "Bit score must come from the best hit")
check(identical(df[["Curator notes"]][1], ""), "Curator notes remain blank until a source is agreed")
check(identical(df[["References"]][1], ""), "References remain blank until a source is agreed")

status <- pitax_export_assess_component("taxonomy_pitriot_identifications", snap)
check(identical(status$status, "available"), "PITRIOT component must be available when taxonomy exists")

sel <- pitax_export_default_selection("taxonomy", "stage")
sel$component_ids <- c(
  "taxonomy_pitriot_identifications",
  "consensus_summary",
  "taxonomy_summary",
  "taxonomy_hits",
  "assign_identity_table"
)
sel$include_plots <- FALSE
plan <- pitax_export_build_plan(snap, sel)
check(
  "taxonomy_pitriot_identifications" %in% plan$included_components,
  "PITRIOT preset components must include the flat identification table"
)

zip_path <- tempfile(fileext = ".zip")
pitax_export_execute(snap, plan, zip_path)
check(file.exists(zip_path), "PITRIOT preset package must be written")
tmpdir <- tempfile("pitriot_export_")
dir.create(tmpdir)
utils::unzip(zip_path, exdir = tmpdir)
xlsx <- list.files(tmpdir, pattern = "[.]xlsx$", recursive = TRUE, full.names = TRUE)
check(length(xlsx) >= 1L, "PITRIOT package must contain an Excel workbook")
sheets <- unlist(lapply(xlsx, openxlsx::getSheetNames))
check(
  any(grepl("PITRIOT identification", sheets, fixed = TRUE)),
  "Workbook must include the PITRIOT identification sheet"
)

message("pitriot_identifications_export_smoke: OK")
