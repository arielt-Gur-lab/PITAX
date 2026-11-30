required_cran <- c("shiny", "DT", "zip", "readxl", "httr2", "plotly", "xml2", "rentrez", "taxize", "openxlsx")
for (pkg in required_cran) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("sangerseqR", quietly = TRUE)) BiocManager::install("sangerseqR")

library(shiny)
library(DT)
library(sangerseqR)
options(shiny.maxRequestSize = 500 * 1024^2)

# Static browser assets are served automatically by Shiny from www/.
PITAX_LOGO_AVAILABLE <- file.exists(file.path("www", "logo.png"))
# Expose the app root so Help can iframe CHANGELOG.md via www/changelog_viewer.html.
shiny::addResourcePath("pitax-files", normalizePath(getwd(), winslash = "/", mustWork = TRUE))

pitax_source(file.path("R", "domain", "sanger", "ab1_evidence.R"), local = TRUE)
pitax_source(file.path("R", "domain", "assay", "assay_profiles.R"), local = TRUE)
pitax_source(file.path("R", "domain", "assignment", "stage2_architecture.R"), local = TRUE)
pitax_source(file.path("R", "domain", "consensus", "stage3_consensus.R"), local = TRUE)
pitax_source(file.path("R", "domain", "multilocus", "stage4_multilocus.R"), local = TRUE)
pitax_source(file.path("R", "domain", "sanger", "core_sanger.R"), local = TRUE)
pitax_source(file.path("R", "domain", "sanger", "sequence_tools.R"), local = TRUE)
pitax_source(file.path("R", "domain", "sanger", "site_decision.R"), local = TRUE)
pitax_source(file.path("R", "domain", "sanger", "retrim_saved.R"), local = TRUE)
pitax_source(file.path("R", "export", "export_tools.R"), local = TRUE)
pitax_source(file.path("R", "export", "catalog.R"), local = TRUE)
pitax_source(file.path("R", "export", "snapshot.R"), local = TRUE)
pitax_source(file.path("R", "export", "availability.R"), local = TRUE)
pitax_source(file.path("R", "export", "header_templates.R"), local = TRUE)
pitax_source(file.path("R", "export", "plan.R"), local = TRUE)
pitax_source(file.path("R", "export", "writers.R"), local = TRUE)
pitax_source(file.path("R", "export", "execute.R"), local = TRUE)
pitax_source(file.path("R", "export", "dialog_ui.R"), local = TRUE)
pitax_source(file.path("R", "services", "taxonomy_tools.R"), local = TRUE)
pitax_source(file.path("R", "services", "blast_polling.R"), local = TRUE)
pitax_source(file.path("R", "services", "perf_diagnostics.R"), local = TRUE)
pitax_source(file.path("R", "services", "share_project.R"), local = TRUE)

APP_VERSION <- tryCatch(trimws(readLines("VERSION.txt", warn = FALSE)[1]), error = function(e) "3.3.0")
APP_VERSION <- ifelse(is.na(APP_VERSION) || !nzchar(APP_VERSION), "3.3.0", APP_VERSION)
PROJECT_SCHEMA_VERSION <- 6L
