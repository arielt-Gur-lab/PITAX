# End-to-end IUPAC ambiguity preservation across sequence helpers.
get_this_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg)) return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE)))
  normalizePath(getwd(), mustWork = TRUE)
}
root <- normalizePath(file.path(get_this_script_dir(), "..", ".."), mustWork = TRUE)
source(file.path(root, "R", "domain", "sanger", "sequence_tools.R"))
source(file.path(root, "R", "domain", "consensus", "stage3_consensus.R"))

alphabet <- "ACGTRYSWKMBDHVN"
stopifnot(identical(sanitize_dna(alphabet), alphabet))
# Y is a valid IUPAC code; use non-IUPAC letters to verify length-preserving N fill.
stopifnot(identical(nchar(sanitize_dna("ACGTWEFO")), 8L))
stopifnot(identical(sanitize_dna("ACGTWEFO"), "ACGTWNNN"))
# Historical primer path still strips non-ACGTN on purpose.
stopifnot(identical(sanitize_primer_dna("ACGTWN"), "ACGTN"))
stopifnot(identical(sanitize_primer_dna("ACGT M"), "ACGT"))

# Reverse complement for every IUPAC code, including self-complements.
stopifnot(identical(reverse_complement("W"), "W"))
stopifnot(identical(reverse_complement("S"), "S"))
stopifnot(identical(reverse_complement("R"), "Y"))
stopifnot(identical(reverse_complement("Y"), "R"))
stopifnot(identical(reverse_complement("M"), "K"))
stopifnot(identical(reverse_complement("K"), "M"))
stopifnot(identical(reverse_complement("B"), "V"))
stopifnot(identical(reverse_complement("V"), "B"))
stopifnot(identical(reverse_complement("D"), "H"))
stopifnot(identical(reverse_complement("H"), "D"))
stopifnot(identical(reverse_complement("ARYKMBVDHN"), "NDHBVKMRYT"))
stopifnot(identical(reverse_complement(alphabet), stage3_reverse_complement(alphabet)))

# Length-preserving GC / N counts with ambiguity codes present.
seq_amb <- "ATGWCY"
stopifnot(identical(sequence_n_count(seq_amb), 0L))
stopifnot(is.finite(sequence_gc(seq_amb)))
stopifnot(identical(sequence_n_count("ATGNWN"), 2L))

# Manual curation keeps IUPAC codes and original AB1 raw_seq length.
pos <- seq.int(10L, by = 10L, length.out = 6)
trace <- matrix(0, nrow = 70, ncol = 4)
trace[pos, 1] <- 50
result <- curation_rebuild(ensure_curation_state(list(
  raw_seq = "ACGTNA", seq = "ACGTNA",
  trace = trace, peak_pos = pos,
  channel_map = c(A = 1L, C = 2L, G = 3L, T = 4L),
  summary = data.frame(trim_start = 1L, trim_end = 6L, status = "OK")
)), list(min_usable_len = 1L))
original_raw <- result$raw_seq
for (code in strsplit(alphabet, "")[[1]]) {
  snap <- curation_set_base_snapshot(result, 5L, code)
  stopifnot(is.list(snap))
  res <- curation_restore_snapshot(result, snap, list(min_usable_len = 1L))
  stopifnot(identical(nchar(res$seq), nchar(original_raw)))
  stopifnot(identical(substr(res$seq, 5L, 5L), code))
  stopifnot(identical(res$raw_seq, original_raw))
}

# Save / reload preserves curated ambiguity.
snap_w <- curation_set_base_snapshot(result, 5L, "W")
row <- data.frame(
  Action = "Base edit", Position = 5L, Before = "N", After = "W",
  Method = "Manual IUPAC ambiguity", Evidence = "operator", Details = "test",
  stringsAsFactors = FALSE
)
with_w <- curation_commit(result, snap_w, row, list(min_usable_len = 1L))
stopifnot(substr(with_w$seq, 5L, 5L) == "W")
tmp <- tempfile(fileext = ".rds")
saveRDS(with_w, tmp)
reloaded <- readRDS(tmp)
unlink(tmp)
stopifnot(identical(reloaded$seq, with_w$seq))
stopifnot(identical(reloaded$curation$base_edits$Edited[1], "W"))

# Consensus sanitize / reverse-complement keep W/R/Y and length.
stopifnot(identical(stage3_sanitize_dna("ATGWCY"), "ATGWCY"))
stopifnot(identical(nchar(stage3_reverse_complement("ATGWCY")), 6L))
stopifnot(identical(stage3_reverse_complement("W"), "W"))
stopifnot(identical(stage3_reverse_complement("AAAAWAAA"), reverse_complement("AAAAWAAA")))

# Export/BLAST query path must keep curated W without length change.
export_seq <- sanitize_dna(with_w$seq)
stopifnot(identical(export_seq, with_w$seq))
stopifnot(grepl("W", export_seq, fixed = TRUE))
stopifnot(identical(nchar(export_seq), nchar(with_w$raw_seq)))

# BLAST-oriented note: W is biologically A/T but not a guaranteed full BLAST match.
# Contract: UI copy documents this caveat.
ui <- paste(readLines(file.path(root, "R", "ui", "app_ui.R"), warn = FALSE), collapse = "\n")
server <- paste(readLines(file.path(root, "R", "server", "stages", "50_evidence_review.R"),
                          warn = FALSE), collapse = "\n")
stopifnot(grepl("NCBI BLAST does not necessarily", ui, fixed = TRUE))
stopifnot(grepl("NCBI BLAST does not necessarily", server, fixed = TRUE))
stopifnot(grepl("sanitize_primer_dna",
                paste(readLines(file.path(root, "R", "server", "stages", "20_upload.R"),
                                warn = FALSE), collapse = "\n"),
                fixed = TRUE))

cat("iupac_sequence_preserve_smoke: OK\n")
