# Peak Position Offset + morphology diagnostics for Guided Review.
# Supporting evidence only: never auto-corrects bases.
get_this_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg)) return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE)))
  normalizePath(getwd(), mustWork = TRUE)
}
root <- normalizePath(file.path(get_this_script_dir(), "..", ".."), mustWork = TRUE)
source(file.path(root, "R", "domain", "sanger", "sequence_tools.R"))

# Synthetic: called base at trace 50. A has a tall peak shifted to 55;
# T has a moderate peak centered at 50. Spacing between bases is 10
# (diagnostics window uses ~half spacing so the shifted A summit is visible).
trace <- matrix(0, nrow = 100, ncol = 4)
peak_pos <- c(40L, 50L, 60L)
# Neighbor markers keep spacing = 10.
trace[40, 1] <- 40
trace[60, 1] <- 40
# Shifted strong A (summit at 54; offset_bases = 0.4 -> shifted)
trace[52:56, 1] <- c(40, 80, 120, 80, 40)
# Centered moderate T
trace[48:52, 4] <- c(20, 45, 70, 45, 20)
# Weak C/G noise
trace[50, 2] <- 8
trace[50, 3] <- 6

result <- list(
  raw_seq = "ANT",
  seq = "ANT",
  trace = trace,
  peak_pos = peak_pos,
  channel_map = c(A = 1L, C = 2L, G = 3L, T = 4L),
  summary = data.frame(trim_start = 1L, trim_end = 3L, status = "OK")
)
result <- ensure_curation_state(result)

diag <- pitax_channel_peak_diagnostics(result, position = 2L)
stopifnot(nrow(diag) == 4L)
stopifnot(setequal(diag$Channel, c("A", "C", "G", "T")))
a <- diag[diag$Channel == "A", , drop = FALSE]
t <- diag[diag$Channel == "T", , drop = FALSE]
stopifnot(a$Signal[1] > t$Signal[1])
stopifnot(abs(a$Offset_trace[1]) >= 4)
stopifnot(abs(t$Offset_trace[1]) <= 1)
stopifnot(a$Position_class[1] %in% c("shifted", "far", "mild_shift"))
stopifnot(identical(t$Position_class[1], "centered"))
stopifnot(grepl("Strong signal", a$Summary[1], fixed = TRUE))
stopifnot(grepl("shifted", a$Summary[1], ignore.case = TRUE))
stopifnot(grepl("centered", t$Summary[1], ignore.case = TRUE))

interp <- pitax_peak_scientific_interpretation(diag, called_base = "N")
stopifnot(identical(interp$strongest_channel, "A"))
stopifnot(identical(interp$preferred_positional, "T"))
stopifnot(grepl("positionally better supported", interp$interpretation, fixed = TRUE))
stopifnot(grepl("no automatic base correction", interp$evidence_note, ignore.case = TRUE))

# Broad / overlapping synthetic peak (plateau across window).
trace2 <- matrix(0, nrow = 80, ncol = 4)
peak_pos2 <- c(30L, 40L, 50L)
trace2[35:45, 2] <- 90
result2 <- ensure_curation_state(list(
  raw_seq = "NCN", seq = "NCN", trace = trace2, peak_pos = peak_pos2,
  channel_map = c(A = 1L, C = 2L, G = 3L, T = 4L),
  summary = data.frame(trim_start = 1L, trim_end = 3L)
))
diag2 <- pitax_channel_peak_diagnostics(result2, position = 2L)
c_row <- diag2[diag2$Channel == "C", , drop = FALSE]
stopifnot(c_row$Morphology[1] %in% c("broad", "plateau", "edge"))

# Cache: same position/evidence must not recompute; a base edit must.
cache <- new.env(parent = emptyenv())
d1 <- pitax_cached_channel_peak_diagnostics(cache, "S1", result, 2L)
stopifnot(cache$diag_compute_count == 1L)
d2 <- pitax_cached_channel_peak_diagnostics(cache, "S1", result, 2L)
stopifnot(cache$diag_compute_count == 1L)
stopifnot(identical(d1, d2))
edited <- result
edited$curation$base_edits <- data.frame(
  Position = 2L, Original = "N", Edited = "T", stringsAsFactors = FALSE
)
invisible(pitax_cached_channel_peak_diagnostics(cache, "S1", edited, 2L))
stopifnot(cache$diag_compute_count == 2L)

# Regression: existing competition flags still classify the classic fixtures.
trace3 <- matrix(0, nrow = 60, ncol = 4)
peak_pos3 <- c(10L, 20L, 30L, 40L, 50L)
trace3[10, ] <- c(100, 20, 10, 5)
trace3[20, ] <- c(5, 100, 90, 5)
trace3[30, ] <- c(5, 5, 100, 65)
trace3[40, ] <- c(100, 5, 5, 80)
trace3[50, ] <- c(5, 90, 100, 5)
classic <- list(
  raw_seq = "ACGTN", seq = "ACGTN", trace = trace3, peak_pos = peak_pos3,
  channel_map = c(A = 1L, C = 2L, G = 3L, T = 4L),
  metrics = data.frame(called_signal = c(100, 100, 100, 80, NA_real_)),
  summary = data.frame(trim_start = 1L, trim_end = 5L)
)
flags <- ambiguous_peak_flags(classic, scope = "trimmed")
stopifnot(identical(flags$Position, c(2L, 3L, 4L, 5L)))
stopifnot(flags$Flag[flags$Position == 4] == "Called base not dominant")

cat("peak_position_diagnostics_smoke: OK\n")
