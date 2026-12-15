# ============================================================
# PITAX v3.0.0-alpha.10.1
# Alpha 10: controlled loci, assay profiles and schema-5 bridge
# ============================================================

assay_scalar_text <- function(x, fallback = "") {
  if (is.null(x) || !length(x) || is.na(x[1])) return(fallback)
  value <- trimws(as.character(x[1]))
  if (!nzchar(value)) fallback else value
}

pitax_locus_vocabulary <- function() {
  data.frame(
    Locus_ID = c("ITS", "LSU", "TEF1", "RPB2", "TUB2", "CYP51", "SDHB", "IGS"),
    Display_Name = c(
      "ITS", "LSU", "TEF1 / EF1-alpha", "RPB2", "Beta-tubulin / TUB2",
      "CYP51", "SDHB", "IGS"
    ),
    stringsAsFactors = FALSE
  )
}

pitax_locus_choices <- function(vocabulary = NULL) {
  vocabulary <- pitax_coerce_locus_vocabulary(vocabulary)
  stats::setNames(vocabulary$Locus_ID, vocabulary$Display_Name)
}

pitax_normalize_locus_id <- function(x, fallback = "") {
  value <- toupper(trimws(assay_scalar_text(x)))
  aliases <- c(
    "ITS" = "ITS",
    "LSU" = "LSU",
    "TEF1" = "TEF1",
    "TEF1 / EF1-ALPHA" = "TEF1",
    "TEF1 / EF1-alpha" = "TEF1",
    "EF1-ALPHA" = "TEF1",
    "EF1-alpha" = "TEF1",
    "RPB2" = "RPB2",
    "TUB2" = "TUB2",
    "BETA-TUBULIN" = "TUB2",
    "BETA-TUBULIN / TUB2" = "TUB2",
    "beta-TUBULIN" = "TUB2",
    "CYP51" = "CYP51",
    "SDHB" = "SDHB",
    "IGS" = "IGS"
  )
  if (value %in% names(aliases)) return(unname(aliases[[value]]))
  if (value %in% c("OTHER", "UNKNOWN", "UNASSIGNED")) return(fallback)
  if (grepl("^[A-Z][A-Z0-9_.-]{0,39}$", value)) value else fallback
}

pitax_locus_display_name <- function(locus_id, fallback = "", vocabulary = NULL) {
  locus_id <- pitax_normalize_locus_id(locus_id)
  vocabulary <- pitax_coerce_locus_vocabulary(vocabulary)
  idx <- match(locus_id, vocabulary$Locus_ID)
  if (is.na(idx)) fallback else vocabulary$Display_Name[idx]
}

# The catalog belongs to a project, never to a process-global option/environment.
# Missing catalogs in older schema-6 projects resolve to the built-in entries.
pitax_coerce_locus_vocabulary <- function(vocabulary = NULL) {
  defaults <- pitax_locus_vocabulary()
  if (is.null(vocabulary)) return(defaults)
  if (!is.data.frame(vocabulary) || !all(names(defaults) %in% names(vocabulary))) {
    stop("The project locus list must contain Locus_ID and Display_Name columns.", call. = FALSE)
  }
  vocabulary <- vocabulary[, names(defaults), drop = FALSE]
  vocabulary$Locus_ID <- vapply(vocabulary$Locus_ID, pitax_normalize_locus_id, character(1))
  vocabulary$Display_Name <- trimws(as.character(vocabulary$Display_Name))
  if (any(!nzchar(vocabulary$Locus_ID))) {
    stop("Locus IDs must start with a letter and contain at most 40 letters, digits, dots, hyphens or underscores. Other, Unknown and Unassigned are reserved.", call. = FALSE)
  }
  if (anyNA(vocabulary$Display_Name) || any(!nzchar(vocabulary$Display_Name)) || any(nchar(vocabulary$Display_Name) > 100L)) {
    stop("Every locus needs a display name of 1 to 100 characters.", call. = FALSE)
  }
  vocabulary <- rbind(vocabulary, defaults[!defaults$Locus_ID %in% vocabulary$Locus_ID, , drop = FALSE])
  if (anyDuplicated(vocabulary$Locus_ID)) stop("Locus IDs must be unique, including aliases and letter case.", call. = FALSE)
  if (anyDuplicated(tolower(vocabulary$Display_Name))) stop("Locus display names must be unique.", call. = FALSE)
  rownames(vocabulary) <- NULL
  vocabulary
}

pitax_save_locus <- function(vocabulary, locus_id, display_name, existing_id = NULL) {
  vocabulary <- pitax_coerce_locus_vocabulary(vocabulary)
  locus_id <- pitax_normalize_locus_id(locus_id)
  display_name <- assay_scalar_text(display_name)
  if (!is.null(existing_id)) {
    existing_id <- assay_scalar_text(existing_id)
    if (!existing_id %in% vocabulary$Locus_ID || !identical(locus_id, existing_id)) {
      stop("A saved locus ID is stable. Edit its display name or add a new locus.", call. = FALSE)
    }
    vocabulary$Display_Name[match(existing_id, vocabulary$Locus_ID)] <- display_name
  } else {
    if (locus_id %in% vocabulary$Locus_ID) stop("That locus ID already exists. Choose it from the list or edit its display name.", call. = FALSE)
    vocabulary <- rbind(vocabulary, data.frame(Locus_ID = locus_id, Display_Name = display_name, stringsAsFactors = FALSE))
  }
  pitax_coerce_locus_vocabulary(vocabulary)
}

assay_apply_locus_labels <- function(profiles, vocabulary) {
  profiles <- assay_coerce_profiles(profiles)
  vocabulary <- pitax_coerce_locus_vocabulary(vocabulary)
  idx <- match(profiles$Locus_ID, vocabulary$Locus_ID)
  found <- !is.na(idx)
  profiles$Locus_Display_Name[found] <- vocabulary$Display_Name[idx[found]]
  profiles
}

assay_clean_sequence <- function(x) {
  toupper(gsub("[^ACGTRYSWKMBDHVN]", "", assay_scalar_text(x), perl = TRUE))
}

assay_empty_profiles <- function() {
  data.frame(
    Assay_ID = character(),
    Assay_Name = character(),
    Name_Source = character(),
    Locus_ID = character(),
    Locus_Display_Name = character(),
    Forward_Primer_Name = character(),
    Forward_Primer_Sequence = character(),
    Reverse_Primer_Name = character(),
    Reverse_Primer_Sequence = character(),
    Expected_Amplicon_Length = integer(),
    Maximum_Sequence_Position = integer(),
    stringsAsFactors = FALSE
  )
}

assay_profile_columns <- function() names(assay_empty_profiles())

assay_make_id <- function(locus_id, existing_ids = character()) {
  stem <- tolower(pitax_normalize_locus_id(locus_id, "assay"))
  stem <- gsub("[^a-z0-9]+", "-", stem, perl = TRUE)
  stem <- gsub("(^-+|-+$)", "", stem, perl = TRUE)
  if (!nzchar(stem)) stem <- "assay"
  candidate <- paste0("assay-", stem)
  suffix <- 2L
  while (candidate %in% existing_ids) {
    candidate <- paste0("assay-", stem, "-", suffix)
    suffix <- suffix + 1L
  }
  candidate
}

assay_coerce_profiles <- function(df) {
  if (!is.data.frame(df)) return(assay_empty_profiles())
  template <- assay_empty_profiles()
  for (nm in setdiff(names(template), names(df))) df[[nm]] <- template[[nm]][NA_integer_]
  df <- df[, names(template), drop = FALSE]
  text_columns <- setdiff(names(template), c("Expected_Amplicon_Length", "Maximum_Sequence_Position"))
  for (nm in text_columns) df[[nm]] <- as.character(df[[nm]])
  df$Name_Source[is.na(df$Name_Source) | !nzchar(trimws(df$Name_Source))] <- "locus"
  df$Locus_ID <- vapply(df$Locus_ID, pitax_normalize_locus_id, character(1))
  df$Locus_Display_Name <- vapply(seq_len(nrow(df)), function(i) {
    assay_scalar_text(df$Locus_Display_Name[i], pitax_locus_display_name(df$Locus_ID[i], df$Locus_ID[i]))
  }, character(1))
  df$Forward_Primer_Sequence <- vapply(df$Forward_Primer_Sequence, assay_clean_sequence, character(1))
  df$Reverse_Primer_Sequence <- vapply(df$Reverse_Primer_Sequence, assay_clean_sequence, character(1))
  df$Expected_Amplicon_Length <- suppressWarnings(as.integer(df$Expected_Amplicon_Length))
  df$Maximum_Sequence_Position <- suppressWarnings(as.integer(df$Maximum_Sequence_Position))
  rownames(df) <- NULL
  df
}

assay_profile_from_legacy_settings <- function(settings = NULL, assay_id = NULL) {
  settings <- if (is.list(settings)) settings else list()
  locus_id <- pitax_normalize_locus_id(settings$target, "ITS")
  display_name <- pitax_locus_display_name(locus_id, locus_id)
  assay_id <- assay_scalar_text(assay_id, assay_make_id(locus_id))
  assay_name <- assay_scalar_text(settings$assay_name, display_name)
  data.frame(
    Assay_ID = assay_id,
    Assay_Name = assay_name,
    Name_Source = assay_scalar_text(settings$assay_name_source, "locus"),
    Locus_ID = locus_id,
    Locus_Display_Name = display_name,
    Forward_Primer_Name = assay_scalar_text(settings$forward_primer),
    Forward_Primer_Sequence = assay_clean_sequence(settings$forward_primer_seq),
    Reverse_Primer_Name = assay_scalar_text(settings$reverse_primer),
    Reverse_Primer_Sequence = assay_clean_sequence(settings$reverse_primer_seq),
    Expected_Amplicon_Length = suppressWarnings(as.integer(if (is.null(settings$expected_amplicon_len)) 650L else settings$expected_amplicon_len[1])),
    Maximum_Sequence_Position = suppressWarnings(as.integer(if (is.null(settings$absolute_max_base_index)) 680L else settings$absolute_max_base_index[1])),
    stringsAsFactors = FALSE
  )
}

assay_default_profiles <- function() assay_profile_from_legacy_settings(list(target = "ITS"))

assay_validate_profiles <- function(df, locus_vocabulary = NULL) {
  df <- assay_coerce_profiles(df)
  if (!nrow(df)) return("At least one assay profile is required.")
  if (any(!nzchar(trimws(df$Assay_ID)))) return("Every assay requires an Assay_ID.")
  if (anyDuplicated(df$Assay_ID)) return("Assay_ID values must be unique.")
  if (any(!nzchar(trimws(df$Assay_Name)))) return("Every assay requires a display name.")
  if (any(!df$Name_Source %in% c("locus", "assay"))) return("Choose Locus name or Assay display name for generated names.")
  if (any(!nzchar(df$Locus_ID))) return("Every assay must use a valid locus identifier.")
  if (!is.null(locus_vocabulary) && any(!df$Locus_ID %in% pitax_coerce_locus_vocabulary(locus_vocabulary)$Locus_ID)) {
    return("Every assay must use a locus registered in the project locus list.")
  }
  if (any(is.na(df$Expected_Amplicon_Length) | df$Expected_Amplicon_Length < 1L)) return("Expected amplicon length must be a positive integer for every assay.")
  if (any(is.na(df$Maximum_Sequence_Position) | df$Maximum_Sequence_Position < 50L)) return("Maximum sequence position must be at least 50 bp for every assay.")
  NULL
}

# Shiny numericInput can emit NULL/NA/empty while the user is typing or while
# updateNumericInput() is flushing. Those drafts are not real committed integers.
assay_editor_integer_is_ready <- function(x) {
  if (is.null(x) || !length(x)) return(FALSE)
  value <- x[1]
  if (is.null(value) || !length(value)) return(FALSE)
  if (is.character(value)) {
    value <- trimws(value)
    if (!nzchar(value) || identical(toupper(value), "NA")) return(FALSE)
  }
  if (length(value) < 1L || is.na(value[1])) return(FALSE)
  parsed <- suppressWarnings(as.integer(value[1]))
  if (!length(parsed) || is.na(parsed[1])) return(FALSE)
  TRUE
}

assay_editor_parse_integer <- function(x) {
  as.integer(suppressWarnings(as.integer(x[1]))[1])
}

# Apply Assay editor fields only when numeric drafts are complete.
# Incomplete values are skipped; invalid complete values are rejected without throwing.
assay_try_apply_editor_inputs <- function(profiles, assay_id = "", editor = list(), locus_vocabulary = NULL) {
  original <- assay_coerce_profiles(profiles)
  if (!nrow(original)) original <- assay_default_profiles()
  assay_id <- assay_scalar_text(assay_id)
  if (!nzchar(assay_id) || !assay_id %in% original$Assay_ID) assay_id <- original$Assay_ID[1]
  idx <- match(assay_id, original$Assay_ID)
  if (is.na(idx) || !length(idx)) {
    return(list(committed = FALSE, reason = "missing_assay", profiles = original, error = NULL, assay_id = assay_id))
  }
  editor <- if (is.list(editor)) editor else list()
  amplicon <- editor$expected_amplicon_len
  max_pos <- editor$absolute_max_base_index
  if (!assay_editor_integer_is_ready(amplicon) || !assay_editor_integer_is_ready(max_pos)) {
    return(list(committed = FALSE, reason = "incomplete", profiles = original, error = NULL, assay_id = assay_id))
  }
  candidate <- original
  locus_id <- pitax_normalize_locus_id(editor$target)
  candidate$Assay_Name[idx] <- assay_scalar_text(editor$assay_name, pitax_locus_display_name(locus_id, locus_id))
  candidate$Name_Source[idx] <- assay_scalar_text(editor$assay_name_source, original$Name_Source[idx])
  candidate$Locus_ID[idx] <- locus_id
  candidate$Locus_Display_Name[idx] <- pitax_locus_display_name(locus_id, locus_id, locus_vocabulary)
  candidate$Forward_Primer_Name[idx] <- assay_scalar_text(editor$forward_primer)
  candidate$Reverse_Primer_Name[idx] <- assay_scalar_text(editor$reverse_primer)
  candidate$Forward_Primer_Sequence[idx] <- assay_clean_sequence(editor$forward_primer_seq)
  candidate$Reverse_Primer_Sequence[idx] <- assay_clean_sequence(editor$reverse_primer_seq)
  candidate$Expected_Amplicon_Length[idx] <- assay_editor_parse_integer(amplicon)
  candidate$Maximum_Sequence_Position[idx] <- assay_editor_parse_integer(max_pos)
  candidate <- assay_coerce_profiles(candidate)
  validation_error <- assay_validate_profiles(candidate[idx, , drop = FALSE], locus_vocabulary)
  if (!is.null(validation_error)) {
    return(list(committed = FALSE, reason = "invalid", profiles = original, error = validation_error, assay_id = assay_id))
  }
  list(committed = TRUE, reason = "ok", profiles = candidate, error = NULL, assay_id = assay_id)
}

assay_project_defaults_from_legacy_settings <- function(settings = NULL) {
  settings <- if (is.list(settings)) settings else list()
  defaults <- list(
    # SangerQC 0.5.0 defaults: Modified Mott trim + independent-apex site engine.
    trim_method = "modified_mott",
    site_decision_engine = "sqc050",
    mott_error_cutoff = 0.05,
    secondary_low_q_min_ratio = 0.52,
    secondary_coincident_min_ratio = 0.60,
    secondary_high_q_min_ratio = 0.80,
    secondary_prominence_ratio = 1.12,
    secondary_apex_radius = 2L,
    secondary_flank_radius = 4L,
    primary_dominance_ratio = 1.25,
    max_reviews_before_read_quarantine = 30L,
    max_review_fraction_before_quarantine = 0.08,
    severe_q = 8L,
    moderate_q = 15L,
    min_center_signal = 90,
    min_mean_q = 20,
    min_q20_fraction = 0.70,
    min_length = 100L,
    window = 25L,
    min_peak_ratio = 3,
    min_relative_signal = 0.20,
    min_len_before_collapse = 350L,
    bad_run_windows = 12L,
    min_usable_len = 400L,
    enable_primer_mapping = FALSE,
    ambiguous_peak_strong_ratio = 1.25,
    ambiguous_peak_moderate_ratio = 1.75,
    ambiguous_peak_min_relative_signal = 0.20,
    auto_correct_min_alt_to_called = 1.80,
    auto_correct_min_alt_to_third = 2.00,
    auto_correct_max_peak_offset = 2L,
    auto_correct_min_relative_signal = 0.50
  )
  for (nm in names(defaults)) if (!is.null(settings[[nm]]) && length(settings[[nm]])) defaults[[nm]] <- settings[[nm]][1]
  defaults
}

assay_resolve_read_settings <- function(profile, project_defaults = NULL, direction = "Unknown") {
  profiles <- assay_coerce_profiles(profile)
  if (nrow(profiles) != 1L) stop("Exactly one assay profile is required to resolve read settings.", call. = FALSE)
  validation_error <- assay_validate_profiles(profiles)
  if (!is.null(validation_error)) stop(validation_error, call. = FALSE)
  settings <- assay_project_defaults_from_legacy_settings(project_defaults)
  settings$target <- profiles$Locus_ID[1]
  settings$assay_id <- profiles$Assay_ID[1]
  settings$assay_name <- profiles$Assay_Name[1]
  settings$assay_name_source <- profiles$Name_Source[1]
  settings$forward_primer <- profiles$Forward_Primer_Name[1]
  settings$forward_primer_seq <- profiles$Forward_Primer_Sequence[1]
  settings$reverse_primer <- profiles$Reverse_Primer_Name[1]
  settings$reverse_primer_seq <- profiles$Reverse_Primer_Sequence[1]
  settings$expected_amplicon_len <- profiles$Expected_Amplicon_Length[1]
  settings$absolute_max_base_index <- profiles$Maximum_Sequence_Position[1]
  settings$sequencing_primer <- if (exists("stage2_normalize_direction", mode = "function")) stage2_normalize_direction(direction) else assay_scalar_text(direction, "Unknown")
  settings
}

assay_migrate_schema5_state <- function(state) {
  if (!is.list(state)) state <- list()
  legacy_settings <- if (is.list(state$settings)) state$settings else list()
  raw_target <- assay_scalar_text(legacy_settings$target)
  resolved_locus <- pitax_normalize_locus_id(raw_target, "")
  if (!nzchar(resolved_locus) || !resolved_locus %in% pitax_locus_vocabulary()$Locus_ID) {
    stop(
      paste0(
        "Cannot migrate project schema 5 to schema 6: the legacy target '",
        if (nzchar(raw_target)) raw_target else "<empty>",
        "' is not in the controlled PITAX locus vocabulary. ",
        "Open the project in Alpha 9.1, set Target/Gene to a supported locus ",
        "(ITS, LSU, TEF1, RPB2, TUB2, CYP51, SDHB, or IGS), resave, and reload."
      ),
      call. = FALSE
    )
  }
  legacy_settings$target <- resolved_locus
  profiles <- assay_profile_from_legacy_settings(legacy_settings)
  defaults <- assay_project_defaults_from_legacy_settings(legacy_settings)
  assignments <- if (exists("stage2_coerce_assignments", mode = "function")) stage2_coerce_assignments(state$read_assignments) else state$read_assignments
  if (is.data.frame(assignments) && nrow(assignments)) {
    assignments$Assay_ID <- profiles$Assay_ID[1]
    assignments$Locus <- profiles$Locus_ID[1]
    if (exists("stage2_coerce_assignments", mode = "function")) assignments <- stage2_coerce_assignments(assignments)
  }
  state$assay_profiles <- profiles
  state$project_defaults <- defaults
  state$settings <- assay_resolve_read_settings(
    profiles,
    defaults,
    assay_scalar_text(legacy_settings$sequencing_primer, "Unknown")
  )
  state$read_assignments <- assignments
  if (is.data.frame(assignments) && nrow(assignments) && exists("stage2_build_architecture", mode = "function")) {
    state$architecture <- stage2_build_architecture(assignments, assay_profiles = profiles)
  }
  previous_log <- assay_scalar_text(state$migration_log)
  bridge_log <- paste0(
    "Migrated project schema 5 to schema 6: the legacy run-level settings became assay profile ",
    profiles$Assay_ID[1], ", and every existing read was linked to that assay."
  )
  state$migration_log <- paste(c(previous_log, bridge_log)[nzchar(c(previous_log, bridge_log))], collapse = " ")
  state
}
