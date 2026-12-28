# Changelog

## 3.12.2 — FASTA export labels

- Distinguish the Excel identity table from trimmed read FASTA and final analysis FASTA in the export dialog.
- Check that a ZIP with both the identity table and final analysis FASTA preserves the workbook, sequence name and bases.

## 3.12.1 — Raw AB1 export filenames

- `upload_raw_ab1` uses assigned final names while preserving the original AB1 bytes.
  Unrenamed files keep their original names. Duplicate filenames receive numeric
  suffixes such as `__2` to prevent overwrites.

## 3.12.0 — SangerQC 0.5.0 site engine as default

Integrates the SangerQC v0.5.0 independent-apex triage rule pack into PITAX as a
selectable site-decision engine and makes it the software default, paired with
Modified Mott trimming.

- **New engine `sqc050` (default):** independent co-centered secondary apex
  (both flanks lower; neighbor-owned shoulders excluded), Phred-aware ratio
  thresholds, `AUTO_RESOLVED_*` audit reasons for shoulders/offsets/dominant
  peaks, and whole-read `FAIL_COMPLEX_TRACE` quarantine (>=30 flagged sites and
  >=8% of the trimmed read). Quarantined / `FAIL_QUALITY` / `FAIL_LENGTH` reads
  leave the Quick Review queue and count as failed reads.
- **All engines remain selectable:** SangerQC 0.5.0, legacy **v1** intensity
  triage, and opt-in **v2** morph-v2.2.
- **Default trim method:** `modified_mott` (still fails explicitly without valid
  PCON; never invents quality). `signal_collapse` remains available.
- **Advanced thresholds:** Mott cutoff, secondary apex/flank/prominence ratios,
  Q-banded secondary ratios, complex-trace quarantine limits, and read-level
  mean-Q / Q20 / length gates are editable and persist in project settings.
- Unit: `site_decision_sqc050_smoke` (ported SangerQC `TEST_RULES.R` cases +
  quarantine). Contracts updated for default labels.

## 3.11.2 — Position-aware primary peak attribution (morph-v2.2)

Independent validation of **v3.11.1** rejected scientific sign-off due to a
primary-peak attribution regression: wide-window summit selection stole
neighboring same-channel peaks (especially clean AA/CC/GG/TT doublets),
inflating `MORPH_DISPLACED_NEIGHBOR_OVERLAP` PENDING on high-quality reads.
**Scientific sign-off remains pending.**

- **morph-v2.2:** prefer a convincing local/owned apex for the current AB1
  call; use neighbor midpoints / valleys for peak ownership; expand beyond
  the local interval only when the local peak is missing or insufficient;
  never assign a neighboring same-channel summit as this base’s apex;
  distinguish true `CLEAR_DISPLACED` from neighbor selection; morphology
  features follow the attributed peak; original AB1 coordinates unchanged.
- **LOCAL_Q / `MORPH_CLEAR_DISPLACED_LOCAL_Q`:** restore high/moderate stratum
  gate; require primary_bc + prominence (small displacement alone is not
  convincing). Poor-quality weak displaced sites stay PENDING.
- Preserve v2.1 genuine-competition corrections and prior 265DMAA regression
  cases. No trim changes; no global threshold retune. **v1 remains default.**

## 3.11.1 — Safety rollback + Automatic Resolution Audit

Independent validation of archived **v3.11.0** found v2 false-CLEAN competition
and displacement/missed-review cases. Scientific validation remains **open**.
**Algorithm and thresholds are frozen** at this tag pending independent review;
final three-engine held-out validation packages are built under
`tests/validation/` without further rule changes.

- **Software default engine temporarily returns to v1.** v2 remains opt-in
  (`morph-v2.1` decision rules; numeric thresholds unchanged).
- **morph-v2.1 competition:** `GENUINE_COMPETITION` no longer dismissed solely
  because `Secondary_rel_fwhm > morph_max_rel_fwhm` (0.50). FWHM stays blob-only.
- **Primary resolution classes:** `CLEAR_DISPLACED`, `DISPLACED_NEIGHBOR_OVERLAP`,
  `POOR_SEPARATION_SAME_CHANNEL`, `MISSING_PRIMARY_APEX`,
  `SYSTEMATIC_REGIONAL_DISPLACEMENT`, with `AB1_peak_coord` /
  `Detected_apex_coord` diagnostics (original coordinates never mutated).
- **LOCAL_Q softener** refused when primary resolution is a review class or
  primary morphology is not convincing (`primary_ok`).
- Validation package builder: unique `read_manifest.csv` rows; 
  `software_default_engine` written from live settings (not a stale hardcode).
- Hierarchy cleanup: hide ineligible Re-trim; compact empty states; QC panels
  mount after trim; BLAST/Taxonomy/Multi-locus primary-action clarity; live
  export preview; keyed chromatogram remount.
- **Automatic Resolution Audit** in QC Overview (click AUTO_RESOLVED):
  collapsible DT, CSV, row → Guided Review; frozen `Initial_state`; Excel sheet
  `Automatic_Resolution_Audit`.

## 3.11.0 — Archived: v2 default + workflow clarity

**Archived release.** Known issues from independent validation: some genuine
competing peaks classified CLEAN; some poorly resolved displaced primaries
retained. Prefer 3.11.1+ defaults until scientific sign-off.

Software freeze for AB1 QC / Quick Review. **Independent scientific validation
of the morphology engine remains pending** (blinded package under
`tests/validation/`).

- **Default site decision engine is v2** (morphology-aware). Thresholds are
  frozen as shipped. Legacy **v1** remains under Advanced Settings.
- Both trim methods preserved (`signal_collapse` default, `modified_mott`).
- Run-wide Quick Review Wizard and regional cluster actions preserved.
- Original AB1 evidence, audit log, `site_review_meta$engine` /
  `algorithm_version` provenance and manual decision history preserved.
- Completely failed reads (`FAILED_TRIMMING` / `ERROR`) are excluded from
  base-level intervention statistics (`samples_failed_excluded`); failure
  status remains in run-level reporting.
- Blinded independent validation package builder:
  `tests/validation/build_independent_validation_package.R`.

- Quick Review screen states are derived from trim-run state plus review-queue
  state: trimming not started, trimming in progress, processed without
  reviewable site tables, empty queue after successful triage (`No sites need
  review`), active review, and completed pass. Empty PENDING alone never shows
  `Quick Review complete`. Save/Load restores cursor/complete without inventing
  completion; Undo after complete returns sites to the queue and clears the
  complete flag.
- Assign topbar gates **Start trimming** and **Re-trim saved project** beside
  the buttons using shared eligibility helpers (`pitax_start_trimming_block_reason`,
  `pitax_retrim_eligibility` / `pitax_saved_retrim_requirements`). Server checks
  use the same rules.
- Empty / blocked surfaces prefer compact `pitax_empty_state` copy with a next
  action instead of tall blank plots or sortable DT `Message` rows.
- Workflow group labels meet stronger contrast; chips can show `needs-input`.
  Assay prioritizes name/locus/primers with a live filename example and folds
  advanced trimming defaults. Assign leads with the identity table and missing-
  field summary; Export keeps Prepare ZIP sticky and clarifies scope.
- Taxonomy uses a divided metric strip (Identity + coverage together; distinct
  best molecular match vs supported level vs close alternatives), a wrap-safe
  decision strip instead of an overflowing decision DataTable, a compound
  Interpretation|Evidence panel, and an explicit score-landscape color-level
  legend. Multi-locus sources lead before the isolate workspace.
- Batch trim and export prepare publish intermediate progress (completed/total
  and failures separately; no fake percent from timers). QC shows a scoped
  skeleton only while trimming is active.

## 3.10.1 — Quality-stratified site-decision validation

- Diagnostics now stratify each read by retained-window Phred (`high` /
  `moderate` / `poor` / `no_pcon`) and export per-read Mean/Median Q, Q20/Q30,
  retained length, pending %, AUTO_RESOLVED, pending-by-rule, and site-level
  v1↔v2 decision changes. Aggregate pending across mixed-quality AB1s is **not**
  a success metric.
- v2 LOCAL_Q softener (`MORPH_LOCAL_Q_PRIMARY_OK`) applies only on **high** and
  **moderate** reads when primary signal is adequate and morphology is not
  genuine competition / unresolvable. Poor-quality reads keep LOCAL_Q flags.
- Aspirational &lt;10 decisions/read is documented for **high-quality reads only**.
- v2 remains **opt-in**; default stays v1 pending manual chromatogram validation.

## 3.10.0 — Morphology-aware site decision v2 (opt-in) + regional Quick Review

- Add opt-in **site decision engine v2**: full-trace morphology (local baseline,
  baseline-corrected ratios, prominence, relative FWHM, secondary peak
  existence/alignment, neighbor-shoulder detection, broad/dye-blob and regional
  noise). A high secondary-to-primary intensity ratio alone no longer forces
  `PENDING` when the secondary signal is not a genuine competing peak and the
  primary call remains convincing. Artifact classes are stored on `site_review`.
- Default engine remains **v1**. Promote v2 only after diagnostics + manual
  chromatogram accuracy validation on the regression AB1 set.
- Quick Review adds **PENDING cluster** context with regional actions: Skip
  region, Keep unresolved as N, Suggest trim (when cluster touches a trim end),
  Flag for resequencing, Expand for individual review. No bulk confirm of
  originals. Per-base audit and curation contracts are preserved.
- Diagnostics harness:
  `tests/validation/site_decision_diagnostics_harness.R` (pending per sample /
  by rule / Q distribution / positions / clusters; signal-collapse vs Mott).
  Unit: `site_decision_morphology_smoke`.
- Assay setting `site_decision_engine` (`v1`|`v2`); rebuild preview reports
  engine used. Original traces, basecalls, `*_initial` freeze and downstream
  invalidation unchanged.

## 3.9.0 — SangerQC-style AB1 site triage + Quick Review

- Active AB1 per-site triage (ported from SangerQC): centered secondary ratio,
  peak-offset, Phred/PCON-gated rules, `RETAINED` vs `AUTO_RESOLVED` vs
  `PENDING`. PENDING sites are masked to `N`. Never auto-assigns A/C/G/T from
  secondary channels. Missing/invalid PCON is explicit — quality values are
  never invented.
- `PENDING_initial` (and related initial counters) freeze at end of automation
  and stay immutable; intervention stats keep `RETAINED` and `AUTO_RESOLVED`
  strictly separate. `% avoided` =
  `AUTO_RESOLVED_initial / (AUTO_RESOLVED_initial + PENDING_initial)`.
- Selectable trim method: **signal_collapse (default)** or **Modified Mott**
  (requires valid PCON; fails explicitly otherwise). Default is unchanged.
- Split PROCESS into **QC Overview** and **Quick Review**. Advanced
  sample-centric inspection remains on Overview. Quick Review is a run-wide
  PENDING queue with single-click decisions, keyboard shortcuts, shared
  curation/audit/Undo-Redo, **Enter = Skip** (stays N / unresolved), and no
  wrap after completion.
- Legacy projects never silently rebuild site decisions; rebuild requires
  preview + confirm. Active-sequence changes continue to invalidate affected
  consensus / BLAST / taxonomy via `commit_curated_result`.
- Validation harnesses: `tests/validation/sangerqc_compare_harness.R` and
  `tests/validation/manual_chromatogram_accuracy_harness.R` (skip without
  local AB1/truth inputs). Unit: `site_decision_smoke`,
  `quick_review_queue_smoke`.

## 3.8.13 — Peak Position Offset + IUPAC preservation

- Guided Review adds **Peak Position Offset** for each dye channel (trace
  samples and normalized base spacing), plus signal-strength and peak-morphology
  summaries (width / plateau / edge). A short scientific interpretation
  distinguishes a strong but shifted peak from a centered moderate peak and
  never prefers signal strength alone. Metrics are supporting evidence only:
  AB1 traces, basecaller quality and automatic calls are unchanged; no new
  automatic base correction is introduced.
- Per-position diagnostics are computed locally for the open Guided Review
  position and cached with the session peak-evidence cache so Continue /
  mark-reviewed stay responsive.
- `sanitize_dna()` now preserves the full IUPAC alphabet
  (`A C G T R Y S W K M B D H V N`), mapping unknown symbols to `N` so sequence
  length and base positions stay aligned. Primer matching keeps the historical
  ACGTN-only path via `sanitize_primer_dna()`.
- `reverse_complement()` correctly maps all IUPAC codes (`W↔W`, `R↔Y`, `M↔K`,
  `B↔V`, `D↔H`, and the rest). Curated ambiguity codes remain intact through
  manual edit, project save/load, consensus sanitize/RC, BLAST query prep and
  FASTA export.
- UI notes clarify that **W means A or T biologically**, but NCBI BLAST does
  not necessarily award a full match score for W versus A or T.
- Tests: `peak_position_diagnostics_smoke`, `iupac_sequence_preserve_smoke`,
  and compact Guided Review contract coverage for the interpretation panel.

## 3.8.12 — On-demand QC plots + Trim/QC panel cleanup

- Stop auto-rendering the Trim/QC **QC signal metrics** plot after every
  base edit, trim or Reviewed mark. Add **Generate / Refresh QC Plots** so
  the on-screen plot is built only on demand, with a per-sample session
  cache and **Not generated / Current / Outdated** status. Guided Review
  local chromatogram updates remain real-time; scientific QC metrics and
  `draw_qc_metrics` / `write_qc_plot_png` algorithms are unchanged.
- At **Prepare ZIP**, refresh the export snapshot from live project state
  and regenerate QC PNGs from that snapshot (never from the display cache).
- Collapse **Re-trim saved project** and **Stage 1 | AB1 evidence audit**
  by default; remove the nested **Open evidence audit** toggle.
- Stack Guided Review **Single base / unresolved** (and IUPAC) labels
  above their controls instead of beside them.
- Performance Diagnostics: `qc.signal_metrics_plot` is recorded only on
  Generate. Continue/Confirm no longer pay metrics-plot redraw cost in the
  same reactive flush (verify with Enable diagnostics → Continue/Confirm
  series → Export CSV; expect no `qc.signal_metrics_plot` rows during
  those cycles). Before this change that operation ran on every curation
  commit; after, Continue/Confirm medians exclude that plot work by
  construction.
- Add `qc_plot_ondemand_smoke` regression coverage.

## 3.8.11 — Continue-cycle performance probe depth

- Coalesce Performance diagnostics table refreshes with `session$onFlushed`
  so summary/recent updates run after the measured Continue flush instead of
  inflating it.
- Measure server render cost for the Continue update cycle: ambiguous-peak
  summary/table, guided title/side/advanced UI, plus diagnostic table self-cost
  (`publish = FALSE` to avoid re-entrancy).
- Expand the browser probe: click → first `shiny:message` → tracked output
  `shiny:value` events → `shiny:idle`, with phase rows in the CSV when
  diagnostics are enabled.
- Add a console-only stopwatch (`localStorage.pitaxPerfConsole=1` or
  `window.__PITAX_PERF_CONSOLE__`) and `window.__pitaxPerfLog` so Continue
  series can be timed with diagnostics OFF for overhead comparisons.
  Still records no DNA, read names or paths.


## 3.8.10 — Guided Review Focus / Full Y-scale

- Add a display-only **Focus Scale** for the Guided Review local
  chromatogram: Y limits follow a robust local intensity envelope so a
  single outlier spike (for example 3,000) no longer flattens typical
  competing peaks (500–1,000).
- Add an immediate **Focus Scale / Full Scale** toggle above the local
  plot. Focus marks clipped peaks at the display ceiling with a dashed
  guide line and triangular markers; Full restores the absolute local
  maximum. Stored AB1/trace values, QC metrics and base calls are
  unchanged.
- Raise the local plot height from 195 px to 260 px while keeping the
  external A/C/G/T legend, readable base letters and always-visible
  Trim left / Trim right controls. Compact modal constraints remain.

## 3.8.9 — Development timing probes + guided QC trace layout

- Add an **opt-in, removable developer-only Performance diagnostics** section
  under Trim & QC (off by default). All measurements are kept only in the
  current Shiny session; they are never saved in the project. Enable it to
  see median, 95th percentile and maximum operation timings, recent events
  and a CSV download; Clear removes current-session timing events.
  The recorder holds at most 600 timing rows and records no DNA, read names
  or sequence data.
- Measure server-side guided review open/next, local and full chromatogram
  rendering, peak-flag calculations, QC summary updates, curation commits,
  incremental analysis-group rebuild and full-project fallback, plus saved
  project read/restore and Assign table rendering. Add a
  separate opt-in browser click-to-Shiny-idle measurement for comparison;
  browser times include round-trip work but are not final image-paint times.
  Development diagnostics are only enabled by explicit opt-in.
- Fix the four-channel **A/C/G/T trace legend occluding base labels**:
  render a small, color-matched legend OUTSIDE the plot rather than drawing
  it on top of the peak/base-call area.
- Restore **always-visible left/right manual trim buttons** directly below
  the local chromatogram for positions within the retained region. Keep
  the existing confirmation and history behavior; when the position is
  outside the retained sequence, clearly explain why trim is unavailable.
- Keep the guided review compact. Add regression coverage for the visible
  trim controls and legend, and performance-recorder behavior. The
  scientific algorithms and project file schema remain unchanged.

## 3.8.8 — Compact, quick guided chromatogram review

- Compact the Guided Review dialog for fast repetitive review without
  routine vertical scrolling on desktop: reduce the nine-base trace
  preview from 300 px to 226 px and widen the workspace.
- Present a focused two-column summary of key evidence. Keep **all**
  scientific signal diagnostics and N-specific review hints accessible
  under an optional collapsed "Full signal evidence" disclosure.
- Keep A/C/G/T/N, manual IUPAC selection (including M/V), and Continue,
  Change base, Flag & continue readily visible. Move advanced trimming
  actions under a separate collapsed disclosure; neither changes the
  underlying curation logic or adds automatic corrections.
- Tighten paddings, controls and modal margins. Bound modal height to
  the browser viewport and allow internal scroll only for unusually
  short/mobile viewports or manually expanded details. Small screens
  retain safe layout without clipping controls.
- Add structural regression contract to CI and local R test runner.
- No project schema changes or changes to base calls, peak evidence or
  downstream analysis.

## 3.8.7 — Fix IUPAC dropdown character encoding

- Replace Unicode em dashes in manual base and IUPAC ambiguity selectInput labels with ASCII-safe parentheses, preventing visible UTF-8 byte sequences (e.g. `<e2><80><94>`) on Posit Connect instances with non-UTF-8 R locales.
- Retain exactly the same selectable nucleotide/IUPAC values, manual editing semantics and scientific provenance.
- Add regression assertions that all selectInput choice labels are ASCII-only, including `G (guanine)`, `M (A/C)` and `V (A/C/G)`.

## 3.8.6 — Full manual IUPAC ambiguity + faster guided QC editing

- **Guided peak review:** Preserve quick A/C/G/T/N choices and expose the
  complete **IUPAC DNA ambiguity alphabet** as a separate operator-controlled
  dropdown, including M=A/C and V=A/C/G (also R/Y/S/W/K/B/D/H). Require
  explicit selection and confirmation; never infer a mixed call solely from
  dye dominance. Existing N calls remain N unless explicitly edited.
- Accept all valid IUPAC codes in manual base-curation, persist them in
  the project, render the resulting letters on chromatograms, preserve
  edit audit/history and output them through the Stage 3/FASTA paths.
- **Performance:** Replace the non-interactive 9-base guided preview Plotly
  with a light static raw-trace preview (the main full-read Plotly remains
  interactive). Suspend expensive main Plotly redraws while reviewing and
  refresh once upon leaving the guided editor.
- Cache the currently inspected read's per-base flag and N-peak diagnostics
  across review-only actions; only an actual base edit, trim change, scope or
  evidence/settings change triggers recomputation. Cache holds one read per
  session, not all 50 chromatograms.
- Update only the changed read's QC summary on curation rather than
  rebuilding all stored chromatograms. Incrementally rebuild the affected
  Stage 3 analysis group (one simple read or one Forward/Reverse pair)
  instead of re-aligning all the other reads. Fall back to full rebuild
  when stored architecture, assignments or consensus settings differ.
- Retain unrelated manually curated consensus records and preserve the
  existing per-analysis-sequence BLAST/taxonomy invalidation behavior.
- New unit tests cover M/V and all IUPAC codes, persistence, undo, lightweight
  plot, 50-read incremental rebuild, paired-read updates and safety fallbacks.
  No project schema migration required.

## 3.8.5 — Guided peak-review modal reopening fix

- Fix an ambiguous-peak row that could be opened only once after Close:
  DataTables single selection did not emit another event for the same selected
  row. Route EVERY left click through an explicit Shiny event carrying the
  actual raw Position, independent of table ordering, paging or filtering.
  Right-click continues to open the same review.
- Reset the guided modal state after outside-click, ESC or X dismissal, not
  only after its Close button. Force a fresh user click to remount a previously
  dismissed shell and guard delayed dismissal messages with generation tokens.
- Keep the in-modal Continue/Flag & continue navigation working without
  remounting the dialog between positions.
- Add a focused regression contract to R preflight and the local test runner.


## 3.8.4 — Re-trim saved projects without AB1 re-upload

- Add **Re-trim saved project** from Assign and **Preview re-trim** from
  Trim & QC (all saved reads or only the selected read).
- Apply the same automatic trim algorithm to the immutable original
  calls/trace/peak positions and per-read trimming settings already
  included in a saved .sangerproject. No new upload or repeat Assay/Assign
  work. The read IDs, isolate/assay/locus/direction mapping, final names,
  original AB1 evidence and manual base substitutions remain intact.
- Show before/after bounds, lengths and which sequences would change,
  with a separate confirmation step. A legacy project missing original
  trace/positions/settings is blocked before any partial update.
- New auto-trim boundaries replace previous manual trim bounds. Preserve
  the previous summary, bounds and curated sequence in the read's
  re-trim history; retain its curation audit while clearing obsolete
  undo/redo snapshots for changed reads.
- Preserve unaffected BLAST/taxonomy evidence. Flag only analysis records
  dependent on changed source sequences as stale, requiring a Stage 3
  rebuild. Never resubmit BLAST automatically. During rebuild, retain
  previously reviewed consensus records (and their audit history) when
  their source sequences, identities and algorithm settings are unchanged.
- Add 50-read regression covering atomic processing, names/assignments,
  manual base edits, idempotence and legacy error handling.
- Project schema unchanged.


## 3.8.3 — N-call evidence and readable BLAST retrieval

- For unresolved AB1 N calls, show the strongest dye channel, the ratio
  to the next channel at the candidate peak, available original PCON
  basecaller quality, and a conservative local peak-prominence/separation
  indicator. Broad/overlapping plateaus remain unresolved; these are
  review hints, not automatic base calls. A reviewed N defaults to N in
  the base-choice panel until an explicit user selection.
- Display N-specific evidence in the flagged-position table, guided-review
  metrics and chromatogram hover information.
- Replace concatenated WAITING RID messages in selected and batch BLAST
  retrieval notifications with compact summaries. Pending job/RID details
  remain available in an expandable table beside the batch summary.
- Explain that NCBI RTOE is an initial estimate, not a guaranteed deadline,
  and WAITING is not an error; no change to RID status, polling schedule,
  or resubmission behavior.
- Add unit regressions and CI execution for both changes. No schema change.


## 3.8.2 — N-aware trim-window quality check

- Fix automatic trimming falsely accepting N-rich starting windows: missing
  peak ratios are now counted as unsuccessful positions rather than removed
  from the quality-window denominator.
- Clarify in the chromatogram that N is an unresolved original AB1 base call
  (or an upstream non-ACGT call normalized to N), not an automatic PITAX call
  based on chromatogram color. Manual curation remains explicit and audited.
- Add a focused regression test for N-rich, fully unresolved, 80%-pass and
  clear-call windows. No base is automatically substituted from dye dominance.


## 3.8.1 — Faster guided review and explicit base choice

- Guided local chromatogram now renders only the visible ±4-base window instead
  of rebuilding the full-read Plotly chart on every position.
- The review panel stays open while advancing, avoiding full modal teardown.
- Base editing always exposes A/C/G/T/N as radio choices in the panel and again
  in the confirmation dialog, including when the current call is N.
- N calls are highlighted in the local view and metrics.


## 3.8.0 — Guided local QC peak review

- Ambiguous-peak curation now opens a guided local-review panel from a table
  row, chromatogram marker, or the Review next action.
- The panel shows a local chromatogram (~4 bases on each side) with a dashed
  marker on the selected position, plus position metrics beside it.
- Primary actions: Continue (mark reviewed and advance), Change base (confirm
  edit and advance), and Flag & continue (keep Active, defer for the current
  pass, and advance).
- Advanced trim actions remain available in the panel; sequence edits still
  require explicit confirmation and stay in the curation audit log.


## 3.7.0 — Structured Custom FASTA Header Builder

- Replaced the fragile free-text template / multi-observer Header Builder with a
  single authoritative, versioned profile model (`header_schema = 2`).
- Users build Sequence Library-compatible headers by choosing fields from a
  categorized library, dragging/reordering them, and saving named profiles.
  Raw `{Field}` editing is no longer required.
- Canonical export tags follow the Sequence Library parser contract
  (`organism`, `isolate`, `locus`, `assay`, `molecule`, `seq_date`, …). Group B
  experimental fields remain selectable but are documented as Notes-folded
  downstream. Custom fields are marked Extras.
- Experiment is never reinserted automatically after removal.
- Persistence is honest and layered: unsaved draft, verified browser
  localStorage (profiles only), `.sangerproject` (profiles + Record_Key values),
  and portable JSON import/export. Save-to-browser acknowledges only after
  read-back verification.
- Legacy template configs migrate in place with `legacy_backup` and warnings;
  metadata values keep stable `Record_Key` associations.
- Existing short/rich FASTA modes, ZIP packaging, and the 18-record export
  regression remain covered. New model, parser round-trip, and Playwright UI
  tests exercise drag/reorder/save/reload persistence.


## 3.6.7 — Explicit metadata removal and deployment version visibility

- Display the live application version in the Export dialog title, so deployment mismatch is immediately apparent.
- Add separate Remove from active header and Delete field permanently actions. Removing a token preserves metadata; permanent deletion is blocked when a saved template still references the field.
- Add regression tests for removing Experiment, preserving fields and preventing deletion of referenced fields.


## 3.6.6 — FASTA metadata field lifecycle and editor consistency

- Fixed an inconsistent field lifecycle: v3.6.4 made the metadata editor active-template-only, but adding a new field registered it without activating it. The field was silently hidden while a second attempt failed as duplicate.
- Creating a metadata field now automatically inserts a matching token into the active draft, immediately enabling that field in the per-record editor and bulk field selector.
- Added a permanent **all registered fields** list (active/inactive status), plus an explicit **Use selected field in header** control. Removing a token from the header hides its editable column but never silently deletes a field or values stored for other templates.
- Re-entering an existing field (case-insensitive) reuses and activates it instead of generating a confusing duplicate-field error; reserved names remain prohibited.
- Guarded reactive Shiny textarea updates from overwriting programmatically changed drafts during Add/Load/Save and synchronized the selected draft when Export is reopened.
- Added (1) pure-R metadata lifecycle/serialization tests, (2) existing 18-read full ZIP regression, and (3) Chromium browser end-to-end tests executing the actual Shiny header-builder stage for creation, metadata editing, activation, duplicate reuse and named Save/Load.


## 3.6.5 — Reliable browser ZIP download after preparation

- Fixed silent non-starting downloads after ZIP preparation: the v3.6.1 two-phase download used a `downloadButton` nested under `display:none` and triggered an asynchronous JavaScript synthetic click. Shiny suspends hidden download handlers by default, and browser security can suppress synthetic downloads.
- Export dialog now has explicit, accessible steps: **1. Prepare ZIP** and, once successfully created, a visible native Shiny **2. Download ready ZIP** button. No download link is rendered before the file exists.
- Set `suspendWhenHidden = FALSE` for the registered ZIP download handler and removed the fragile synthetic-click code.
- Reset/clean up previously prepared ZIPs when the export dialog is reopened or a new package is prepared, preventing stale downloads.
- Added a byte-for-byte prepared ZIP transfer test and a full headless Chromium test of the same visible download-button helper plus actual Shiny downloadHandler HTTP delivery.


## 3.6.4 — FASTA template activation and export-plan isolation

- Fixed the reproduced export-plan crash: recursive `modifyList()` tried to merge an 18-row `header_config$values` table into the default zero-row table, triggering `replacement has 18 rows, data has 0`. Selection settings now use a top-level merge and preserve the complete metadata table. Additional per-component availability isolation prevents unrelated extractor failures from blocking valid exports.
- The FASTA metadata editor now shows only fields referenced in the active header template; removing `experiment="{Experiment}"` removes that column from the active editor and from export requirements. Other saved templates may still use the shared `Experiment` metadata definition.
- Save reads the actual edited template text; the active export template is shown explicitly to verify exactly what is selected for export.
- Fixed ZIP packaging to use paths relative to the export root; the end-to-end R test exposed an unexpected temporary parent directory in downloaded archive paths.
- Added R regression tests with 18 records, a simulated unrelated component 18-rows-to-0 error, an actual 18-read FASTA ZIP with per-record headers and manifest, and Save/Load field visibility.


## 3.6.3 — Export zero-row robustness and diagnostic hotfix

- Hardened Excel export of empty tables: zero-row data frames (including tables with column names but no records) are replaced with a single explanatory row, avoiding downstream data-frame row-count failures.
- Added a one-click "Select FASTA files only" action in the shared Export dialog so users needing sequence files can omit unrelated spreadsheet, plot and raw components.
- Added phase-specific error reporting to export preparation and ZIP writing. Any recurring errors now identify whether they originated in selection, plan building, FASTA generation, workbook writing, RUN_INFO or ZIP packaging.
- Added regression coverage for zero-row / 18-column tables and precise invalid-header error context.


## 3.6.2 — Emergency Shiny startup syntax fix

- Fixed a missing comma between two `div()` elements in `R/export/dialog_ui.R` (line 164) introduced in the 3.6.1 help text, which caused an `unexpected symbol` R parse error and prevented the application from starting on Posit Connect Cloud.
- The existing `tests/preflight/parse_all_r_sources.R` detects this exact class of failure and must pass prior to deployment.


## 3.6.1 — Custom FASTA export hotfix

- Fixed a wrongly escaped FASTA-header validation regex in the writer that rejected ordinary metadata text containing "r"/"n" and triggered HTTP 500 during ZIP generation.
- Fixed stale input text overriding a saved/loaded header template: only tokens in the active template are required; omitted Experiment/Seq_Date fields are no longer demanded by the preview.
- Preview is now scoped to sequence components actually selected for export instead of unrelated project record families; required metadata fields are shown explicitly.
- Replaced direct export download with a two-phase Shiny prepare-and-download flow. Export ZIPs are created and checked before the browser starts downloading; errors show actionable notifications in the modal rather than an HTTP 500 page.
- Added regression tests for excluding optional experiment, the full research header, the writer's former r/n rejection and inline error feedback.


## 3.6.0

- Added Custom FASTA Header Builder to shared Export: reusable tokenized templates, per-record custom metadata, table cell editing, selected/all bulk edits, and a live preview of the exact headers.
- Added portable CSV import/export for named templates; project-specific templates, drafts, custom field names and metadata values survive Save/Load and Share Project.
- Custom FASTA headers support read, analysis/consensus, BLAST query and multi-locus sequence exports without changing read identity, internal naming, biological assignment or the FASTA filename.
- Strict validation blocks unknown/missing template tokens, line breaks, FASTA header injection and duplicated primary sequence IDs. Each custom export includes FASTA_header_manifest.csv and the template/field list in RUN_INFO.
- Added coverage for generated FASTA ZIP content, bulk metadata model, template validation, uniqueness, and serialized project persistence. No schema bump: the additional project state field is optional for existing schema-6 projects.


## 3.5.2

- Fixed the Ambiguous peak review header-to-column alignment by using one DataTable with native horizontal scrolling rather than separate scrollX header/body tables.
- Made per-record FASTA files the default export layout so files and headers carry the full assigned Final_Name. Combined and per-isolate/locus exports remain available for grouping.
- Sequence export now prefers explicit read-assignment Final_Name over a stale isolate-only rename-map value (e.g., 320_TEF_R rather than 320), and disambiguates sanitized filename collisions.
- Added regression coverage for table alignment structure, per-read FASTA ZIP output and headers, grouped behavior, and stale legacy rename maps.

## 3.5.1

- Added a per-assay Locus name / Assay display name choice for generated read and sequence names. Existing profiles default to locus naming.
- Naming choices follow the active profile, survive Save/Load and Share Project, and propagate to Assign, analysis/consensus, BLAST inputs and sequence exports without changing biological locus identity or pairing keys.
- Fixed custom locus selections and assay edits reverting when switching profiles: editor updates are tied to the loaded profile and revision. Added a real-browser persistence regression covering two custom loci, profile switching and fresh-session project reload.
- Naming changes invalidate outdated analysis names. Conflicting paired labels and duplicate generated names are reported explicitly.

## 3.5.0

- Assay setup now adds project-local loci and edits their display names beside the locus dropdown. Saved locus IDs stay stable, aliases/duplicates/invalid IDs are checked, and custom and unused loci survive Save/Load and Share Project. Existing schema-6 files default to the built-in locus list.
- Assignment text edits now explicitly choose existing isolate codes or copying source barcodes into isolate codes. Source IDs remain immutable; matching uses literal text, supports empty replacements and checked/all row scope, and reports matched/changed counts instead of a misleading success when nothing matched.
- Loaded projects now synchronize read identities when the assay locus changes without re-uploading AB1 files. Fixed loader/table message callbacks to use the required Shiny handler signature.
- Added behavioral and real-server tests for locus editing, actual AB1 processing, project round-trips, pending table edits, replacement scope and analysis invalidation.

## 3.4.0

- Rebuilt result Export as one shared package builder available from the header and every workflow stage.
- Added an explicit export-component catalog with availability states (available / partial / not created / stale / blocked), frozen snapshots, Excel/FASTA/PNG writers, and required RUN_INFO.txt metadata.
- Migrated Assign, QC, Consensus, BLAST, Taxonomy and Multi-locus result downloads onto the shared dialog while keeping Save project and the blank assignment-key template as separate non-result downloads.
- Complete packages can now include BLAST, taxonomy and multi-locus evidence when those layers exist; chromatogram PNGs are generated explicitly from per-read processing settings.
- Added behavioral export-engine tests covering pre-trim Assign export, pending edits, row/column selection, sequence roles, BLAST partial states, mixed sample readiness, and package contents.
- Updated stale reflection and BLAST contract markers so they match the current project-load and curation invalidation code paths.

## 3.3.0

- INTEGRATE accumulates imported `.sangerproject` files across Add clicks (`rv$multilocus_imports`) instead of replacing the previous selection, so 3+ loci can be queued without picking every file in one dialog.
- Queued imports show a removable list; Build uses current session (optional) plus the accumulated queue. Duplicate fingerprints are skipped.
- Stage 4 continues to require at least two distinct loci (minimum, not a ceiling). Concordance/conflict logic is unchanged and already N-locus aware.
- Help and Stage 3/4 docs no longer describe a hard one-locus-per-run / two-source ceiling for Alpha 10 multi-locus work.

## 3.2.1

- Fixed Share Project open (`?share=`): load now runs inside a reactive `observe` so restoring `rv` no longer crashes with "Can't access reactive value outside of reactive consumer" (local and Connect).
- Share open keeps a short session status line; verbose snapshot/version/BLAST-normalization load copy is no longer shown.

## 3.2.0

- Share Project creates an immutable server-side snapshot and a possession-based `?share=<TOKEN>` link (1/3/7 day expiry, default 3 days). Each open starts a new independent session from the snapshot; changes are not synchronized.
- Snapshots reuse the existing `.sangerproject` bundle format wrapped with share metadata under `data/shared/`; expired/unknown tokens fail safely with cleanup on create/open/startup.
- Removed the internal consensus success toast ("Stage 3 sequence gate is green" / ready-for-BLAST notification). Errors from the Stage 3 gate still notify.

## 3.1.2

- BLAST auto-check now shows a sticky notification, Batch status line, progress bar, and status-card highlight while the NCBI request runs (not only a busy/disabled table).
- Simplified auto-wait copy to "Waiting for the first automatic NCBI check (after RTOE)." (removed "armed").
- Consensus ready notification now says sequences are ready for NCBI BLAST instead of "Stage 3 sequence gate is green."

## 3.1.1

- BLAST status shows clearer automatic-retrieval state (armed / active / in progress / stopped) and elapsed time only; removed next-check countdown copy. Auto-poll paints an in-progress line before the NCBI request.
- Trim & QC empty states no longer surface as red `nchar` / plot errors on `amplicon_overview`; missing or stale sample selection stays quiet and does not pick another sample.
- Empty Plotly placeholders now set `type = "scatter"` and `mode = "markers"` to silence "No trace type/mode" warnings.

## 3.1.0

- BLAST now schedules automatic NCBI status checks from RTOE (first check at max(RTOE, 30s) + small buffer; then up to 3 automatic attempts total with 60s / 90s waits).
- RTOE is also the minimum wait before manual Check now; after three unsuccessful automatic checks, auto-poll stops and the user must retrieve manually (still the same RID — not a FAILED/TIMEOUT state).
- Job status banner separates UI elapsed refresh from actual NCBI checks and shows automatic check progress / stopped messaging.
- Pending BLAST jobs loaded from a saved project do not resume aggressive auto-poll; use Check now.
- Fixed BLAST jobs DataTable header/body column alignment (scrollX desync).

## 3.0.7

- BLAST job status now emphasizes elapsed time since submission, with clearer WAITING/poll messages (RID, RTOE, last checked) instead of a bare "still running" line.
- BLAST jobs table adds a live Elapsed column for in-flight jobs; batch submit/retrieve status includes elapsed and step counts.
- Progress bars for trimming, BLAST batches and taxonomy batches show i/n detail and elapsed time where useful.
- Product note: marker limits remain user-assigned (assays/settings); a global multi-session NCBI scheduler remains a later Stage 5 item.

## 3.0.6

- Fixed workflow navigation: step chips are Shiny actionButtons (no blocking overlay on click); green markers mean real completion only, not visit order or default Assay settings.
- Highlighted the current step chip more clearly (full blue chip).
- Moved Project session into the app header; placed the product tagline under the logo; moved Help under the version badge.
- Nested Project read model compactly under Raw AB1 files on Upload.
- Trim & QC empty message now appears only when no AB1 files are present; visiting QC after a normal upload no longer floods false errors.

## 3.0.5

- Replaced the Bootstrap pipeline tab strip with a gated Steps UI organized as SETUP / PROCESS / IDENTIFY / INTEGRATE, plus unnumbered OUTPUT (Export) and Help.
- Stepper allows return trips only to already unlocked steps; Continue/action gates unlock the next step.
- Moved Export out of the scientific linear path; Continue after PROCESS goes to NCBI BLAST. Export remains available from the project bar / OUTPUT chip when analysis sequences are ready.
- Removed the JS Rename-before-QC DOM reorder and the per-page bottom workflow schema footer; step numbers follow the real user flow.
- Added a multi-assay editor on the Assay screen (add/remove/select profiles) while keeping shared project trimming defaults.
- Allowed multiple loci inside one project (Stage 3 locus gate and Stage 4 source validation) so INTEGRATE can build from the current Alpha 10 session.
- Expanded the server module list with `05_workflow.R` and updated workflow/structure contracts.

## 3.0.4

- Removed the byte-level logo MD5 regression guard. `www/logo.png` remains a required asset, but logo artwork may change without failing the structure contract.
- Fixed asymmetric downstream invalidation after manual curation: clearing the consensus set now marks BLAST/taxonomy stale for every prior analysis ID, not only the edited read.
- Included `Assay_ID` in the assignment identity signature so same-locus assay swaps invalidate consensus/BLAST before the multi-assay editor lands.
- Schema 5 to schema 6 migration now rejects unknown or free-text legacy targets such as `Other` instead of silently remapping them to ITS; the load path surfaces the error.
- Taxonomy now binds only to the latest READY BLAST RID for a sample.
- BLAST retrieve re-checks consensus revision against the active analysis sequence and marks mismatched jobs STALE.
- Added group 16 reflection follow-up correctness smokes; the Windows runner now has 16 groups.

## 3.0.3

- Test-harness stabilization patch: fixed the undefined `app_dir` reference introduced by the 3.0.2 project-structure preflight.
- Moved R syntax validation to a dedicated preflight that parses every application, test, and script R file before test group 1; this catches invalid string escapes and other parse failures before the numbered suite starts.
- Test-runner success output now reads the current version from `VERSION.txt`, preventing stale hard-coded release labels.
- Installed the user-approved canonical PITAX logo as `www/logo.png` and added a byte-level MD5 regression guard so older logo assets cannot silently return.
- No schema, scientific algorithm, workflow order, folder organization, BLAST/taxonomy logic, QC logic, or consensus behavior changed.

## 3.0.2

- Test-suite hotfix only; no application runtime, UI, scientific logic, schema, assets, or folder changes.
- Fixed invalid R string escapes (`\|` and `\-`) introduced in regression-test markers during the 3.0.1 ASCII-safe punctuation conversion.
- Added a static preflight check to the project-structure contract so invalid punctuation escapes in R test sources are caught before the numbered test groups run.

This file records changes that affect the way the pipeline behaves, presents results, or stores project data. Small internal refactors are omitted unless they change something visible or scientifically relevant.

## 3.0.1

- Encoding stabilization patch only; no folder reorganization, scientific logic, schema, or logo changes.
- Removed runtime Unicode escape sequences from UI/server/browser strings and replaced them with ASCII-safe display equivalents to prevent literal `<U+XXXX>` and locale-dependent mojibake on Windows/Shiny hosts.
- Updated the project-structure regression contract: runtime source remains ASCII-safe and now also rejects `\uXXXX` escapes that can leak as literal Unicode placeholders.
- Adopted PITAX X.Y.Z versioning: X = major/dramatic tool change, Y = incremental feature/improvement release, Z = fixes/stabilization.

## 3.0.0-alpha.10.3
**Encoding and release-process recovery**
- Removed all raw non-ASCII characters from runtime R and JavaScript source; UI punctuation and symbols now use ASCII Unicode escapes so Windows and Connect render the same text independently of locale.
- Removed source-time encoding conversion entirely because runtime source files are now ASCII-only.
- Added a contract that scans every runtime R, JavaScript and CSS source file and fails if a raw non-ASCII byte is introduced.
- Updated `Git.BAT` to fetch and detect a remote-ahead or diverged branch before tests and commit, while still retrying a previously committed local push when there are no new file changes.
- Release archives no longer include `.git`; updates must be copied over the existing Git working folder so repository history and credentials remain local and current.

## 3.0.0-alpha.10.2
**Cross-platform source-encoding startup hotfix**
- Fixed the Connect Cloud startup failure at `assay_profiles.R:35` caused by forcing UTF-8 conversion after the Linux worker fell back to the `C` locale.
- Added a platform-safe source helper: Windows explicitly decodes source files as UTF-8, while Linux/Connect retains the source bytes without locale-dependent conversion.
- Replaced the Greek alpha/beta aliases in the new assay-domain source with ASCII Unicode escapes, preserving their runtime values without requiring non-ASCII parsing during startup.
- Updated the structure contracts to protect both the Windows mojibake fix and the Linux/Connect startup path.

## 3.0.0-alpha.10.1
**Alpha 10 foundation: schema 6, controlled loci and assay provenance**
- Added the schema-6 assay domain with a controlled locus vocabulary; removed the free-text `Other` locus option from the assay screen.
- Split assay-specific fields (locus, primers and length limits) from project-level trimming defaults.
- Added persistent `assay_profiles` and `project_defaults` state and linked every read to an explicit `Assay_ID`.
- Made read locus and direction-specific primer provenance resolve from the assigned assay profile instead of editable locus text.
- Added the direct schema-5 to schema-6 migration: the former run-level settings become one assay and all existing reads are linked to it without changing read, BLAST or taxonomy evidence.
- Blocked speculative loading of project schemas 1–4; those projects must first be opened and resaved with the frozen Alpha 9.1 application.
- Added assay metadata to project architecture and checkpoint exports.
- Fixed Windows mojibake such as `<c2><b7>` and `<e2><80><94>` by loading every application and server module explicitly as UTF-8.
- Expanded the Windows test runner to 15 groups with multi-assay, controlled-vocabulary, dangling-reference and schema-5 migration coverage.

## 3.0.0-alpha.9.2
**Project structure and development continuity**
- Reduced `app.R` to a small application entry point and separated bootstrap, UI, server, browser assets, domain logic, services and exports by responsibility.
- Grouped automated tests into unit, integration and contract suites, and moved controlled AB1 data under `tests/fixtures`.
- Moved documentation, deployment utilities, static assets and reusable templates into dedicated directories.
- Updated all source paths, download paths and the Windows test runner to the organized layout.
- Added `docs/PITAX_MASTER.md` as the authoritative development guide for product intent, scientific invariants, data dependencies, lessons learned and the agreed roadmap.
- Added a fourteenth contract test that protects the composition root, module locations, external browser assets and server-stage load order.
- Kept project schema 5 and all processing, consensus, BLAST, taxonomy and multi-locus behavior unchanged.

## 3.0.0-alpha.9.1
**Multi-locus visual interpretation and global table alignment**
- Added a visual Stage 4 interpretation workspace with isolate selection, project-wide overview counts, a status/conclusion panel, Identity/coverage comparison and one evidence card per locus.
- Kept the complete source, isolate-profile and per-locus audit tables below the new visual layer.
- Kept multiple isolates strictly separated in the visual selector while showing all imported loci for the selected isolate.
- Fixed horizontal DataTables header/body drift by removing the global forced-width override, enabling automatic width calculation for scrolling tables, recalculating visible tables after tab/data changes and synchronizing header/body scrolling.
- Added multi-isolate visual-selection tests and a thirteenth regression group covering the global DataTables alignment contract.
- No project schema or scientific interpretation rules changed in this maintenance release.

## 3.0.0-alpha.9
**Stage 4 multi-locus isolate profile foundation**
- Added a ninth workflow screen that imports separately completed single-locus PITAX projects and joins evidence only by the explicit Isolate field.
- Added project schema 5 with a persistent `pitax-multilocus-profile-v1` snapshot while preserving all Stage 3, BLAST and taxonomy evidence during migration.
- Retained one evidence row per Isolate/Locus with sequence, consensus revision, source-project fingerprint, BLAST RID, taxonomic interpretation, locus limitation and reference context.
- Blocked duplicate Isolate/Locus evidence and repeated source files.
- Added conservative profile states for concordant species, concordant genus, missing taxonomy, partial evidence, species conflict and genus conflict.
- Explicitly prohibited flat locus voting: even a 2:1 majority cannot erase a conflicting genus call.
- Added current-session staleness detection and disabled Stage 4 downloads until a changed current project is rebuilt into the profile.
- Added profile/evidence CSV, multi-locus FASTA and Checkpoint F ZIP exports.
- Expanded the Windows test runner from 10 to 12 groups with Stage 4 logic and Shiny integration contracts.
- Stage 3 controlled-fixture validation is accepted for continued development; independently sequenced paired-AB1 validation remains deferred.

## 3.0.0-alpha.8.2
**Shiny reactive-context startup hotfix**
- Removed the hidden `rv$project_mode` read from the navigation helper and now pass project mode explicitly from reactive observers.
- Wrapped the one-time post-flush project-mode read in `isolate()`, preventing Shiny from rejecting reactive-value access outside a reactive consumer.
- Normalized loaded Simple projects away from the hidden Consensus tab.
- Added a regression contract for the post-flush callback and audited every alpha.8 helper that reads `input` or `rv` for its call context.

## 3.0.0-alpha.8.1
**Plotly namespace startup hotfix**
- Qualified both new consensus chromatogram UI outputs with `plotly::`, preventing application startup failure when Plotly is installed but not attached with `library(plotly)`.
- Added a Stage 3 integration contract that requires the namespace-qualified UI and server bindings.

## 3.0.0-alpha.8
**Consensus review, Simple-mode bypass and stable analysis table**
- Simple projects now materialize correctly oriented independent analysis sequences automatically after QC and continue directly to Export; the user-facing consensus tab is omitted.
- Stabilized the Analysis sequence summary with a compact fixed-width column contract so sorting no longer changes the layout.
- Added a dedicated Consensus Review & Curation workspace for paired projects with Forward, Reverse and intentional IUPAC decisions.
- Linked each selected conflict to focused Forward and Reverse chromatograms at the original called-base positions.
- Added monotonic consensus revisions, persistent audit history and auditable Undo/Redo actions while retaining immutable source-read revision bindings.
- Bound every submitted BLAST RID to the exact consensus revision used as its query.
- Exported consensus curation audit CSVs beside per-column evidence.
- Added a deterministic one-conflict AB1 pair under `TEST/Stage3_conflict_pair` and regression coverage for Forward/IUPAC acceptance, gate opening and Undo/Redo.
- The controlled mirror-derived fixtures validate software mechanics but do not replace an independently sequenced biological Forward/Reverse acceptance set.

## 3.0.0-alpha.7.2
**Wider project-mode choices and controlled Stage 3 AB1 fixture**
- Expanded the Project read model radio group to the full available horizontal width without increasing card height.
- Added a reproducible synthetic Forward/Reverse AB1 pair, assignment key and expected sequence under `TEST/Stage3_synthetic_pair`.
- The Reverse fixture is a trace-aware reverse complement of a permissively licensed public AB1 test trace: calls, quality values, peak positions and A/C/G/T channels are transformed consistently.
- Documented the fixture boundary: it validates mechanics but cannot replace a real independently sequenced Forward/Reverse pair for closing the Stage 3 gate.

## 3.0.0-alpha.7.1
**Rename workspace, project read modes and BLAST depth clarification**
- Removed biological identity editing from Upload and concentrated assignment-key import, batch editing, manual editing and generated-name review in Rename before Trim/QC.
- Replaced the reactive DT identity editor with a stable form table and explicit **Apply table changes** action, preventing full-table redraw after each edit.
- Made Direction a native Forward/Reverse selector in every row.
- Added a saved project read model: Simple independent reads or explicit Forward/Reverse pairing.
- Simple mode keeps each read independent, retains its `<Isolate>_<Locus>_<F/R>` name and orients Reverse reads without attempting a merge.
- Relabeled BLAST hit count as retrieval depth and added audit fields separating retrieved, competitive and noncompetitive tail hits.
- Removed accession-count boosts from confidence; database representation remains audit context and no longer acts as a vote in either direction.
- Added regression coverage proving that many weak tail hits do not lower the recommendation or confidence; a genuinely close late hit may still do so.
- Limited curation invalidation notices to cases where downstream BLAST/taxonomy evidence really existed and included the curation action plus sequence revision transition.

## 3.0.0-alpha.7
**Stage 3 Forward / Reverse consensus foundation**
- Closed the accepted Stage 2 gate and advanced the project schema to version 4.
- Enforced one Gene/Locus per uploaded sequencing run; Stage 4 will combine separately processed locus profiles.
- Added a derived Reverse-complement view and deterministic semi-global overlap alignment without modifying either curated source read.
- Added one isolate-level sequence record per Isolate/Locus, while labeling one-read cases as single-read representatives rather than consensus.
- Added conservative quality-aware mismatch resolution; unresolved contradictions retain an IUPAC ambiguity call and require review.
- Blocked weak/unreliable overlaps instead of concatenating reads.
- Added per-column provenance with Forward/Reverse calls, basecaller quality, raw chromatogram positions, decision and review state.
- Routed downstream FASTA and BLAST through the isolate-level sequence after the Stage 3 gate is green.
- Added consensus staleness and invalidation when a curated source sequence or rebuilt isolate-level sequence changes.
- Added consensus FASTA, summary, alignment and per-column evidence checkpoint exports.
- Added schema-3 → schema-4 migration that preserves established read, QC, curation, BLAST and taxonomy evidence.
- Added Stage 3 algorithm and Shiny integration regressions; manual conflict editing and paired-AB1 truth-set validation remain open.

## 3.0.0-alpha.6
**Stage 2 workflow and identity correction**
- Separated the user-facing stages into Upload → Assay → Rename & Assign → Trim & QC.
- Removed trimming from the Assay-to-Rename transition, so Rename opens immediately and processing starts only with **Start trimming**.
- Added explicit Isolate, Gene/Locus and Direction editing directly on Upload, with expanded batch tools and an XLSX/CSV assignment key.
- Kept the upload barcode immutable and removed filename/name parsing as a source of biological identity.
- Generated `<Isolate>_<Locus>_<F/R>` from the explicit fields and stored both fields and generated name in project schema version 3.
- Placed the generated-name assignment table before the architecture preview on Rename review.
- Added a pre-trim architecture checkpoint and schema-2 → schema-3 migration.
- Added regressions proving one read remains a single read and only distinct Forward plus Reverse reads form a pair.
- Prioritized duplicate source/read-key validation so unsafe duplicate AB1 basenames are reported even while biological assignments are still incomplete.
- Guarded empty pre-trim and all-failed-run selector states so QC/BLAST choice synchronization never calls `setNames()` on `NULL`.
- Replaced free-text Direction cell editing with per-read Forward/Reverse dropdowns in both Upload assignment and Rename review.
- Did not add Forward/Reverse consensus; that remains gated to Stage 3.

## 3.0.0-alpha.5
**Stage 2 isolate / locus / read architecture**
- Started Stage 2 with a Project → Isolate → Locus → Read architecture and project schema version 2.
- Added an editable read-assignment table with conservative filename inference and visible assay-default provenance.
- Added separate per-read assignment and processing-settings provenance so mixed locus/direction metadata is not collapsed into one run-wide label.
- Added in-memory migration for schema-1 projects while preserving established processing, curation, BLAST and taxonomy state.
- Added unique default names for paired reads and retained one-read-per-locus as fully valid.
- Added read-assignment and architecture CSVs to processing checkpoints.
- Added Stage 2 architecture, migration and Shiny integration regression tests.
- Did not add Forward/Reverse consensus; that remains gated to Stage 3.

## 3.0.0-alpha.4
**Stage 1 gate-closing workflow order**
- Moved Rename before QC in the user-facing workflow: Upload → Assay & Trim → Rename → QC → Export.
- Trimming now opens Rename; validated names open QC; QC continues to Export.
- QC selectors, trimming tables, chromatogram titles and audit displays use resolved names while audit CSVs preserve both original `Sample_ID` and `Final_Name`.
- Reordered checkpoints: Checkpoint A stores renamed sequences; Checkpoint B stores the renamed and curated QC state.
- Simplified the Plotly range navigator by clipping compressed base letters and QC markers from its overview.
- Added an automated workflow-order and QC-naming regression test.
- Retained the validated alpha.3 AB1 evidence model and observational PCON comparison without changing trimming, curation, FASTA, BLAST or taxonomy decisions.

## 3.0.0-alpha.3
**Stage 1 trim comparison and chromatogram layout correction**
- Added explicit auto-trim start, end and length to the run-level AB1 audit.
- Added `In_auto_trim` to every per-base audit export row.
- Added a same-length PCON-only comparison window ranked by Q>=20, Q>=30, median quality, mean quality and coverage, with deterministic proximity tie-breaking.
- Added a selected-sample comparison table for the active legacy trim and the observational PCON window.
- Added `In_quality_proposed_window` to the per-base audit table and CSV.
- Kept the quality-window proposal strictly observational; it does not modify sequence processing, FASTA, curation, BLAST or taxonomy.
- Simplified the Plotly title to the sample ID to avoid Windows byte-marker rendering of the em dash.
- Moved the chromatogram legend outside the data area and separated called-base labels from QC markers.

## 3.0.0-alpha.2
**Stage 1 evidence correction and export synchronization**
- Corrected the Stage 1 ABIF model: fresh `sangerseqR` `peakPosMatrix[,1]` is treated as the primary ABIF base-call coordinate rather than an A-channel peak column.
- Raw primary positions are audited against `PLOC.2 + 1`; the invalid alpha.1 A/C/G/T interpretation of raw `peakPosMatrix`/`peakAmpMatrix` was removed.
- Added auto-trim PCON summaries (median, Q>=20, Q>=30) and canonical trace competition metrics.
- Fixed selected-base audit downloads so sample selection, filename and file contents share one identity; CSV rows now include `Sample_ID` and mismatches are blocked.
- Run-audit row selection now updates the QC sample selector.
- No change to the v2.14.2 trimming, manual curation, BLAST or taxonomy decision paths.

## 3.0.0-alpha.1
**Stage 1 · AB1 evidence foundation**
- Starts the PITAX 3.0 migration without changing the established v2.14.2 trimming, curation, BLAST or taxonomy decision paths.
- Captures ABIF basecaller quality values from `PCON.2`/`PCON.1` when present.
- Captures the full `peakPosMatrix` and `peakAmpMatrix` supplied by `sangerseqR`.
- Adds an observational A/C/G/T evidence model that selects the peak-position column corresponding to the called base and compares it with the v2 legacy first-column position model.
- Adds a collapsed **Stage 1 · AB1 evidence audit** panel in QC with run-level and per-base diagnostics plus CSV downloads.
- Evidence-audit failures are isolated from the production read path: an audit error is reported but does not invalidate a trimming result that the v2.14.2 engine can process.
- Adds a synthetic regression test for documented A/C/G/T channel mapping, called-base peak positions, signal evidence, `peakAmpMatrix` handling and quality-vector alignment.
- Adds the five-stage v3 roadmap and a manual real-AB1 validation checklist.

## 2.14.2
**PITAX branding and deployment preparation**
- Added the PITAX logo to the application header. The source image remains `logo.png` in the project root and is served without exposing the source directory.
- Changed the browser title and main application branding to PITAX.
- Added `prepare_connect_cloud.R` and `DEPLOYMENT.md` for GitHub-based deployment to Posit Connect Cloud.
- No trimming, QC, BLAST or taxonomic decision logic changed in this release.

## 2.14.1
**Loading feedback and match-selection cleanup**
- Added a visible loading overlay when changing workflow steps, with a thin activity bar while Shiny is processing. The QC workspace now shows a loading state after AB1 processing instead of appearing temporarily blank.
- Team summary now reports active sequence curation changes rather than counting every audit-log event. Marking a flag as reviewed without changing the sequence no longer appears as a manual sequence edit.
- Tightened best-molecular-match selection: hits are first restricted to a near-best coverage band (within 2 percentage points of the highest query coverage), then ranked by Identity. This prevents a noticeably shorter hit from being highlighted only because its Identity is marginally higher.

## 2.14.0
**Evidence-first taxonomic interpretation**
- Replaced the primary-score-cluster decision rule with a simpler evidence-first tree: best molecular match first, then close alternatives, then the most conservative supported taxonomic level.
- Best match is selected from comparable-coverage hits by Identity, then query coverage; short partial matches cannot outrank near-full-length hits just because their Identity is 100%.
- Added a Species evidence profile with the best accession, Identity, coverage and accession count for each resolved species. Accession count is shown as database context only and is not used as a majority vote.
- Added locus-discrimination reporting. High-quality reads that match several species almost equally are flagged as poor species-level discrimination rather than poor sequence quality.
- Updated the taxonomy dashboard, Help / About, score-landscape coloring and exports for the new logic.
- Taxonomy-enriched hits no longer show Primary score cluster; the table is compacted to avoid horizontal scrolling on normal desktop widths.
- Team summary gives the Comment column substantially more width.

## 2.13.4
**BLAST workspace fixes**
- The selected processed sequence is shown reliably in Query workspace, including after returning from Taxonomic summary or loading an older project state.
- Submit selected now checks for an existing job with the same sequence, database and requested hit count before contacting NCBI. Matching SUBMITTED, WAITING or READY jobs are reused instead of creating another RID.
- The BLAST jobs table now supports selecting multiple rows. Retrieve selected checks all selected jobs in one operation; if no rows are selected it falls back to the newest job for the sequence shown in Query workspace.

## 2.13.2
**Version history display**
- Rewrote the changelog to be shorter and easier to scan.
- Version history now wraps long lines inside the page instead of requiring horizontal scrolling.

## 2.13.1
**BLAST resubmission**
- An existing BLAST job is reused only when both the database and requested maximum hit count match the current settings.
- Changing either setting creates a new BLAST request and a new RID.
- Matching active jobs are still skipped so the same request is not submitted twice by mistake.
- The BLAST jobs table now keeps the database used for each RID. Older saved projects remain compatible.

## 2.13.0
**UI pass across the full workflow**
- Applied the same visual language to Upload, Assay & Trim, QC & Chromatogram, Rename, Export, NCBI BLAST and Taxonomic summary.
- Switched the main interface font to Aptos when available, with system fallbacks.
- Reorganized each stage around a clear heading, compact controls and wider working areas for tables and plots.
- QC keeps the chromatogram and manual-curation tools prominent; Rename and BLAST use clearer two-column workspaces; Export is grouped by output type.
- No scientific or processing logic changed in this release.

## 2.12.1
**Startup fix**
- Fixed a quoting error in the embedded CSS that prevented v2.12.0 from sourcing correctly.
- No change to the taxonomy engine or processing workflow.

## 2.12.0
**Taxonomy dashboard redesign**
- Rebuilt the Taxonomic summary around a single recommendation panel and compact evidence cards.
- Genus agreement, species agreement, competitor ΔBit, sequence evidence and overall confidence are shown separately.
- Reduced the amount of explanatory text in the working view and moved detail into tooltips and Help / About.
- Simplified the BLAST score-landscape controls and added a short expandable guide for reading the graph.
- The underlying taxonomy decision logic was unchanged.

## 2.11.1
**Consensus and close competitors**
- Fixed a case where one near-tied competitor could erase an otherwise strong primary-cluster consensus.
- A close competitor now lowers confidence instead of automatically forcing an Unresolved result.
- Species promotion still requires strong sequence evidence and adequate separation; otherwise the supported genus is reported and the species remains a candidate for review.
- Added a regression case for a 24/25 Pleurotus cluster with a close Lentinus hit.

## 2.11.0
**Manual sequence curation**
- Added a curated-sequence layer without modifying the original AB1 trace or automatic base calls.
- Right-clicking a flagged chromatogram position allows manual base replacement, a two-base IUPAC ambiguity call, directional trimming, or marking the call as reviewed.
- Sequence-changing actions require confirmation and are written to a Manual Curation audit log.
- Added Undo, Redo, History and Reset to auto for each sample.
- Added a conservative bulk correction tool. It previews only high-confidence proposals and requires confirmation before applying them.
- If a curated sequence changes after BLAST, the old BLAST/taxonomy result is marked stale and the sequence must be submitted again.
- Manual-curation history is included in project exports.

## 2.10.4
**Ambiguous peak review**
- Added flags for positions where another dye channel strongly competes with the called base, the called base is not locally dominant, or the call is N.
- Clicking a flag centers the interactive chromatogram on that position.
- Added optional flag markers on the chromatogram and QC flag counts in exports.
- The default review scope is the retained sequence; the full raw read can also be inspected.

## 2.10.3
**Taxonomy and Help fixes**
- Fixed a Help / About tab configuration that could stop the Shiny app from loading.
- Restored the intended rule that Moderate species evidence keeps the species as a candidate rather than automatically promoting it.
- Clarified the message shown when no resolved alternative species or genus is found.

## 2.10.2
**Genus fallback**
- Fixed a case where an ITS identity benchmark was acting like a hard cutoff and could erase a strong genus consensus.
- Identity and coverage now influence evidence strength and species promotion without automatically removing a supported genus call.
- Removed flat Top-N voting from taxonomic interpretation. Analysis uses the unique accession-level hits retrieved from BLAST.
- Removed the redundant Decision explanation row from the interpretation table and simplified the score-landscape toolbar.

## 2.10.1
**Help / About**
- Split Help / About into separate sections for workflow, trimming/QC, BLAST, taxonomy, references and version history.
- Added clickable scientific and NCBI references.
- Clarified which values come from published literature and which rules are application heuristics.
- Fixed the taxonomy smoke test so it can be run from outside the application working directory.

## 2.10.0
**Score-aware taxonomic interpretation**
- Replaced flat Top-N voting with a primary high-scoring BLAST cluster.
- Added the best alternative species and genus, together with ΔBit from the leading candidate.
- Added rank fallback so uncertain species evidence can still produce a supported genus identification.
- Added reference context for type material, RefSeq, ordinary GenBank records and unresolved/environmental annotations.
- Added the BLAST score landscape and expanded the exported decision evidence.
- Improved accession-level HSP handling so one accession is treated as one database hit.

## 2.9.0
**Save / Load projects and BLAST hit normalization**
- Added portable `.sangerproject` files that preserve processed traces, QC, rename state, BLAST jobs/results and taxonomy analyses.
- Loading a project restores the workflow without repeating completed trimming or BLAST work.
- Multiple HSPs from the same accession are aggregated into one hit before taxonomic analysis.
- Sequence evidence uses competitive unique accessions rather than the weak tail of all retrieved rows.

## 2.8.0
**Reporting and batch taxonomy**
- Added Help / About, visible application versioning and this changelog.
- Added Analyze all retrieved sequences and a consolidated Team identification summary.
- Added CSV and Excel team reports with BLAST, taxonomy, QC, rename and run-setting sheets.
- Exports record the application version and main run settings for provenance.

## 2.7.0
**Taxonomic consensus correction**
- Separated taxonomic agreement from sequence-quality evidence.
- Weak or missing identity/coverage no longer automatically erases a strong genus/species agreement signal.
- Unresolved labels such as `sp.`, uncultured and unclassified are not treated as conflicting named species.

## 2.6.0
**Batch BLAST**
- Added submission and retrieval for all processed sequences while keeping each Sample → RID → Hit set separate.
- Increased the default number of retrieved hits and added support for up to 100.
- Added an overview of retrieved BLAST results across samples.

## 2.5.0
**Multi-hit taxonomy**
- Added NCBI taxonomy lineage resolution.
- Added genus/species agreement and lowest-common-taxon context across multiple hits.
- Added locus-aware interpretation notes.

## 2.4.0
**BLAST metadata and navigation**
- Improved NCBI metadata enrichment and BLAST hit-table readability.
- Added clearer workflow navigation and stage-position indicators.

## 2.3.0
**Interactive chromatogram and BLAST parsing**
- Moved chromatogram inspection to an interactive browser plot.
- Restored QC plots and kept them in exports.
- Improved parsing and storage of multiple BLAST hits.

## 2.2.0
**QC and chromatogram navigation**
- Improved chromatogram navigation and reduced the role of experimental primer-site mapping.
- Improved NCBI result metadata display.

## 2.1.0
**Primer-aware QC experiment**
- Added chromatogram inspection, sequence preview and experimental primer-site mapping.

## 2.0.0
**Modular Shiny application**
- Split the application into separate R source modules.
- Established the staged workflow: Upload → Assay & Trim → QC → Rename → Export → NCBI BLAST → Taxonomic summary.

## 1.x
**Initial workflow**
- Wrapped the original AB1 trimming script in Shiny.
- Added configurable trimming, rename mapping and FASTA/CSV export.
