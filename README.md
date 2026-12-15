PITAX v3.12.0 — Guided Sanger QC, consensus and taxonomy
=========================================================

![PITAX home window](docs/images/pitax_home.png)

Purpose
-------
PITAX is a local R/Shiny pipeline for fungal Sanger reads: AB1 upload →
Assay settings → Assign → Trim & QC → Quick Review → Consensus → Export →
NCBI BLAST → Taxonomic summary → Multi-locus.

The authoritative development guide is `docs/PITAX_MASTER.md`.
English wiki hub: https://github.com/arielt-Gur-lab/PITAX/wiki

Screenshots of recent product updates (engines, Assay advanced settings, and
related UI) live on the Wiki:

https://github.com/arielt-Gur-lab/PITAX/wiki/Updates

SangerQC 0.5.0 site engine (default)
------------------------------------
Assay **Advanced trimming defaults** offers three site-decision engines. The
software default is **SangerQC 0.5.0 independent apex** (`sqc050`), paired with
**Modified Mott** trimming.

- **SangerQC 0.5.0 (`sqc050`, default):** independent co-centered secondary
  apex, Phred-aware ratio thresholds, `AUTO_RESOLVED_*` audit reasons, and
  whole-read `FAIL_COMPLEX_TRACE` quarantine (≥30 flagged sites and ≥8% of the
  trimmed read). Quarantined / `FAIL_QUALITY` / `FAIL_LENGTH` reads leave Quick
  Review.
- **v1 intensity triage:** legacy centered-ratio path.
- **v2 morphology-aware (opt-in):** morph-v2.2 rules; scientific sign-off still
  open.
- Advanced Mott / apex / quarantine / mean-Q thresholds are editable and
  persist in the project. Legacy saved projects without `trim_method` still
  fall back to `signal_collapse`.

Stage workflow (short)
----------------------
1. Upload AB1 files and choose Simple or Paired mode.
2. Set Assay (locus, primers, trim method, site engine).
3. Assign Isolate / Assay / Direction.
4. Start trimming → QC Overview → Quick Review for `PENDING` sites.
5. Consensus (paired) or analysis sequence (simple) → Export / BLAST / Taxonomy.
6. Multi-locus joins completed projects by Isolate.

Custom FASTA Header Builder (Export)
------------------------------------
Intended workflow: **Choose fields → Drag and reorder → Save profile →
Populate isolate metadata → Preview → Export compatible FASTA.**

Profiles and Record_Key metadata values round-trip in `.sangerproject`.
Browser storage never holds per-record biological values. Headers never change
sequences, QC, assignments, or original identifiers.

Scientific contract
-------------------
- Evidence from the raw AB1 (basecalls, trace, peak positions) before
  interpretation.
- Filename is not biological identity; Isolate / Locus / Direction are explicit.
- Unresolved mismatches keep IUPAC ambiguity until reviewed.
- Concordant multi-locus evidence may support a rank; genus/species conflict is
  retained (a 2:1 locus majority cannot vote it away).

Testing
-------
On Windows with R installed:

```bat
run_tests.bat
```

GitHub Actions (`R source preflight`) parses all R sources and runs key unit
smokes, including `site_decision_smoke`, `site_decision_sqc050_smoke`, and
`site_decision_morphology_smoke`.

Release update workflow
-----------------------
- Keep the existing Git working folder and its hidden `.git` directory.
- Copy release files over that folder; release ZIP files do not contain `.git`.
- Run `run_tests.bat`, then `Git.BAT`.
- `Git.BAT` fetches `origin/main` and stops before commit if the remote branch
  contains changes that are not present locally.

Roadmap
-------
- Continue Alpha 10 multi-assay / multi-locus polish.
- Independent scientific sign-off for morph-v2 remains open; `sqc050` is the
  current software default for site triage.
- PITAX 4 preparation: stored alignment, ITS region annotation, then
  phylogenetic trees based on the reviewed alignment.
