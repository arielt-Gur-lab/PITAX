# Site-decision diagnostics and independent validation

## Software default / freeze

- Default engine (v3.12.0+): **sqc050** (SangerQC 0.5.0 independent-apex
  triage), paired with **Modified Mott** trimming. Screenshot of the Assay
  defaults: `docs/images/assay_sangerqc_050_settings.png`.
- Legacy **v1** intensity triage and morphology-aware **v2** (`morph-v2.2`)
  remain selectable under Advanced Settings. **v2 scientific sign-off is
  still open** after archived v3.11.0 / v3.11.1 findings.
- Unit coverage: `tests/unit/site_decision_smoke.R` (v1),
  `tests/unit/site_decision_sqc050_smoke.R`,
  `tests/unit/site_decision_morphology_smoke.R`.
- Package builders:
  - `build_independent_validation_package.R` — legacy two-engine helper
  - `build_final_three_engine_validation_package.R` — three-engine package
    helper (v1 / archived v2.0 / current morph)
  - `build_known_position_regression_package.R` — known positions only
    (265DMAA + 2789MAA attribution cases; **not** independent evidence)
- Prior held-out ZIP source `FB_LSU_EF- 2.9.26` is reused as a **regression**
  dataset after v3.11.2 — not as new independent validation evidence.
  Outputs under `tests/validation/output/` (local; not algorithm code).

## Quality-stratified diagnostics

```bat
Rscript tests\validation\site_decision_diagnostics_harness.R "%PITAX_SANGERQC_AB1_DIR%" tests\validation\diag_out compare
```

Aggregate pending across mixed-quality reads is **not** a success metric.
Aspirational &lt;10 decisions/read applies to **high-quality reads only**.

## Independent blinded validation package

Prefer an AB1 folder that was **not** used to tune thresholds
(default candidate: `FB_ITS- 22.6.26`, not `15.11.26 -FB 314,308`).

```bat
Rscript tests\validation\build_independent_validation_package.R "<independent_ab1_dir>" tests\validation\output\PITAX_independent_validation.zip
```

Package layout:

- `01_blinded_evidence/` — AB1, traces, basecalls/Phred, peaks, trim, plots (**no** algorithm decisions)
- `02_algorithm_decisions/` — v1/v2 FASTA, site_review tables, frozen settings

Reviewer workflow: decide from blinded evidence first, then compare.
