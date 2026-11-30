# Site-decision diagnostics and independent validation

## Software default / freeze

- Default engine: **v1** (intensity triage). Temporary after independent
  validation of archived **v3.11.0** found v2 false-CLEAN competition and
  displacement misses.
- Morphology-aware **v2** (`morph-v2.1` rules; numeric thresholds unchanged)
  remains opt-in under Advanced Settings. Scientific sign-off is still open.
- **Algorithm and thresholds are frozen for independent review** (v3.11.1 tag).
  Do not change decision rules or numeric cutoffs until that review completes.
- Package builders:
  - `build_independent_validation_package.R` — legacy two-engine helper
  - `build_final_three_engine_validation_package.R` — **final held-out** package
    with **v1 / archived v2.0 (tag v3.11.0) / v2.1**
  - `build_known_position_regression_package.R` — prior 265DMAA cases only
    (not independent evidence)
- Final held-out source used for the shipped ZIP: `FB_LSU_EF- 2.9.26`
  (not tuning `15.11.26 -FB 314,308`; not prior package `FB_ITS- 22.6.26`).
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
