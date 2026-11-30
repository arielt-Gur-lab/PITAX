# Site-decision diagnostics and independent validation

## Software default

- Default engine: **v1** (intensity triage).
- Morphology-aware **v2** remains opt-in under Advanced Settings until
  chromatogram validation promotes it.
- Optional blinded package builder:
  `tests/validation/build_independent_validation_package.R`.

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
