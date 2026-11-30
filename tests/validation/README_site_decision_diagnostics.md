# Site-decision diagnostics (v1 vs v2)

Run **before** promoting morphology engine v2 to default.

## Regression AB1 set

```text
G:\.shortcut-targets-by-id\1dHDscKrgS7MdM3Jl6Mt4j0M0XZNlUcfr\Gur_Team\Ariel_Tetenboim\5PITRIOT\ריצופים\15.11.26 -FB 314,308\raw
```

Or set `PITAX_SANGERQC_AB1_DIR` to that folder.

## Commands

```bat
Rscript tests\validation\site_decision_diagnostics_harness.R "%PITAX_SANGERQC_AB1_DIR%" tests\validation\diag_out v1
Rscript tests\validation\site_decision_diagnostics_harness.R "%PITAX_SANGERQC_AB1_DIR%" tests\validation\diag_out v2
```

Outputs (CSV):

- `per_sample_collapse_{engine}.csv` — pending per read
- `by_rule_collapse_{engine}.csv` — pending by Rule/Reason
- `pending_quality_collapse_{engine}.csv` — Phred/PCON of pending sites
- `positions_collapse_{engine}.csv` — position / relative position
- `clusters_collapse_{engine}.csv` — consecutive PENDING clusters
- `compare_collapse_vs_mott_{engine}.csv` — signal-collapse vs Modified Mott

## Accuracy gate (manual chromatograms)

```bat
Rscript tests\validation\manual_chromatogram_accuracy_harness.R truth.csv "%PITAX_SANGERQC_AB1_DIR%"
```

Do **not** flip Assay `site_decision_engine` default from `v1` to `v2` until:

1. Diagnostics show a substantial drop in false-positive PENDING burden on this set.
2. Manual truth CSV shows no increase in false_keep (kept bases a human would mask/review).
3. Spot-check chromatograms for genuine competition vs neighbor shoulder / dye blob.

Baseline observed on this folder (approximate, signal-collapse):

| Engine | Pending total | Mean / read | Median / read |
|--------|---------------|-------------|---------------|
| v1     | ~932          | ~44         | ~17           |
| v2     | ~643          | ~31         | ~14           |

v2 remains **opt-in**. Target of &lt;10 decisions/read is aspirational and must not become a quota.
