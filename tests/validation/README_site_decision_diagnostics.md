# Site-decision diagnostics (quality-stratified)

Run **before** promoting morphology engine v2 to default.

## Important

The regression AB1 folder **intentionally includes poor-quality reads**.

- Reducing **total** pending sites across the whole set is **not** a success metric.
- Goal: reduce **false-positive** flags on **high** and **moderate** quality reads.
- Poor-quality reads may legitimately have many PENDING sites — do **not** suppress
  those flags, force extra trim, or auto-accept questionable bases to improve totals.
- Aspirational **&lt;10 manual decisions/read** applies to **high-quality reads only**.
- Keep **v2 opt-in** until stratified diagnostics + manual chromatogram validation pass.

## Quality strata (retained-window PCON)

| Stratum | Criteria (approx.) |
|---------|--------------------|
| `high` | mean Q ≥ 28, Q20 ≥ 0.80, and (Q30 ≥ 0.40 or median Q ≥ 30) |
| `moderate` | mean Q ≥ 20 and Q20 ≥ 0.55 |
| `poor` | below moderate |
| `no_pcon` | missing/invalid PCON |

## Regression AB1 set

```text
G:\.shortcut-targets-by-id\1dHDscKrgS7MdM3Jl6Mt4j0M0XZNlUcfr\Gur_Team\Ariel_Tetenboim\5PITRIOT\ריצופים\15.11.26 -FB 314,308\raw
```

Or set `PITAX_SANGERQC_AB1_DIR`.

## Recommended command (compare mode)

```bat
Rscript tests\validation\site_decision_diagnostics_harness.R "%PITAX_SANGERQC_AB1_DIR%" tests\validation\diag_out compare
```

### Key outputs

| File | Content |
|------|---------|
| `per_sample_v1_vs_v2_stratified.csv` | Per read: Mean/Median Q, Q20/Q30, retained length, pending v1/v2, AUTO_RESOLVED, stratum |
| `by_stratum_collapse_v1.csv` / `_v2.csv` | Rollup by quality stratum |
| `by_rule_high_moderate_v1.csv` / `_v2.csv` | Pending by rule for HQ+moderate only |
| `site_level_v1_vs_v2.csv` | Every shared site: v1 vs v2 state/rule |
| `site_level_v1_vs_v2_changes_only.csv` | State changes only |
| `change_counts_by_stratum.csv` | Change tallies by stratum |

Single-engine mode still available: pass `v1` or `v2` as the third argument.

## Manual chromatogram accuracy

```bat
Rscript tests\validation\manual_chromatogram_accuracy_harness.R truth.csv "%PITAX_SANGERQC_AB1_DIR%"
```

Validate both:

1. **False-positive reduction** on high/moderate reads (fewer unjustified PENDING).
2. **False-negative risk** (no new silent keeps of bases a human would mask/review).

Do **not** flip Assay `site_decision_engine` default from `v1` to `v2` until both pass.
