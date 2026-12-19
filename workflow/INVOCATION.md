# Workflow invocation record

## Invoked skill

- Skill: `skills/soil-remediation-microbiome-diagnostics/SKILL.md`
- Invocation date: 2026-12-19 (Asia/Shanghai)
- Research task: diagnose soil microbial community structure across wetland habitats and derive candidate monitoring signals for soil remediation/restoration.
- Runtime: Python 3.12.14
- Random seed: `20261219`
- Permutations: `999`

## Command actually executed

```powershell
python skills/soil-remediation-microbiome-diagnostics/scripts/run_diagnostics.py
```

The script reads `analysis_config.json`, verifies its input contract, performs the SKILL workflow, and rewrites all tables, figures, quality checks, and dashboard data.

## Inputs

| File | Rows / samples | SHA-256 |
|---|---:|---|
| `data/raw/otu_table_16S.RData` | 13,628 OTUs × 90 samples | `c95bad204921216436d7c769772c0d63b8900d2bbd9395fad9ef1634992e6f53` |
| `data/raw/sample_info_16S.RData` | 90 samples | `0cc1b309266391c31d5d1e153ac5cb63c6ddcf6c2ba3d59811fc01ac8563c10e` |
| `data/raw/taxonomy_table_16S.RData` | 13,628 features | `3305a93a7cf4c1d4f80450a4b261413f45ad91714da5d7d255e673d6b6189efe` |
| `data/raw/env_data_16S.RData` | 90 matched samples after alignment | `fb31b6cfaf3dc901373936396c4a3b61ad708e3efbda11c65bff42c7e7ce7977` |

## Quality gates

- Sample IDs in the OTU table and metadata match exactly.
- Feature IDs in the OTU table and taxonomy match exactly.
- No missing modeled environmental values.
- Group sizes are balanced: IW = 30, CW = 30, TW = 30.
- 298 non-Bacteria/Archaea features were removed before abundance filtering.
- 13,330 Bacteria/Archaea features were tested by the abundance and occurrence filter; 2,046 were retained.
- The minimum filtered sample depth is 5,945 reads, so a fixed rarefaction depth of 5,900 was used without replacement.
- Every retained sample sums to exactly 5,900 reads after rarefaction.
- Salinity is perfectly determined by habitat group; this confounding is flagged in `workflow_checks.json`.
- TOC and TN are highly collinear (Spearman ρ = 0.955); this is flagged.
- PERMANOVA is reported together with PERMDISP.
- All inferential results have a named test and BH-FDR where multiple tests were performed.

## Outputs produced

- `analysis/results/workflow_checks.json`
- `analysis/results/summary_metrics.json`
- `analysis/results/input_checksums.json`
- `analysis/results/alpha_diversity.csv`, `alpha_kruskal.csv`, `alpha_pairwise.csv`
- `analysis/results/composition_group_mean.csv`
- `analysis/results/beta_pcoa_scores.csv`, `beta_permanova.json`, `beta_permdist.json`, `beta_pairwise.csv`
- `analysis/results/differential_phylum.csv`, `differential_genus.csv`
- `analysis/results/environment_mantel.csv`, `environment_db_rda.json`, `alpha_environment_correlations.csv`, `taxon_environment_correlations.csv`
- `analysis/results/figures/fig1` through `fig6` in SVG and PNG
- `docs/data/dashboard.json`

## Key computed results

- Alpha Observed richness: Kruskal-Wallis H = 12.71, p = 0.00174, BH-FDR = 0.00696.
- Shannon, Simpson, and Pielou: no group difference after FDR correction.
- Bray-Curtis PERMANOVA: pseudo-F = 13.09, R² = 0.231, p = 0.001.
- PERMDISP: pseudo-F = 5.97, p = 0.007; dispersion heterogeneity must accompany the PERMANOVA conclusion.
- Differential taxa passing BH-FDR < 0.05: 13 phyla and 73 genera among the tested taxa.
- Mantel: Temperature r = 0.445, pH r = 0.403, Conductivity r = 0.267 (all FDR < 0.002).
- db-RDA: R² = 0.414, adjusted R² = 0.348, pseudo-F = 6.28, permutation p = 0.001.

## Validation

- `quick_validate.py`: `Skill is valid!`
- Python bytecode compilation: passed.
- JavaScript syntax check (`node --check docs/assets/app.js`): passed.
- Browser check with Microsoft Edge/Playwright: HTTP 200, Plotly loaded, PCoA rendered, Alpha tab returned 3 traces, differential table returned 30 rows, zero console/page errors.
- Static figures were visually inspected after generation.

## Evidence boundary

The workflow supports observational/associative conclusions about soil microbial communities. It does not establish pollutant removal, remediation efficacy, or causal roles of individual taxa. Those claims require measured chemical/physical endpoints and a design that separates treatment from confounding.
