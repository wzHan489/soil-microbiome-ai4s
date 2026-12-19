---
name: soil-remediation-microbiome-diagnostics
description: Diagnose soil microbial community structure and environmental drivers from 16S/ITS OTU tables, taxonomy, sample metadata, and soil-chemistry measurements; use for soil remediation monitoring and ecologically defensible reporting.
---

# Soil Remediation Microbiome Diagnostics

Use this workflow for soil 16S/ITS studies that need a reproducible baseline of community composition, diversity, differential taxa, and environmental associations. The workflow does not infer metal removal or treatment causality from amplicon taxonomy alone.

## Input contract

Read inputs from `data/raw/` or paths supplied in `analysis_config.json`:

- Feature table: features in rows, samples in columns, non-negative numeric abundance.
- Sample metadata: unique sample IDs, habitat/treatment/group labels, and design variables.
- Taxonomy: the same feature IDs, with Kingdom through Genus where available.
- Soil environment: sample IDs in the index and numeric physical/chemical measurements.
- Provenance: source publication, repository, version/commit, and citation.

Stop if sample IDs do not match, required columns are absent, duplicated IDs exist, or abundance values are missing/negative. Record every sample and feature removed during filtering.

## Required workflow

1. **Audit the design.** Verify group sizes and metadata completeness. Detect perfect confounding between categorical variables; do not report confounded contrasts as independent causal effects.
2. **Preprocess.** Remove non-Bacteria/Archaea and blank taxonomy where appropriate. Filter features with total relative abundance below `0.0001` or occurrence below `10%` of samples. Rarefy to an explicit depth that does not exceed the smallest retained sample depth, using a fixed seed and sampling without replacement.
3. **Composition.** Aggregate relative abundance at Phylum and Genus. Keep unclassified taxa visible as `Unclassified` for composition plots and exclude them only from taxonomic marker tests.
4. **Alpha diversity.** Calculate Observed richness, Shannon diversity, Simpson diversity, and Pielou evenness per sample. Test Group differences with Kruskal-Wallis; use pairwise Mann-Whitney tests only for predeclared contrasts and apply Benjamini-Hochberg correction.
5. **Beta diversity.** Compute Bray-Curtis dissimilarity. Run PCoA, PERMANOVA with 999 permutations to obtain pseudo-F, R2 and permutation p, and PERMDISP to check dispersion heterogeneity. Report PERMANOVA and PERMDISP together.
6. **Differential taxa.** Run Kruskal-Wallis tests across Group at Phylum and Genus levels, correct with Benjamini-Hochberg FDR, and report effect direction using mean abundances and maximum-minus-minimum effect size.
7. **Environment.** Test community distance against each standardized soil variable with Mantel tests (999 permutations, BH correction). Fit distance-based redundancy analysis (db-RDA) on positive PCoA axes and test its global R2 by permutation. Compute Spearman correlations between environmental variables and alpha metrics/taxa with BH correction.
8. **Evidence synthesis.** Separate description, statistical association, ecological interpretation, and remediation claims. Cite provenance and state every limitation that could alter inference.

Detailed formulas and decision rules are in [references/statistical-methods.md](references/statistical-methods.md). Claim limits are in [references/evidence-rules.md](references/evidence-rules.md).

## Quality gates

- All 90 expected sample IDs, feature IDs, and environment rows match after alignment.
- No duplicate sample or feature identifiers.
- No missing environmental values for modeled variables.
- Rarefaction depth is recorded and every retained sample has at least that depth.
- Permutation and random seeds are recorded.
- PERMANOVA is interpreted only alongside PERMDISP.
- Perfect group/metadata confounding is explicitly flagged.
- Every p value has a named test, correction, and sample size.

## Outputs

Run:

```powershell
python skills/soil-remediation-microbiome-diagnostics/scripts/run_diagnostics.py
```

The script writes:

- `analysis/results/workflow_checks.json`
- `analysis/results/summary_metrics.json`
- `analysis/results/*.csv`
- `analysis/results/figures/*.svg` and `*.png`
- `docs/data/*.json` for the interactive GitHub Pages report

The published report must link the skill, script, processed results, figures, data provenance, and evidence limitations.
