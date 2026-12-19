# Statistical and quality-control rules

## Preprocessing

- Align samples by exact identifier intersection before any computation.
- Keep `k__Bacteria` and `k__Archaea`; remove unclassified or zero-sum features.
- Apply the documented microeco-style minimal filter: total relative abundance at least `1e-4` and occurrence in at least 10% of samples.
- Rarefy without replacement to a fixed depth not exceeding the minimum sample depth. Use the same seed for every rarefaction.
- Convert rarefied counts to proportions before Bray-Curtis, composition, and taxon-mean calculations.

## Alpha diversity

For sample counts `x` with total `N`:

- Observed richness: number of features with positive counts.
- Shannon: `H = -sum(p_i * ln(p_i))`.
- Simpson diversity: `1 - sum(p_i^2)`.
- Pielou evenness: `H / ln(S)` for `S > 1`.

Test Group effects with Kruskal-Wallis. Pairwise Group contrasts use two-sided Mann-Whitney U tests with Benjamini-Hochberg FDR.

## Beta diversity

- Bray-Curtis dissimilarity uses rarefied proportions.
- PCoA uses the doubly centred dissimilarity matrix; report the fraction of variation represented by each axis.
- PERMANOVA partitions total squared dissimilarity into between-group and within-group components:

```text
pseudo-F = [SS_between / (g - 1)] / [SS_within / (n - g)]
R2       = SS_between / SS_total
```

The p value is the fraction of 999 label permutations with pseudo-F at least the observed value.

- PERMDISP tests equality of distances to group centroids. Interpret it with PERMANOVA; a significant PERMANOVA accompanied by heterogeneous dispersion does not isolate a centroid shift.

## Differential taxa

- Aggregate rarefied proportions by Phylum and Genus.
- Exclude blank/unclassified labels from marker tests, but report their total share.
- Run Kruskal-Wallis across Group and apply Benjamini-Hochberg correction separately within each taxonomic level.
- Effect size is `max(group mean) - min(group mean)` in proportion units. Direction names the group with the largest mean.

## Environment

- Standardize numeric variables before Euclidean environmental distances and db-RDA.
- Mantel statistic is the Pearson correlation between the upper triangles of the community Bray-Curtis matrix and each environmental Euclidean distance matrix. Use 999 row/column permutations and BH correction across variables.
- db-RDA uses all positive principal coordinates from PCoA of the Bray-Curtis matrix as the response and standardized environment variables as predictors. Report unadjusted R2, adjusted R2, pseudo-F, and a 999-permutation global p value.
- Spearman correlations describe association only and are corrected with BH FDR within each response family.

## Quality flags

Always flag:

- Perfect confounding between categorical design variables.
- Unequal group sizes.
- Significant dispersion heterogeneity.
- Missing or dropped samples/features.
- Environment variables with absolute Spearman correlation above 0.8.
