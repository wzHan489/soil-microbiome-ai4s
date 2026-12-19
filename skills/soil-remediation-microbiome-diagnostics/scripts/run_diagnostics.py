#!/usr/bin/env python3
"""Run the soil-remediation microbiome diagnostic workflow.

The script follows the project-local SKILL.md and writes reproducible tables,
figures, quality checks, and a JSON payload for the GitHub Pages dashboard.
"""

from __future__ import annotations

import hashlib
import json
import math
import shutil
from itertools import combinations
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyreadr
from matplotlib.patches import Ellipse
from scipy import stats
from scipy.spatial.distance import pdist, squareform


ROOT = Path(__file__).resolve().parents[3]
CONFIG_PATH = ROOT / "analysis_config.json"

COLORS = {
    "IW": "#2563EB",
    "CW": "#EA580C",
    "TW": "#059669",
    "Other": "#94A3B8",
    "ink": "#0F172A",
    "muted": "#64748B",
    "grid": "#E2E8F0",
    "accent": "#7C3AED",
}
GROUP_ORDER = ["IW", "CW", "TW"]
GROUP_LABELS = {
    "IW": "Inland wetland (IW)",
    "CW": "Coastal wetland (CW)",
    "TW": "Tibetan Plateau wetland (TW)",
}


def read_config() -> dict:
    with CONFIG_PATH.open("r", encoding="utf-8") as handle:
        return json.load(handle)


def read_rdata(path: Path) -> pd.DataFrame:
    result = pyreadr.read_r(str(path))
    if not result:
        raise RuntimeError(f"No object found in {path}")
    return next(iter(result.values()))


def clean_label(series: pd.Series) -> pd.Series:
    values = series.fillna("").astype(str).str.strip()
    values = values.str.replace(r"^[a-z]__", "", regex=True)
    missing = {"", "unclassified", "uncultured", "unknown", "na", "nan"}
    values = values.apply(lambda value: "Unclassified" if value.lower() in missing else value)
    return values


def bh_fdr(p_values: list[float] | np.ndarray) -> np.ndarray:
    p = np.asarray(p_values, dtype=float)
    if p.size == 0:
        return p
    p = np.where(np.isfinite(p), p, 1.0)
    order = np.argsort(p)
    ranked = p[order]
    m = len(ranked)
    adjusted = ranked * m / np.arange(1, m + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    adjusted = np.clip(adjusted, 0, 1)
    result = np.empty_like(adjusted)
    result[order] = adjusted
    return result


def safe_kruskal(groups: list[np.ndarray]) -> tuple[float, float]:
    finite = [np.asarray(group, dtype=float) for group in groups if len(group) > 0]
    if len(finite) < 2:
        return float("nan"), float("nan")
    combined = np.concatenate(finite)
    if np.nanstd(combined) == 0 or np.isclose(np.nanmin(combined), np.nanmax(combined)):
        return 0.0, 1.0
    result = stats.kruskal(*finite)
    return float(result.statistic), float(result.pvalue)


def safe_mannwhitney(a: np.ndarray, b: np.ndarray) -> tuple[float, float, float]:
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    if len(a) < 2 or len(b) < 2:
        return float("nan"), float("nan"), float("nan")
    result = stats.mannwhitneyu(a, b, alternative="two-sided")
    u = float(result.statistic)
    rank_biserial = 2.0 * u / (len(a) * len(b)) - 1.0
    return u, float(result.pvalue), float(rank_biserial)


def rarefy_without_replacement(
    counts: np.ndarray, depth: int, seed: int
) -> np.ndarray:
    """Draw a fixed-depth multivariate-hypergeometric sample per column."""
    rng = np.random.default_rng(seed)
    output = np.zeros_like(counts, dtype=np.int64)
    for column in range(counts.shape[1]):
        source = counts[:, column].astype(np.int64)
        total = int(source.sum())
        if total < depth:
            raise ValueError(
                f"Sample column {column} has {total} reads, less than depth {depth}"
            )
        remaining_total = total
        remaining_draw = depth
        for row, value in enumerate(source):
            if remaining_draw == 0:
                break
            if value == 0:
                continue
            draw = int(
                rng.hypergeometric(
                    ngood=int(value),
                    nbad=int(remaining_total - value),
                    nsample=int(remaining_draw),
                )
            )
            output[row, column] = draw
            remaining_total -= int(value)
            remaining_draw -= draw
        if remaining_draw != 0:
            raise RuntimeError("Rarefaction did not allocate the requested reads")
    return output


def alpha_table(relative: pd.DataFrame) -> pd.DataFrame:
    array = relative.to_numpy(dtype=float)
    observed = (array > 0).sum(axis=0)
    shannon = np.zeros(array.shape[1])
    simpson = np.zeros(array.shape[1])
    pielou = np.zeros(array.shape[1])
    for column in range(array.shape[1]):
        probabilities = array[:, column]
        probabilities = probabilities[probabilities > 0]
        shannon[column] = -np.sum(probabilities * np.log(probabilities))
        simpson[column] = 1.0 - np.sum(probabilities**2)
        pielou[column] = (
            shannon[column] / np.log(observed[column])
            if observed[column] > 1
            else np.nan
        )
    return pd.DataFrame(
        {
            "Observed": observed,
            "Shannon": shannon,
            "Simpson": simpson,
            "Pielou": pielou,
        },
        index=relative.columns,
    )


def aggregate_taxa(
    relative: pd.DataFrame, taxonomy: pd.DataFrame, level: str
) -> pd.DataFrame:
    labels = taxonomy[level].reindex(relative.index).fillna("Unclassified")
    numeric = pd.DataFrame(
        relative.to_numpy(dtype=float),
        index=labels.to_numpy(),
        columns=relative.columns,
    )
    return numeric.groupby(level=0, sort=False).sum().T


def pcoa(distance_matrix: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    n = distance_matrix.shape[0]
    centering = np.eye(n) - np.ones((n, n)) / n
    gram = -0.5 * centering @ (distance_matrix**2) @ centering
    eigenvalues, eigenvectors = np.linalg.eigh(gram)
    order = np.argsort(eigenvalues)[::-1]
    eigenvalues = eigenvalues[order]
    eigenvectors = eigenvectors[:, order]
    positive = eigenvalues > max(eigenvalues.max() * 1e-10, 1e-12)
    eigenvalues = eigenvalues[positive]
    eigenvectors = eigenvectors[:, positive]
    coordinates = eigenvectors * np.sqrt(eigenvalues)
    explained = eigenvalues / eigenvalues.sum()
    return coordinates, explained


def permanova(
    distance_matrix: np.ndarray,
    labels: np.ndarray,
    permutations: int,
    seed: int,
) -> dict:
    labels = np.asarray(labels)
    unique = np.unique(labels)
    n = len(labels)
    g = len(unique)

    def statistic(current_labels: np.ndarray) -> tuple[float, float]:
        total_ss = np.sum(np.triu(distance_matrix**2, 1)) / n
        within_ss = 0.0
        for group in unique:
            indices = np.where(current_labels == group)[0]
            submatrix = distance_matrix[np.ix_(indices, indices)]
            within_ss += np.sum(np.triu(submatrix**2, 1)) / len(indices)
        between_ss = total_ss - within_ss
        pseudo_f = (between_ss / (g - 1)) / (
            within_ss / (n - g)
        )
        r2 = between_ss / total_ss
        return float(pseudo_f), float(r2)

    observed_f, observed_r2 = statistic(labels)
    rng = np.random.default_rng(seed)
    extreme = 0
    for _ in range(permutations):
        permuted = rng.permutation(labels)
        permuted_f, _ = statistic(permuted)
        extreme += permuted_f >= observed_f
    p_value = (extreme + 1) / (permutations + 1)
    return {
        "test": "PERMANOVA",
        "groups": int(g),
        "samples": int(n),
        "permutations": permutations,
        "pseudo_f": observed_f,
        "r2": observed_r2,
        "p_value": float(p_value),
    }


def betadisp(
    coordinates: np.ndarray,
    labels: np.ndarray,
    permutations: int,
    seed: int,
) -> dict:
    labels = np.asarray(labels)
    unique = np.unique(labels)

    def statistic(current_labels: np.ndarray) -> tuple[float, np.ndarray]:
        distances = np.zeros(len(current_labels))
        for group in unique:
            mask = current_labels == group
            centroid = coordinates[mask].mean(axis=0)
            distances[mask] = np.linalg.norm(coordinates[mask] - centroid, axis=1)
        overall = distances.mean()
        between = sum(
            np.sum(current_labels == group)
            * (distances[current_labels == group].mean() - overall) ** 2
            for group in unique
        )
        within = sum(
            np.sum(
                (
                    distances[current_labels == group]
                    - distances[current_labels == group].mean()
                )
                ** 2
            )
            for group in unique
        )
        pseudo_f = (between / (len(unique) - 1)) / (
            within / (len(current_labels) - len(unique))
        )
        return float(pseudo_f), distances

    observed_f, observed_distances = statistic(labels)
    rng = np.random.default_rng(seed)
    extreme = 0
    for _ in range(permutations):
        permuted = rng.permutation(labels)
        permuted_f, _ = statistic(permuted)
        extreme += permuted_f >= observed_f
    return {
        "test": "PERMDISP",
        "groups": int(len(unique)),
        "samples": int(len(labels)),
        "permutations": permutations,
        "pseudo_f": observed_f,
        "p_value": float((extreme + 1) / (permutations + 1)),
        "mean_distance_to_centroid": {
            group: float(observed_distances[labels == group].mean())
            for group in unique
        },
    }


def mantel_test(
    community_distance: np.ndarray,
    environmental_distance: np.ndarray,
    permutations: int,
    seed: int,
) -> dict:
    indices = np.triu_indices_from(community_distance, k=1)
    observed = stats.pearsonr(
        community_distance[indices], environmental_distance[indices]
    )
    rng = np.random.default_rng(seed)
    extreme = 0
    for _ in range(permutations):
        order = rng.permutation(community_distance.shape[0])
        permuted = community_distance[np.ix_(order, order)]
        value = np.corrcoef(permuted[indices], environmental_distance[indices])[0, 1]
        extreme += value >= observed.statistic
    return {
        "mantel_r": float(observed.statistic),
        "p_value": float((extreme + 1) / (permutations + 1)),
    }


def db_rda(
    coordinates: np.ndarray,
    environment: pd.DataFrame,
    permutations: int,
    seed: int,
) -> tuple[dict, pd.DataFrame, pd.DataFrame]:
    response = coordinates - coordinates.mean(axis=0)
    predictors = environment.to_numpy(dtype=float)
    n, p = predictors.shape
    design = np.column_stack([np.ones(n), predictors])

    def fit(current_response: np.ndarray) -> tuple[float, float, np.ndarray]:
        beta, *_ = np.linalg.lstsq(design, current_response, rcond=None)
        fitted = design @ beta
        residual = current_response - fitted
        sst = np.sum(current_response**2)
        sse = np.sum(residual**2)
        ssr = sst - sse
        r2 = ssr / sst
        pseudo_f = (ssr / p) / (sse / (n - p - 1))
        return float(r2), float(pseudo_f), fitted

    observed_r2, observed_f, fitted = fit(response)
    adjusted_r2 = 1 - (1 - observed_r2) * (n - 1) / (n - p - 1)
    rng = np.random.default_rng(seed)
    extreme = 0
    for _ in range(permutations):
        permuted = response[rng.permutation(n)]
        permuted_r2, _, _ = fit(permuted)
        extreme += permuted_r2 >= observed_r2

    fitted_centered = fitted - fitted.mean(axis=0)
    u, singular, _ = np.linalg.svd(fitted_centered, full_matrices=False)
    site_scores = u[:, :2] * singular[:2]
    axis_explained = (singular**2) / (singular**2).sum()
    arrows = np.zeros((p, 2))
    for column in range(p):
        for axis in range(2):
            arrows[column, axis] = np.corrcoef(
                predictors[:, column], site_scores[:, axis]
            )[0, 1]
    scale = np.max(np.linalg.norm(site_scores, axis=1)) * 0.85
    arrows = arrows / max(np.max(np.linalg.norm(arrows, axis=1)), 1e-12) * scale

    result = {
        "test": "distance-based RDA on positive PCoA axes",
        "samples": int(n),
        "predictors": int(p),
        "permutations": permutations,
        "r2": observed_r2,
        "adjusted_r2": float(adjusted_r2),
        "pseudo_f": observed_f,
        "p_value": float((extreme + 1) / (permutations + 1)),
        "axis_explained_fraction_of_fitted": {
            "axis1": float(axis_explained[0]),
            "axis2": float(axis_explained[1]),
        },
    }
    site_frame = pd.DataFrame(
        site_scores, index=environment.index, columns=["dbRDA1", "dbRDA2"]
    )
    arrow_frame = pd.DataFrame(
        arrows, index=environment.columns, columns=["x", "y"]
    )
    return result, site_frame, arrow_frame


def confidence_ellipse(
    x: np.ndarray, y: np.ndarray, ax: plt.Axes, color: str, n_std: float = 1.95
) -> None:
    if len(x) < 3:
        return
    covariance = np.cov(x, y)
    eigenvalues, eigenvectors = np.linalg.eigh(covariance)
    order = eigenvalues.argsort()[::-1]
    eigenvalues = eigenvalues[order]
    eigenvectors = eigenvectors[:, order]
    angle = np.degrees(np.arctan2(eigenvectors[1, 0], eigenvectors[0, 0]))
    width, height = 2 * n_std * np.sqrt(np.maximum(eigenvalues, 0))
    ellipse = Ellipse(
        xy=(np.mean(x), np.mean(y)),
        width=width,
        height=height,
        angle=angle,
        facecolor=color,
        edgecolor=color,
        alpha=0.08,
        linewidth=1.8,
    )
    ax.add_patch(ellipse)


def save_figure(fig: plt.Figure, results_dir: Path, docs_assets: Path, name: str) -> None:
    base = results_dir / "figures" / name
    fig.savefig(base.with_suffix(".png"), dpi=220, bbox_inches="tight", facecolor="white")
    fig.savefig(base.with_suffix(".svg"), bbox_inches="tight", facecolor="white")
    plt.close(fig)
    shutil.copy2(base.with_suffix(".png"), docs_assets / f"{name}.png")
    shutil.copy2(base.with_suffix(".svg"), docs_assets / f"{name}.svg")


def native(value):
    if isinstance(value, dict):
        return {str(key): native(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [native(item) for item in value]
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        value = float(value)
    if isinstance(value, float) and (math.isnan(value) or math.isinf(value)):
        return None
    if isinstance(value, np.ndarray):
        return native(value.tolist())
    return value


def write_json(path: Path, payload: dict) -> None:
    with path.open("w", encoding="utf-8") as handle:
        json.dump(native(payload), handle, ensure_ascii=False, indent=2, allow_nan=False)


def significance_stars(fdr: float) -> str:
    if not np.isfinite(fdr):
        return ""
    if fdr < 0.001:
        return "***"
    if fdr < 0.01:
        return "**"
    if fdr < 0.05:
        return "*"
    return "ns"


def main() -> None:
    config = read_config()
    results_dir = ROOT / config["outputs"]["results_dir"]
    docs_data_dir = ROOT / config["outputs"]["docs_data_dir"]
    docs_assets = ROOT / "docs" / "assets"
    figures_dir = results_dir / "figures"
    for path in (results_dir, figures_dir, docs_data_dir, docs_assets):
        path.mkdir(parents=True, exist_ok=True)

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.titleweight": "bold",
            "axes.labelcolor": COLORS["ink"],
            "text.color": COLORS["ink"],
            "xtick.color": COLORS["muted"],
            "ytick.color": COLORS["muted"],
            "axes.edgecolor": "#CBD5E1",
        }
    )

    files = {key: ROOT / value for key, value in config["files"].items()}
    checksums = {}
    for key, path in files.items():
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        checksums[key] = {
            "path": str(path.relative_to(ROOT)).replace("\\", "/"),
            "sha256": digest,
        }
    write_json(results_dir / "input_checksums.json", checksums)

    otu = read_rdata(files["otu_table"])
    metadata = read_rdata(files["sample_metadata"])
    taxonomy = read_rdata(files["taxonomy"])
    environment_all = read_rdata(files["environment"])

    columns = config["columns"]
    metadata.index = metadata[columns["sample_id"]].astype(str)
    environment_all.index = environment_all.index.astype(str)

    checks: dict = {}
    issues: list[str] = []

    if otu.index.duplicated().any():
        issues.append("Duplicated feature identifiers in OTU table")
    if otu.columns.duplicated().any():
        issues.append("Duplicated sample identifiers in OTU table")
    if metadata.index.duplicated().any():
        issues.append("Duplicated sample identifiers in metadata")
    if not set(otu.columns) == set(metadata.index):
        issues.append("OTU sample IDs and metadata IDs do not match exactly")
    if not set(otu.index) == set(taxonomy.index):
        issues.append("OTU feature IDs and taxonomy IDs do not match exactly")
    if not np.issubdtype(otu.to_numpy().dtype, np.number):
        issues.append("OTU table contains non-numeric values")
    if np.isnan(otu.to_numpy(dtype=float)).any() or (otu.to_numpy(dtype=float) < 0).any():
        issues.append("OTU table contains missing or negative values")
    if issues:
        raise ValueError("; ".join(issues))

    sample_ids = list(otu.columns)
    metadata = metadata.loc[sample_ids].copy()
    environment_columns = config["analysis"]["environment_columns"]
    environment = environment_all.loc[sample_ids, environment_columns].copy()
    if environment.isna().any().any():
        raise ValueError("Environment table contains missing modeled values")

    checks["input_shapes"] = {
        "otus": int(otu.shape[0]),
        "samples": int(otu.shape[1]),
        "taxonomy_rows": int(taxonomy.shape[0]),
        "environment_rows_matched": int(environment.shape[0]),
    }
    checks["sample_ids_match"] = True
    checks["feature_ids_match"] = True
    checks["missing_environment_values"] = int(environment.isna().sum().sum())
    checks["minimum_sequencing_depth"] = int(otu.sum(axis=0).min())
    checks["maximum_sequencing_depth"] = int(otu.sum(axis=0).max())
    checks["group_sizes"] = {
        str(key): int(value)
        for key, value in metadata[columns["group"]].value_counts().items()
    }

    group_salinity = pd.crosstab(metadata[columns["group"]], metadata[columns["salinity"]])
    perfect_confounding = all(
        ((row > 0).sum() == 1) for _, row in group_salinity.iterrows()
    )
    checks["group_salinity_crosstab"] = group_salinity.to_dict()
    checks["flags"] = []
    if perfect_confounding:
        checks["flags"].append(
            "Salinity is perfectly determined by habitat group (IW non-saline; CW/TW saline); salinity and habitat effects cannot be separated."
        )
    if metadata[columns["region_type"]].nunique() > 1:
        checks["flags"].append(
            "Sampling region (Type) is nested within habitat group; regional climate differences may contribute."
        )

    taxonomy = taxonomy.copy()
    taxonomy["Phylum_clean"] = clean_label(taxonomy["Phylum"])
    taxonomy["Genus_clean"] = clean_label(taxonomy["Genus"])
    checks["kingdom_counts"] = {
        str(key): int(value)
        for key, value in taxonomy["Kingdom"].value_counts().items()
    }
    keep_kingdom = taxonomy["Kingdom"].isin(config["preprocessing"]["kingdoms"])
    otu_euk_removed = int((~keep_kingdom).sum())
    otu = otu.loc[keep_kingdom].copy()
    taxonomy = taxonomy.loc[otu.index].copy()
    checks["removed_non_target_kingdom_features"] = otu_euk_removed

    total_counts = otu.sum(axis=1)
    total_relative = total_counts / total_counts.sum()
    occurrence = (otu > 0).sum(axis=1) / otu.shape[1]
    keep_feature = (
        total_relative >= config["preprocessing"]["min_total_relative_abundance"]
    ) & (
        occurrence >= config["preprocessing"]["min_occurrence_fraction"]
    )
    otu_filtered = otu.loc[keep_feature].copy()
    taxonomy = taxonomy.loc[otu_filtered.index].copy()
    checks["filtering"] = {
        "thresholds": config["preprocessing"],
        "features_before_filter": int(otu.shape[0]),
        "features_after_filter": int(otu_filtered.shape[0]),
        "features_removed": int((~keep_feature).sum()),
    }

    rare_counts_array = rarefy_without_replacement(
        otu_filtered.to_numpy(dtype=np.int64),
        int(config["preprocessing"]["rarefaction_depth"]),
        int(config["preprocessing"]["seed"]),
    )
    rare_counts = pd.DataFrame(
        rare_counts_array, index=otu_filtered.index, columns=otu_filtered.columns
    )
    nonzero = rare_counts.sum(axis=1) > 0
    rare_counts = rare_counts.loc[nonzero]
    taxonomy = taxonomy.loc[rare_counts.index]
    checks["rarefaction"] = {
        "depth": int(config["preprocessing"]["rarefaction_depth"]),
        "seed": int(config["preprocessing"]["seed"]),
        "sampling": "without replacement",
        "features_after_rarefaction": int(rare_counts.shape[0]),
        "samples_after_rarefaction": int(rare_counts.shape[1]),
        "all_sample_sums_equal_depth": bool(
            (rare_counts.sum(axis=0) == config["preprocessing"]["rarefaction_depth"]).all()
        ),
    }
    relative = rare_counts / rare_counts.sum(axis=0)

    alpha = alpha_table(relative)
    alpha_with_meta = alpha.join(metadata).join(environment)
    alpha_with_meta.to_csv(results_dir / "alpha_diversity.csv", encoding="utf-8-sig")

    alpha_kw_rows: list[dict] = []
    pairwise_rows: list[dict] = []
    available_groups = [group for group in GROUP_ORDER if group in metadata[columns["group"]].unique()]
    for metric in config["analysis"]["alpha_metrics"]:
        groups = [
            alpha.loc[metadata[columns["group"]] == group, metric].to_numpy()
            for group in available_groups
        ]
        statistic, p_value = safe_kruskal(groups)
        alpha_kw_rows.append(
            {
                "metric": metric,
                "test": "Kruskal-Wallis",
                "statistic": statistic,
                "p_value": p_value,
                "n_samples": int(alpha.shape[0]),
                "groups": len(groups),
            }
        )
        for first, second in combinations(available_groups, 2):
            first_values = alpha.loc[
                metadata[columns["group"]] == first, metric
            ].to_numpy()
            second_values = alpha.loc[
                metadata[columns["group"]] == second, metric
            ].to_numpy()
            u_value, pair_p, rank_biserial = safe_mannwhitney(
                first_values, second_values
            )
            pairwise_rows.append(
                {
                    "metric": metric,
                    "contrast": f"{first} vs {second}",
                    "first_group": first,
                    "second_group": second,
                    "test": "Mann-Whitney U",
                    "statistic": u_value,
                    "rank_biserial": rank_biserial,
                    "direction": (
                        f"{first} > {second}"
                        if rank_biserial > 0
                        else f"{second} > {first}"
                    ),
                    "p_value": pair_p,
                    "n_first": int(len(first_values)),
                    "n_second": int(len(second_values)),
                }
            )
    alpha_kw = pd.DataFrame(alpha_kw_rows)
    alpha_kw["fdr"] = bh_fdr(alpha_kw["p_value"])
    alpha_kw.to_csv(results_dir / "alpha_kruskal.csv", index=False, encoding="utf-8-sig")

    alpha_pairwise = pd.DataFrame(pairwise_rows)
    alpha_pairwise["fdr_within_metric"] = np.nan
    for metric, indices in alpha_pairwise.groupby("metric").groups.items():
        alpha_pairwise.loc[indices, "fdr_within_metric"] = bh_fdr(
            alpha_pairwise.loc[indices, "p_value"]
        )
    alpha_pairwise.to_csv(
        results_dir / "alpha_pairwise.csv", index=False, encoding="utf-8-sig"
    )

    phylum = aggregate_taxa(relative, taxonomy, "Phylum_clean")
    genus = aggregate_taxa(relative, taxonomy, "Genus_clean")
    phylum.to_csv(results_dir / "phylum_abundance_by_sample.csv", encoding="utf-8-sig")
    genus.to_csv(results_dir / "genus_abundance_by_sample.csv", encoding="utf-8-sig")

    composition_rows = []
    for frame, level, top_n in ((phylum, "Phylum", 9), (genus, "Genus", 11)):
        means = frame.mean(axis=0).sort_values(ascending=False)
        selected = means.head(top_n).index.tolist()
        grouped = frame.copy()
        grouped["Other"] = grouped.drop(columns=selected).sum(axis=1)
        keep = selected + ["Other"]
        grouped = grouped[keep]
        combined = grouped.join(metadata)
        for group in available_groups:
            subset = combined.loc[combined[columns["group"]] == group]
            saline_label = subset[columns["salinity"]].iloc[0]
            for taxon in keep:
                composition_rows.append(
                    {
                        "level": level,
                        "group": group,
                        "group_label": GROUP_LABELS.get(group, group),
                        "salinity": saline_label,
                        "taxon": taxon,
                        "mean_proportion": float(subset[taxon].mean()),
                        "sd_proportion": float(subset[taxon].std(ddof=1)),
                        "n": int(len(subset)),
                    }
                )
    composition = pd.DataFrame(composition_rows)
    composition.to_csv(
        results_dir / "composition_group_mean.csv",
        index=False,
        encoding="utf-8-sig",
    )

    def differential_test(
        abundance: pd.DataFrame, level: str
    ) -> pd.DataFrame:
        rows = []
        labels = metadata[columns["group"]].to_numpy()
        for taxon in abundance.columns:
            if taxon == "Unclassified":
                continue
            values = abundance[taxon].to_numpy(dtype=float)
            if values.mean() < config["analysis"]["min_taxon_mean_proportion"]:
                continue
            group_values = [
                values[labels == group] for group in available_groups
            ]
            statistic, p_value = safe_kruskal(group_values)
            group_means = {
                group: float(values[labels == group].mean())
                for group in available_groups
            }
            top_group = max(group_means, key=group_means.get)
            rows.append(
                {
                    "level": level,
                    "taxon": taxon,
                    "test": "Kruskal-Wallis",
                    "statistic": statistic,
                    "p_value": p_value,
                    "mean_proportion": float(values.mean()),
                    "max_group_mean": float(max(group_means.values())),
                    "min_group_mean": float(min(group_means.values())),
                    "effect_range": float(
                        max(group_means.values()) - min(group_means.values())
                    ),
                    "enriched_group": top_group,
                    "group_means": group_means,
                    "n_samples": int(len(values)),
                }
            )
        result = pd.DataFrame(rows).sort_values("p_value").reset_index(drop=True)
        result["fdr"] = bh_fdr(result["p_value"])
        return result

    differential_phylum = differential_test(phylum, "Phylum")
    differential_genus = differential_test(genus, "Genus")
    differential_phylum.drop(columns=["group_means"]).to_csv(
        results_dir / "differential_phylum.csv", index=False, encoding="utf-8-sig"
    )
    differential_genus_for_csv = differential_genus.copy()
    for group in available_groups:
        differential_genus_for_csv[f"mean_{group}"] = differential_genus[
            "group_means"
        ].apply(lambda value: value.get(group, np.nan))
    differential_genus_for_csv.drop(columns=["group_means"]).to_csv(
        results_dir / "differential_genus.csv", index=False, encoding="utf-8-sig"
    )

    sample_matrix = relative.T.to_numpy(dtype=float)
    community_distance = squareform(pdist(sample_matrix, metric="braycurtis"))
    coordinates, explained = pcoa(community_distance)
    pcoa_frame = pd.DataFrame(
        coordinates[:, :2], index=sample_ids, columns=["PCoA1", "PCoA2"]
    )
    pcoa_frame["explained_axis1"] = explained[0]
    pcoa_frame["explained_axis2"] = explained[1]
    pcoa_with_meta = pcoa_frame.join(metadata).join(alpha).join(environment)
    pcoa_with_meta.to_csv(results_dir / "beta_pcoa_scores.csv", encoding="utf-8-sig")

    group_labels = metadata[columns["group"]].to_numpy()
    permanova_overall = permanova(
        community_distance,
        group_labels,
        int(config["analysis"]["permutations"]),
        int(config["preprocessing"]["seed"]) + 101,
    )
    permdisp_overall = betadisp(
        coordinates,
        group_labels,
        int(config["analysis"]["permutations"]),
        int(config["preprocessing"]["seed"]) + 202,
    )
    pairwise_beta_rows = []
    for first, second in combinations(available_groups, 2):
        indices = np.where(np.isin(group_labels, [first, second]))[0]
        sub_distance = community_distance[np.ix_(indices, indices)]
        sub_labels = group_labels[indices]
        sub_coordinates = coordinates[indices]
        perm = permanova(
            sub_distance,
            sub_labels,
            int(config["analysis"]["permutations"]),
            int(config["preprocessing"]["seed"]) + 303 + len(pairwise_beta_rows),
        )
        disp = betadisp(
            sub_coordinates,
            sub_labels,
            int(config["analysis"]["permutations"]),
            int(config["preprocessing"]["seed"]) + 404 + len(pairwise_beta_rows),
        )
        pairwise_beta_rows.append(
            {
                "contrast": f"{first} vs {second}",
                "n_first": int(np.sum(sub_labels == first)),
                "n_second": int(np.sum(sub_labels == second)),
                "permanova_pseudo_f": perm["pseudo_f"],
                "permanova_r2": perm["r2"],
                "permanova_p": perm["p_value"],
                "permdist_pseudo_f": disp["pseudo_f"],
                "permdist_p": disp["p_value"],
            }
        )
    pairwise_beta = pd.DataFrame(pairwise_beta_rows)
    pairwise_beta["permanova_fdr"] = bh_fdr(pairwise_beta["permanova_p"])
    pairwise_beta["permdist_fdr"] = bh_fdr(pairwise_beta["permdist_p"])
    pairwise_beta.to_csv(
        results_dir / "beta_pairwise.csv", index=False, encoding="utf-8-sig"
    )
    write_json(results_dir / "beta_permanova.json", permanova_overall)
    write_json(results_dir / "beta_permdist.json", permdisp_overall)

    # Environment standardization and distance matrices.
    environment_standardized = (environment - environment.mean()) / environment.std(ddof=1)
    environment_standardized.to_csv(
        results_dir / "environment_standardized.csv", encoding="utf-8-sig"
    )

    mantel_rows = []
    for index, variable in enumerate(environment_columns):
        env_distance = squareform(
            pdist(environment_standardized[[variable]].to_numpy(), metric="euclidean")
        )
        result = mantel_test(
            community_distance,
            env_distance,
            int(config["analysis"]["permutations"]),
            int(config["preprocessing"]["seed"]) + 500 + index,
        )
        mantel_rows.append(
            {
                "variable": variable,
                "mantel_r": result["mantel_r"],
                "p_value": result["p_value"],
                "permutations": int(config["analysis"]["permutations"]),
                "distance_metric_community": "Bray-Curtis",
                "distance_metric_environment": "Euclidean (standardized)",
            }
        )
    mantel = pd.DataFrame(mantel_rows)
    mantel["fdr"] = bh_fdr(mantel["p_value"])
    mantel = mantel.sort_values("mantel_r", ascending=False)
    mantel.to_csv(results_dir / "environment_mantel.csv", index=False, encoding="utf-8-sig")

    rda_result, rda_sites, rda_arrows = db_rda(
        coordinates,
        environment_standardized,
        int(config["analysis"]["permutations"]),
        int(config["preprocessing"]["seed"]) + 700,
    )
    rda_sites.to_csv(results_dir / "db_rda_sites.csv", encoding="utf-8-sig")
    rda_arrows.to_csv(results_dir / "db_rda_arrows.csv", encoding="utf-8-sig")
    write_json(results_dir / "environment_db_rda.json", rda_result)

    env_group_rows = []
    for variable in environment_columns:
        values = environment[variable]
        statistic, p_value = safe_kruskal(
            [
                values[group_labels == group].to_numpy()
                for group in available_groups
            ]
        )
        env_group_rows.append(
            {
                "variable": variable,
                "test": "Kruskal-Wallis",
                "statistic": statistic,
                "p_value": p_value,
                "n_samples": int(len(values)),
            }
        )
    env_group = pd.DataFrame(env_group_rows)
    env_group["fdr"] = bh_fdr(env_group["p_value"])
    env_group.sort_values("p_value").to_csv(
        results_dir / "environment_group_tests.csv",
        index=False,
        encoding="utf-8-sig",
    )

    # Environment collinearity flag.
    env_spearman = environment.corr(method="spearman")
    collinear_pairs = []
    for first, second in combinations(environment_columns, 2):
        value = env_spearman.loc[first, second]
        if abs(value) >= 0.8:
            collinear_pairs.append(
                {"variable_1": first, "variable_2": second, "spearman_rho": float(value)}
            )
    checks["high_environment_collinearity_pairs"] = collinear_pairs
    if collinear_pairs:
        checks["flags"].append(
            "Several soil variables are highly collinear; db-RDA coefficients must not be interpreted as independent effects."
        )

    alpha_env_rows = []
    for metric in config["analysis"]["alpha_metrics"]:
        for variable in environment_columns:
            result = stats.spearmanr(alpha[metric], environment[variable])
            alpha_env_rows.append(
                {
                    "alpha_metric": metric,
                    "environment_variable": variable,
                    "spearman_rho": result.statistic,
                    "p_value": result.pvalue,
                    "n_samples": int(len(alpha)),
                }
            )
    alpha_env = pd.DataFrame(alpha_env_rows)
    alpha_env["fdr"] = bh_fdr(alpha_env["p_value"])
    alpha_env.sort_values("p_value").to_csv(
        results_dir / "alpha_environment_correlations.csv",
        index=False,
        encoding="utf-8-sig",
    )

    significant_genera = differential_genus.loc[differential_genus["fdr"] < 0.05].copy()
    if significant_genera.empty:
        significant_genera = differential_genus.head(min(15, len(differential_genus))).copy()
    significant_genera = significant_genera.sort_values(
        ["fdr", "effect_range"], ascending=[True, False]
    ).head(18)
    taxon_env_rows = []
    for taxon in significant_genera["taxon"]:
        abundance_values = genus[taxon].to_numpy(dtype=float)
        for variable in environment_columns:
            result = stats.spearmanr(abundance_values, environment[variable])
            taxon_env_rows.append(
                {
                    "taxon": taxon,
                    "environment_variable": variable,
                    "spearman_rho": result.statistic,
                    "p_value": result.pvalue,
                    "n_samples": int(len(abundance_values)),
                }
            )
    taxon_env = pd.DataFrame(taxon_env_rows)
    taxon_env["fdr"] = bh_fdr(taxon_env["p_value"])
    taxon_env.sort_values("p_value").to_csv(
        results_dir / "taxon_environment_correlations.csv",
        index=False,
        encoding="utf-8-sig",
    )

    # Figure 1: Alpha diversity.
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.1))
    plot_metrics = ["Observed", "Shannon", "Simpson"]
    for ax, metric in zip(axes, plot_metrics):
        data = [
            alpha.loc[metadata[columns["group"]] == group, metric].to_numpy()
            for group in available_groups
        ]
        box = ax.boxplot(
            data,
            tick_labels=available_groups,
            patch_artist=True,
            widths=0.58,
            showfliers=False,
            medianprops={"color": COLORS["ink"], "linewidth": 1.8},
        )
        for patch, group in zip(box["boxes"], available_groups):
            patch.set_facecolor(COLORS[group])
            patch.set_alpha(0.22)
            patch.set_edgecolor(COLORS[group])
        rng = np.random.default_rng(11)
        for position, (group, values) in enumerate(zip(available_groups, data), start=1):
            jitter = rng.uniform(-0.12, 0.12, len(values))
            ax.scatter(
                position + jitter,
                values,
                s=22,
                color=COLORS[group],
                alpha=0.72,
                edgecolors="white",
                linewidths=0.45,
                zorder=3,
            )
        kw = alpha_kw.loc[alpha_kw["metric"] == metric].iloc[0]
        ax.set_title(metric, loc="left", fontsize=13)
        ax.set_xlabel("")
        ax.set_ylabel("Diversity value" if metric != "Observed" else "Observed richness")
        ax.grid(axis="y", color=COLORS["grid"], linewidth=0.7)
        ax.set_axisbelow(True)
        ax.text(
            0.02,
            0.98,
            f"Kruskal-Wallis H = {kw['statistic']:.1f}, p = {kw['p_value']:.2g}",
            transform=ax.transAxes,
            va="top",
            fontsize=8.7,
            color=COLORS["muted"],
        )
    fig.suptitle("Alpha diversity across wetland habitats", x=0.07, ha="left", fontsize=16, fontweight="bold")
    fig.text(0.07, 0.01, "Boxes: median and IQR; points: individual soil samples (n = 30 per group).", fontsize=9, color=COLORS["muted"])
    fig.tight_layout(rect=[0, 0.04, 1, 0.92])
    save_figure(fig, results_dir, docs_assets, "fig1_alpha_diversity")

    # Figure 2: Phylum composition.
    phylum_comp = composition.loc[composition["level"] == "Phylum"].copy()
    taxon_order = (
        phylum_comp.groupby("taxon")["mean_proportion"].mean().sort_values(ascending=False).index.tolist()
    )
    fig, ax = plt.subplots(figsize=(10.6, 5.5))
    palette = [
        "#0F766E",
        "#EA580C",
        "#2563EB",
        "#7C3AED",
        "#DB2777",
        "#CA8A04",
        "#0891B2",
        "#4F46E5",
        "#65A30D",
        "#94A3B8",
    ]
    bottoms = np.zeros(len(available_groups))
    x = np.arange(len(available_groups))
    for color, taxon in zip(palette, taxon_order):
        values = np.array(
            [
                phylum_comp.loc[
                    (phylum_comp["group"] == group)
                    & (phylum_comp["taxon"] == taxon),
                    "mean_proportion",
                ].iloc[0]
                * 100
                for group in available_groups
            ]
        )
        ax.bar(
            x,
            values,
            bottom=bottoms,
            color=color if taxon != "Other" else COLORS["Other"],
            width=0.68,
            label=taxon,
            edgecolor="white",
            linewidth=0.6,
        )
        bottoms += values
    ax.set_xticks(x, [GROUP_LABELS.get(group, group) for group in available_groups])
    ax.set_ylabel("Mean relative abundance (%)")
    ax.set_ylim(0, 100)
    ax.set_title("Phylum composition of wetland soils", loc="left", fontsize=16)
    ax.grid(axis="y", color=COLORS["grid"], linewidth=0.7)
    ax.set_axisbelow(True)
    handles, labels = ax.get_legend_handles_labels()
    ax.legend(
        handles[::-1],
        labels[::-1],
        bbox_to_anchor=(1.01, 1),
        loc="upper left",
        frameon=False,
        fontsize=8.8,
    )
    fig.text(0.02, 0.01, "Group means of rarefied relative abundance; minor phyla are combined as Other.", fontsize=9, color=COLORS["muted"])
    fig.tight_layout(rect=[0, 0.04, 0.82, 1])
    save_figure(fig, results_dir, docs_assets, "fig2_phylum_composition")

    # Figure 3: PCoA.
    fig, ax = plt.subplots(figsize=(8.4, 6.4))
    for group in available_groups:
        mask = metadata[columns["group"]] == group
        x_values = pcoa_frame.loc[mask, "PCoA1"].to_numpy()
        y_values = pcoa_frame.loc[mask, "PCoA2"].to_numpy()
        confidence_ellipse(x_values, y_values, ax, COLORS[group])
        ax.scatter(
            x_values,
            y_values,
            s=48,
            color=COLORS[group],
            alpha=0.84,
            edgecolor="white",
            linewidth=0.8,
            label=GROUP_LABELS.get(group, group),
        )
    ax.axhline(0, color="#CBD5E1", linewidth=0.8, linestyle="--")
    ax.axvline(0, color="#CBD5E1", linewidth=0.8, linestyle="--")
    ax.set_xlabel(f"PCoA1 ({explained[0] * 100:.1f}% of Bray-Curtis variation)")
    ax.set_ylabel(f"PCoA2 ({explained[1] * 100:.1f}% of Bray-Curtis variation)")
    ax.set_title("Beta-diversity ordination of soil communities", loc="left", fontsize=16)
    ax.legend(frameon=False, loc="best")
    ax.grid(color="#F1F5F9", linewidth=0.6)
    ax.text(
        0.02,
        0.98,
        (
            f"PERMANOVA: R² = {permanova_overall['r2']:.3f}, "
            f"p = {permanova_overall['p_value']:.3f}\n"
            f"PERMDISP: p = {permdisp_overall['p_value']:.3f}"
        ),
        transform=ax.transAxes,
        va="top",
        fontsize=10,
        bbox={"boxstyle": "round,pad=0.45", "facecolor": "white", "edgecolor": "#E2E8F0"},
    )
    fig.text(
        0.02,
        0.01,
        "Bray-Curtis distance after rarefaction; ellipses show 95% normal concentration regions.",
        fontsize=9,
        color=COLORS["muted"],
    )
    fig.tight_layout(rect=[0, 0.04, 1, 1])
    save_figure(fig, results_dir, docs_assets, "fig3_beta_pcoa")

    # Figure 4: Differential genera effect sizes.
    top_diff = differential_genus.sort_values(["fdr", "effect_range"], ascending=[True, False]).head(15).copy()
    top_diff = top_diff.sort_values("effect_range", ascending=True)
    fig, ax = plt.subplots(figsize=(9.2, 6.8))
    bar_colors = [COLORS.get(group, COLORS["muted"]) for group in top_diff["enriched_group"]]
    ax.barh(
        top_diff["taxon"],
        top_diff["effect_range"] * 100,
        color=bar_colors,
        alpha=0.86,
    )
    for y_position, (_, row) in enumerate(top_diff.iterrows()):
        ax.text(
            row["effect_range"] * 100 + max(top_diff["effect_range"]) * 1.2,
            y_position,
            f"{significance_stars(row['fdr'])}  {row['enriched_group']}",
            va="center",
            fontsize=8.5,
        )
    ax.set_xlabel("Maximum minus minimum group mean (percentage points)")
    ax.set_title("Genus-level divergence among wetland habitats", loc="left", fontsize=16)
    ax.grid(axis="x", color=COLORS["grid"], linewidth=0.7)
    ax.set_axisbelow(True)
    ax.set_xlim(0, max(top_diff["effect_range"]) * 121)
    handles = [
        plt.Line2D([0], [0], marker="s", linestyle="", color=COLORS[group], label=GROUP_LABELS[group])
        for group in available_groups
    ]
    ax.legend(handles=handles, frameon=False, loc="lower right")
    fig.text(
        0.02,
        0.01,
        "Bars: group-mean abundance range; labels: enriched group and BH-adjusted significance.",
        fontsize=9,
        color=COLORS["muted"],
    )
    fig.tight_layout(rect=[0, 0.04, 1, 1])
    save_figure(fig, results_dir, docs_assets, "fig4_differential_genera")

    # Figure 5: Mantel associations.
    mantel_plot = mantel.sort_values("mantel_r")
    fig, ax = plt.subplots(figsize=(8.2, 5.4))
    mantel_colors = [
        COLORS["accent"] if fdr < 0.05 else COLORS["Other"]
        for fdr in mantel_plot["fdr"]
    ]
    ax.barh(mantel_plot["variable"], mantel_plot["mantel_r"], color=mantel_colors, alpha=0.9)
    for y_position, (_, row) in enumerate(mantel_plot.iterrows()):
        x_position = row["mantel_r"]
        label_x = x_position + 0.012 if x_position >= 0 else 0.015
        ax.text(
            label_x,
            y_position,
            f"{significance_stars(row['fdr'])}  r = {x_position:.2f}",
            va="center",
            ha="left",
            fontsize=8.7,
        )
    ax.axvline(0, color="#64748B", linewidth=0.8)
    ax.set_xlabel("Mantel r (Bray-Curtis community distance vs environmental distance)")
    ax.set_title("Environmental distance correlated with community turnover", loc="left", fontsize=15)
    ax.grid(axis="x", color=COLORS["grid"], linewidth=0.7)
    ax.set_axisbelow(True)
    lower = min(mantel_plot["mantel_r"].min() - 0.1, -0.05)
    upper = mantel_plot["mantel_r"].max() + 0.22
    ax.set_xlim(lower, upper)
    fig.text(
        0.02,
        0.01,
        "Purple: BH-adjusted p < 0.05. Standardized Euclidean environmental distance; 999 permutations.",
        fontsize=9,
        color=COLORS["muted"],
    )
    fig.tight_layout(rect=[0, 0.04, 1, 1])
    save_figure(fig, results_dir, docs_assets, "fig5_environment_mantel")

    # Figure 6: db-RDA ordination.
    fig, ax = plt.subplots(figsize=(8.5, 6.4))
    for group in available_groups:
        mask = metadata[columns["group"]] == group
        ax.scatter(
            rda_sites.loc[mask, "dbRDA1"],
            rda_sites.loc[mask, "dbRDA2"],
            s=44,
            color=COLORS[group],
            alpha=0.83,
            edgecolor="white",
            linewidth=0.7,
            label=GROUP_LABELS[group],
        )
    rda_label_positions = {
        "Temperature": (0.37, 0.235),
        "Conductivity": (0.28, 0.255),
        "Precipitation": (0.23, 0.305),
        "pH": (0.21, -0.25),
        "NH4": (0.01, -0.105),
        "TOC": (-0.17, 0.10),
        "TN": (-0.19, 0.025),
        "NO3": (-0.10, -0.025),
        "Altitude": (0.09, -0.145),
    }
    for variable, row in rda_arrows.iterrows():
        ax.annotate(
            "",
            xy=(row["x"], row["y"]),
            xytext=(0, 0),
            arrowprops={"arrowstyle": "->", "color": "#334155", "lw": 1.1},
        )
        label_x, label_y = rda_label_positions.get(
            variable, (row["x"] * 1.08, row["y"] * 1.08)
        )
        ax.text(
            label_x,
            label_y,
            variable,
            fontsize=8.5,
            color="#334155",
            ha="center",
            va="center",
        )
    ax.axhline(0, color="#CBD5E1", linewidth=0.7, linestyle="--")
    ax.axvline(0, color="#CBD5E1", linewidth=0.7, linestyle="--")
    ax.set_xlabel("db-RDA1")
    ax.set_ylabel("db-RDA2")
    ax.set_title("Distance-based redundancy analysis", loc="left", fontsize=16)
    ax.legend(frameon=False, loc="best")
    ax.grid(color="#F1F5F9", linewidth=0.6)
    ax.text(
        0.02,
        0.98,
        (
            f"R² = {rda_result['r2']:.3f}; adjusted R² = {rda_result['adjusted_r2']:.3f}\n"
            f"pseudo-F = {rda_result['pseudo_f']:.2f}; permutation p = {rda_result['p_value']:.3f}"
        ),
        transform=ax.transAxes,
        va="top",
        fontsize=9.5,
        bbox={"boxstyle": "round,pad=0.4", "facecolor": "white", "edgecolor": "#E2E8F0"},
    )
    fig.text(
        0.02,
        0.01,
        "Arrows show correlations of measured soil variables with constrained axes. Collinearity limits causal interpretation.",
        fontsize=8.8,
        color=COLORS["muted"],
    )
    fig.tight_layout(rect=[0, 0.04, 1, 1])
    save_figure(fig, results_dir, docs_assets, "fig6_db_rda")

    checks["figure_outputs"] = [
        "fig1_alpha_diversity",
        "fig2_phylum_composition",
        "fig3_beta_pcoa",
        "fig4_differential_genera",
        "fig5_environment_mantel",
        "fig6_db_rda",
    ]
    checks["workflow_status"] = "completed"
    write_json(results_dir / "workflow_checks.json", checks)

    top_phylum_rows = (
        composition.loc[composition["level"] == "Phylum"]
        .sort_values(["group", "mean_proportion"], ascending=[True, False])
        .groupby("group", as_index=False)
        .head(3)
    )
    summary = {
        "project_title": config["project_title"],
        "data_provenance": {
            "study": "An et al. (2019), Soil bacterial community structure in Chinese wetlands",
            "journal": "Geoderma 337: 290–299",
            "doi": "10.1016/j.geoderma.2018.09.035",
            "source": "Official microeco tutorial dataset",
            "tutorial_commit": "2df9bbccb70694230d83fbfbb9447a466beee13d",
        },
        "sample_summary": {
            "n_samples": int(otu.shape[1]),
            "groups": checks["group_sizes"],
            "raw_features": int(checks["input_shapes"]["otus"]),
            "filtered_features": int(checks["filtering"]["features_after_filter"]),
            "rarefied_features": int(checks["rarefaction"]["features_after_rarefaction"]),
            "rarefaction_depth": int(config["preprocessing"]["rarefaction_depth"]),
            "sequencing_depth_range": [
                checks["minimum_sequencing_depth"],
                checks["maximum_sequencing_depth"],
            ],
        },
        "quality_checks": checks,
        "alpha_kruskal": alpha_kw.to_dict(orient="records"),
        "alpha_pairwise": alpha_pairwise.to_dict(orient="records"),
        "beta": {
            "pcoa_explained": {
                "axis1": float(explained[0]),
                "axis2": float(explained[1]),
            },
            "permanova": permanova_overall,
            "permdist": permdisp_overall,
            "pairwise": pairwise_beta.to_dict(orient="records"),
        },
        "differential_taxa": {
            "phylum_significant_fdr_0_05": int((differential_phylum["fdr"] < 0.05).sum()),
            "genus_significant_fdr_0_05": int((differential_genus["fdr"] < 0.05).sum()),
        },
        "environment": {
            "mantel": mantel.to_dict(orient="records"),
            "dbrda": rda_result,
            "group_tests": env_group.sort_values("p_value").to_dict(orient="records"),
            "high_collinearity_pairs": collinear_pairs,
        },
        "top_phylum_by_group": top_phylum_rows.to_dict(orient="records"),
    }
    write_json(results_dir / "summary_metrics.json", summary)

    # Compact payload consumed by the GitHub Pages dashboard.
    dashboard_samples = pcoa_with_meta.reset_index(drop=True).copy()
    dashboard = {
        "summary": summary,
        "samples": dashboard_samples.to_dict(orient="records"),
        "alpha_tests": alpha_kw.to_dict(orient="records"),
        "alpha_pairwise": alpha_pairwise.to_dict(orient="records"),
        "composition_phylum": composition.loc[
            composition["level"] == "Phylum"
        ].to_dict(orient="records"),
        "composition_genus": composition.loc[
            composition["level"] == "Genus"
        ].to_dict(orient="records"),
        "differential_genus": differential_genus_for_csv.head(30).to_dict(orient="records"),
        "differential_phylum": differential_phylum.drop(columns=["group_means"]).head(30).to_dict(orient="records"),
        "mantel": mantel.to_dict(orient="records"),
        "alpha_environment": alpha_env.sort_values("p_value").head(30).to_dict(orient="records"),
        "taxon_environment": taxon_env.sort_values("p_value").head(30).to_dict(orient="records"),
        "group_order": available_groups,
    }
    write_json(docs_data_dir / "dashboard.json", dashboard)

    print("Workflow completed.")
    print(f"Samples: {otu.shape[1]}")
    print(
        "Features: "
        f"{otu.shape[0]} raw -> {otu_filtered.shape[0]} filtered -> "
        f"{rare_counts.shape[0]} rarefied"
    )
    print(
        f"PERMANOVA: R2={permanova_overall['r2']:.3f}, "
        f"p={permanova_overall['p_value']:.4f}"
    )
    print(
        f"PERMDISP: p={permdisp_overall['p_value']:.4f}; "
        f"db-RDA R2={rda_result['r2']:.3f}, p={rda_result['p_value']:.4f}"
    )


if __name__ == "__main__":
    main()
