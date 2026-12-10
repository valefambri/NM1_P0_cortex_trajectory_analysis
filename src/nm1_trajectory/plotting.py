"""Manuscript-oriented plotting functions with source-data returns."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import sparse


PALETTE = {"WT": "#8a8984", "NM1 KO": "#e34948"}


def save_figure(fig: Any, path: str | Path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=300, bbox_inches="tight", transparent=True)
    plt.close(fig)


def plot_state_composition(
    composition: pd.DataFrame,
    difference: pd.DataFrame,
    *,
    state_order: list[str],
    condition_key: str,
    wt_label: str,
    ko_label: str,
    title: str,
) -> Any:
    """Plot per-mouse state fractions and the mean KO-minus-WT difference."""
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), gridspec_kw={"width_ratios": [2, 1]})
    sns.stripplot(
        data=composition,
        x="state",
        y="percentage",
        hue=condition_key,
        order=state_order,
        hue_order=[wt_label, ko_label],
        palette={wt_label: PALETTE["WT"], ko_label: PALETTE["NM1 KO"]},
        dodge=True,
        jitter=0.08,
        size=7,
        ax=axes[0],
    )
    sns.pointplot(
        data=composition,
        x="state",
        y="percentage",
        hue=condition_key,
        order=state_order,
        hue_order=[wt_label, ko_label],
        palette={wt_label: "black", ko_label: "darkred"},
        dodge=0.4,
        errorbar="sd",
        markers="D",
        linestyles="none",
        capsize=0.12,
        ax=axes[0],
    )
    handles, labels = axes[0].get_legend_handles_labels()
    axes[0].legend(handles[:2], labels[:2], title="Genotype", frameon=False)
    axes[0].set(xlabel="", ylabel="Cells within lineage (%)")

    sns.barplot(
        data=difference,
        x="state",
        y="KO_minus_WT_pp",
        order=state_order,
        color=PALETTE["NM1 KO"],
        ax=axes[1],
    )
    axes[1].axhline(0, color="black", linewidth=0.8)
    axes[1].set(xlabel="", ylabel="KO − WT difference\n(percentage points)")
    for axis in axes:
        axis.tick_params(axis="x", rotation=30)
    fig.suptitle(title)
    sns.despine()
    fig.tight_layout()
    return fig


def binned_module_activity(
    adata: Any,
    *,
    module: str,
    time_key: str,
    condition_key: str,
    bins: int = 25,
    min_cells: int = 5,
) -> pd.DataFrame:
    """Return median and interquartile module activity in pseudotime bins."""
    data = adata.obs[[time_key, condition_key, module]].copy()
    data[time_key] = pd.to_numeric(data[time_key], errors="coerce")
    data = data.dropna(subset=[time_key])
    edges = np.linspace(data[time_key].min(), data[time_key].max(), bins + 1)
    data["time_bin"] = pd.cut(data[time_key], bins=edges, include_lowest=True)
    rows = []
    for interval, group in data.groupby("time_bin", observed=True):
        for condition, subgroup in group.groupby(condition_key, observed=True):
            values = subgroup[module].to_numpy()
            rows.append(
                {
                    "bin_center": interval.mid,
                    "condition": str(condition),
                    "n_cells": values.size,
                    "median": np.median(values) if values.size >= min_cells else np.nan,
                    "q1": np.percentile(values, 25) if values.size >= min_cells else np.nan,
                    "q3": np.percentile(values, 75) if values.size >= min_cells else np.nan,
                }
            )
    return pd.DataFrame(rows)


def plot_all_module_activities(
    adata: Any,
    *,
    time_key: str,
    condition_key: str,
    bins: int = 25,
    ncols: int = 3,
) -> tuple[Any, pd.DataFrame]:
    """Plot median and IQR for every NMF module and return source data."""
    modules = [column for column in adata.obs if str(column).startswith("Module_")]
    nrows = int(np.ceil(len(modules) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(4 * ncols, 2.8 * nrows), squeeze=False)
    source = []
    for axis, module in zip(axes.flat, modules, strict=False):
        table = binned_module_activity(
            adata,
            module=module,
            time_key=time_key,
            condition_key=condition_key,
            bins=bins,
        )
        table.insert(0, "module", module)
        source.append(table)
        for condition, group in table.groupby("condition", observed=True):
            group = group.sort_values("bin_center")
            valid = group["median"].notna()
            color = PALETTE.get(str(condition))
            x = group.loc[valid, "bin_center"].to_numpy(dtype=float)
            median = group.loc[valid, "median"].to_numpy(dtype=float)
            q1 = group.loc[valid, "q1"].to_numpy(dtype=float)
            q3 = group.loc[valid, "q3"].to_numpy(dtype=float)
            axis.plot(x, median, color=color, label=str(condition))
            axis.fill_between(x, q1, q3, color=color, alpha=0.18)
        axis.set(title=module, xlabel="Pseudotime", ylabel="Module activity")
    for axis in axes.flat[len(modules) :]:
        axis.axis("off")
    handles, labels = axes.flat[0].get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, loc="upper right")
    sns.despine()
    fig.tight_layout()
    return fig, pd.concat(source, ignore_index=True)


def module_weight_difference_table(
    adata: Any,
    *,
    genes: list[str],
    module_index: int,
    time_key: str,
    condition_key: str,
    wt_label: str,
    ko_label: str,
    bins: int = 25,
    min_cells: int = 5,
) -> pd.DataFrame:
    """Summarize module weights and binned KO-minus-WT expression."""
    indices = adata.var_names.get_indexer(genes)
    if (indices < 0).any():
        missing = [gene for gene, index in zip(genes, indices, strict=True) if index < 0]
        raise KeyError(f"Genes absent from NMF object: {missing}")
    matrix = adata[:, genes].X
    matrix = matrix.toarray() if sparse.issparse(matrix) else np.asarray(matrix)
    time = np.asarray(adata.obs[time_key], dtype=float)
    condition = adata.obs[condition_key].astype(str).to_numpy()
    edges = np.linspace(time.min(), time.max(), bins + 1)
    bin_id = np.clip(np.digitize(time, edges) - 1, 0, bins - 1)
    differences = np.full((len(genes), bins), np.nan)
    for index in range(bins):
        wt = (bin_id == index) & (condition == wt_label)
        ko = (bin_id == index) & (condition == ko_label)
        if wt.sum() >= min_cells and ko.sum() >= min_cells:
            differences[:, index] = matrix[ko].mean(axis=0) - matrix[wt].mean(axis=0)
    return pd.DataFrame(
        {
            "gene": genes,
            "nmf_weight": np.asarray(adata.varm["nmf_H"])[indices, module_index],
            "median_KO_minus_WT": np.nanmedian(differences, axis=1),
            "q1": np.nanpercentile(differences, 25, axis=1),
            "q3": np.nanpercentile(differences, 75, axis=1),
        }
    )


def plot_module_weights_and_difference(table: pd.DataFrame, title: str) -> Any:
    """Plot selected gene loadings beside their pseudotime expression difference."""
    fig, axes = plt.subplots(
        1,
        2,
        figsize=(4.2, max(2.8, 0.24 * len(table))),
        sharey=True,
        gridspec_kw={"width_ratios": [1, 1.2], "wspace": 0.08},
    )
    y = np.arange(len(table))[::-1]
    axes[0].barh(y, table["nmf_weight"], color="#8a8984", height=0.65)
    axes[0].set_yticks(y, labels=table["gene"], fontstyle="italic")
    axes[0].set_xlabel("NMF weight")
    colors = np.where(table["median_KO_minus_WT"] > 0, "#e34948", "#2a78d6")
    axes[1].barh(y, table["median_KO_minus_WT"], color=colors, height=0.65)
    axes[1].hlines(y, table["q1"], table["q3"], color="black", linewidth=0.7)
    axes[1].axvline(0, color="#52514e", linewidth=0.6)
    axes[1].set_xlabel("KO − WT\n(median over pseudotime)")
    for axis in axes:
        axis.spines[["top", "right"]].set_visible(False)
        axis.grid(False)
    fig.suptitle(title, x=0.02, ha="left")
    fig.tight_layout()
    return fig


def plot_observed_scores(
    lineage_scores: pd.DataFrame,
    state_scores: pd.DataFrame,
    *,
    condition_key: str,
    state_order: list[str],
    title: str,
    wt_label: str,
    ko_label: str,
) -> Any:
    """Plot replicate-level scores across the lineage and within states."""
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    palette = {wt_label: PALETTE["WT"], ko_label: PALETTE["NM1 KO"]}
    valid_lineage = lineage_scores.dropna(subset=["score"])
    valid_states = state_scores.dropna(subset=["score"])
    sns.stripplot(
        data=valid_lineage,
        x=condition_key,
        y="score",
        order=[wt_label, ko_label],
        hue=condition_key,
        palette=palette,
        size=8,
        legend=False,
        ax=axes[0],
    )
    sns.pointplot(
        data=valid_lineage,
        x=condition_key,
        y="score",
        order=[wt_label, ko_label],
        color="black",
        errorbar="sd",
        markers="D",
        linestyles="none",
        capsize=0.15,
        ax=axes[0],
    )
    sns.stripplot(
        data=valid_states,
        x="state",
        y="score",
        hue=condition_key,
        order=state_order,
        hue_order=[wt_label, ko_label],
        palette=palette,
        dodge=True,
        jitter=0.08,
        size=7,
        ax=axes[1],
    )
    sns.pointplot(
        data=valid_states,
        x="state",
        y="score",
        hue=condition_key,
        order=state_order,
        hue_order=[wt_label, ko_label],
        palette={wt_label: "black", ko_label: "darkred"},
        dodge=0.4,
        errorbar="sd",
        markers="D",
        linestyles="none",
        capsize=0.12,
        ax=axes[1],
    )
    handles, labels = axes[1].get_legend_handles_labels()
    axes[1].legend(handles[:2], labels[:2], title="Genotype", frameon=False)
    axes[0].set(title=f"Entire {title} lineage", xlabel="", ylabel="Observed-count score")
    axes[1].set(title="Within states", xlabel="", ylabel="Observed-count score")
    axes[1].tick_params(axis="x", rotation=30)
    sns.despine()
    fig.tight_layout()
    return fig

