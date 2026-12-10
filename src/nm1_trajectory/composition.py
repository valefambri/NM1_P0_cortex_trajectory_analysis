"""Biological-replicate state-composition analysis."""

from __future__ import annotations

from typing import Any

import pandas as pd


def state_fractions_by_sample(
    adata: Any,
    *,
    states: list[str],
    state_labels: dict[str, str],
    sample_key: str,
    condition_key: str,
    state_key: str = "decipher_clusters",
    wt_label: str = "WT",
    ko_label: str = "NM1 KO",
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Calculate state fractions within a lineage for every biological replicate."""
    states = [str(value) for value in states]
    missing_labels = set(states) - set(state_labels)
    if missing_labels:
        raise KeyError(f"State labels missing for: {sorted(missing_labels)}")

    obs = adata.obs[[sample_key, condition_key, state_key]].copy()
    obs[state_key] = obs[state_key].astype(str)
    obs = obs.loc[obs[state_key].isin(states)]

    counts = (
        obs.groupby([sample_key, condition_key, state_key], observed=True)
        .size()
        .rename("n_cells")
        .reset_index()
    )
    samples = obs[[sample_key, condition_key]].drop_duplicates()
    grid = samples.merge(pd.DataFrame({state_key: states}), how="cross")
    result = grid.merge(counts, on=[sample_key, condition_key, state_key], how="left")
    result["n_cells"] = result["n_cells"].fillna(0).astype(int)
    result["lineage_n_cells"] = result.groupby(sample_key, observed=True)[
        "n_cells"
    ].transform("sum")
    if (result["lineage_n_cells"] == 0).any():
        raise ValueError("At least one sample has zero cells in the configured lineage states.")
    result["percentage"] = 100 * result["n_cells"] / result["lineage_n_cells"]
    result["state_id"] = result[state_key].astype(str)
    result["state"] = result["state_id"].map(state_labels)

    summary = (
        result.groupby(["state_id", condition_key], observed=True)["percentage"]
        .agg(["mean", "std", "count"])
        .reset_index()
    )
    means = result.pivot_table(
        index="state_id",
        columns=condition_key,
        values="percentage",
        aggfunc="mean",
        observed=True,
    )
    for label in [wt_label, ko_label]:
        if label not in means:
            raise ValueError(f"Condition '{label}' is absent from the composition table.")
    difference = (means[ko_label] - means[wt_label]).rename("KO_minus_WT_pp").reset_index()
    difference["state"] = difference["state_id"].map(state_labels)
    return result, difference

