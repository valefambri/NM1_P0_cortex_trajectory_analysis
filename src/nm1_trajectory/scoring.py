"""Observed-count, biological-replicate module-score analysis."""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd


def observed_pseudobulk_score(
    adata: Any,
    *,
    genes: list[str],
    sample_key: str,
    condition_key: str,
    counts_layer: str = "counts",
    state_key: str | None = None,
    min_cells: int = 50,
) -> pd.DataFrame:
    """Score a gene set from observed counts aggregated by biological replicate.

    Counts are summed by mouse (and optionally state), converted to
    ``log2(CPM + 1)``, standardized per gene across eligible pseudobulk profiles,
    and averaged across genes. Profiles with fewer than ``min_cells`` receive a
    missing score but remain in the output so the exclusion is traceable.
    """
    missing = [gene for gene in genes if gene not in adata.var_names]
    if missing:
        raise KeyError(f"Requested genes are absent: {missing}")
    if counts_layer not in adata.layers:
        raise KeyError(f"Counts layer '{counts_layer}' is absent.")

    group_keys = [sample_key, condition_key]
    if state_key is not None:
        group_keys.append(state_key)

    obs = adata.obs[group_keys].copy()
    if state_key is not None:
        obs[state_key] = obs[state_key].astype(str)
    matrix = adata.layers[counts_layer]
    gene_indices = adata.var_names.get_indexer(genes)

    rows: list[dict[str, Any]] = []
    for group, positions in obs.groupby(group_keys, observed=True, sort=False).indices.items():
        group = group if isinstance(group, tuple) else (group,)
        positions = np.asarray(positions)
        group_matrix = matrix[positions, :]
        total_counts = float(group_matrix.sum())
        if total_counts <= 0:
            raise ValueError(f"Pseudobulk group {group} has zero total counts.")
        gene_counts = np.asarray(group_matrix[:, gene_indices].sum(axis=0)).ravel()
        log_cpm = np.log2((gene_counts / total_counts) * 1e6 + 1)
        row = dict(zip(group_keys, group, strict=True))
        row.update({"n_cells": len(positions), "total_counts": total_counts})
        row.update(dict(zip(genes, log_cpm, strict=True)))
        rows.append(row)

    pseudobulk = pd.DataFrame(rows)
    pseudobulk["score"] = np.nan
    adequate = pseudobulk["n_cells"] >= min_cells
    expression = pseudobulk.loc[adequate, genes]
    if expression.shape[0] < 2:
        raise ValueError("Fewer than two adequately sampled pseudobulk profiles remain.")
    standard_deviation = expression.std(axis=0, ddof=1).replace(0, np.nan)
    standardized = (expression - expression.mean(axis=0)) / standard_deviation
    pseudobulk.loc[adequate, "score"] = standardized.mean(axis=1, skipna=True)
    pseudobulk["adequately_sampled"] = adequate
    return pseudobulk

