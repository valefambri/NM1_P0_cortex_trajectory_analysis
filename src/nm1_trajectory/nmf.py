"""NMF fitting, module ranking and pseudotime delta-AUC analysis."""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.decomposition import NMF


def _dense_float32(matrix: Any) -> np.ndarray:
    array = matrix.toarray() if sparse.issparse(matrix) else np.asarray(matrix)
    return np.asarray(array, dtype=np.float32)


def prepare_nmf(
    adata: Any,
    *,
    layer: str = "decipher_imputed",
    target_sum: float = 1e4,
    n_top_genes: int = 2000,
    min_fraction_nonzero: float | None = None,
    exclude_genes: list[str] | None = None,
) -> Any:
    """Normalize DECIPHER-imputed values, log transform and retain HVGs."""
    import scanpy as sc

    if layer not in adata.layers:
        raise KeyError(f"Required layer '{layer}' is absent.")
    result = adata.copy()
    # This is a downstream copy made only after DECIPHER imputation. Excluding
    # genotype-marker genes here reproduces the source analysis while leaving
    # the trained full-feature checkpoint untouched.
    if exclude_genes:
        excluded = set(exclude_genes)
        result = result[:, ~result.var_names.isin(excluded)].copy()
    result.X = result.layers[layer].copy()
    sc.pp.normalize_total(result, target_sum=target_sum)
    sc.pp.log1p(result)
    sc.pp.highly_variable_genes(result, n_top_genes=n_top_genes, subset=True)

    if min_fraction_nonzero is not None:
        matrix = result.X
        if sparse.issparse(matrix):
            fraction = np.asarray((matrix > 0).mean(axis=0)).ravel()
        else:
            fraction = (np.asarray(matrix) > 0).mean(axis=0)
        result = result[:, fraction >= float(min_fraction_nonzero)].copy()

    return result


def run_nmf(
    adata: Any,
    *,
    n_components: int,
    layer: str = "decipher_imputed",
    target_sum: float = 1e4,
    n_top_genes: int = 2000,
    min_fraction_nonzero: float | None = None,
    exclude_genes: list[str] | None = None,
    init: str = "nndsvd",
    random_state: int = 42,
    max_iter: int = 500,
) -> tuple[Any, NMF]:
    """Fit NMF and store cell activities and gene loadings in AnnData."""
    result = prepare_nmf(
        adata,
        layer=layer,
        target_sum=target_sum,
        n_top_genes=n_top_genes,
        min_fraction_nonzero=min_fraction_nonzero,
        exclude_genes=exclude_genes,
    )
    matrix = _dense_float32(result.X)
    model = NMF(
        n_components=n_components,
        init=init,
        random_state=random_state,
        max_iter=max_iter,
        alpha_W=0.0,
        alpha_H=0.0,
        l1_ratio=0.0,
    )
    activities = model.fit_transform(matrix)
    loadings = model.components_
    module_columns = [f"Module_{index}" for index in range(n_components)]
    result.obs[module_columns] = activities
    result.varm["nmf_H"] = loadings.T
    result.uns["nmf_params"] = {
        "n_components": n_components,
        "layer": layer,
        "target_sum": target_sum,
        "n_top_genes": n_top_genes,
        "min_fraction_nonzero": min_fraction_nonzero,
        "exclude_genes": exclude_genes or [],
        "init": init,
        "random_state": random_state,
        "max_iter": max_iter,
        "n_iter": int(model.n_iter_),
        "reconstruction_error": float(model.reconstruction_err_),
    }
    return result, model


def module_loadings(adata_nmf: Any, top_n: int | None = None) -> pd.DataFrame:
    """Return one row per module-gene loading."""
    loadings = np.asarray(adata_nmf.varm["nmf_H"])
    genes = np.asarray(adata_nmf.var_names)
    frames = []
    for module in range(loadings.shape[1]):
        order = np.argsort(loadings[:, module])[::-1]
        if top_n is not None:
            order = order[:top_n]
        frames.append(
            pd.DataFrame(
                {
                    "module": f"Module_{module}",
                    "module_index": module,
                    "gene": genes[order],
                    "nmf_weight": loadings[order, module],
                    "loading_rank": np.arange(1, len(order) + 1),
                }
            )
        )
    return pd.concat(frames, ignore_index=True)


def module_condition_difference(
    adata_nmf: Any,
    *,
    condition_key: str,
    wt_label: str,
    ko_label: str,
) -> pd.DataFrame:
    """Rank modules by the absolute difference in mean cell-level activity."""
    columns = [column for column in adata_nmf.obs if str(column).startswith("Module_")]
    rows = []
    condition = adata_nmf.obs[condition_key].astype(str)
    for column in columns:
        mean_wt = float(adata_nmf.obs.loc[condition == wt_label, column].mean())
        mean_ko = float(adata_nmf.obs.loc[condition == ko_label, column].mean())
        difference = mean_ko - mean_wt
        rows.append((column, mean_wt, mean_ko, difference, abs(difference)))
    return pd.DataFrame(
        rows,
        columns=["module", "mean_WT", "mean_KO", "KO_minus_WT", "absolute_difference"],
    ).sort_values("absolute_difference", ascending=False, ignore_index=True)


def score_gene_delta_auc(
    expression: np.ndarray,
    pseudotime: np.ndarray,
    condition: np.ndarray,
    *,
    bins: int = 25,
    wt_label: str = "WT",
    ko_label: str = "NM1 KO",
    legacy_binning: bool = True,
) -> float:
    """Area under the absolute mean-expression difference across pseudotime."""
    expression = np.asarray(expression, dtype=float)
    pseudotime = np.asarray(pseudotime, dtype=float)
    condition = np.asarray(condition).astype(str)
    keep = np.isfinite(expression) & np.isfinite(pseudotime)
    expression, pseudotime, condition = expression[keep], pseudotime[keep], condition[keep]
    if expression.size == 0 or pseudotime.max() == pseudotime.min():
        return float("nan")

    edges = np.linspace(pseudotime.min(), pseudotime.max(), bins + 1)
    bin_id = np.digitize(pseudotime, edges, right=False) - 1
    if not legacy_binning:
        bin_id = np.clip(bin_id, 0, bins - 1)
    difference = np.full(bins, np.nan)
    for index in range(bins):
        wt = (bin_id == index) & (condition == wt_label)
        ko = (bin_id == index) & (condition == ko_label)
        if wt.any() and ko.any():
            difference[index] = expression[ko].mean() - expression[wt].mean()
    width = (pseudotime.max() - pseudotime.min()) / bins
    return float(np.nansum(np.abs(difference)) * width)


def rank_module_genes_by_delta_auc(
    adata_nmf: Any,
    *,
    module_index: int,
    time_key: str,
    condition_key: str,
    top_loaded: int = 50,
    bins: int = 25,
    wt_label: str = "WT",
    ko_label: str = "NM1 KO",
    legacy_binning: bool = True,
) -> pd.DataFrame:
    """Rank a module's top-loaded genes by genotype divergence across pseudotime."""
    loadings = np.asarray(adata_nmf.varm["nmf_H"])[:, module_index]
    order = np.argsort(loadings)[::-1][:top_loaded]
    matrix = adata_nmf.X[:, order]
    matrix = matrix.toarray() if sparse.issparse(matrix) else np.asarray(matrix)
    pseudotime = np.asarray(adata_nmf.obs[time_key], dtype=float)
    condition = adata_nmf.obs[condition_key].astype(str).to_numpy()
    rows = []
    for column_index, gene_index in enumerate(order):
        rows.append(
            {
                "gene": str(adata_nmf.var_names[gene_index]),
                "auc_abs_diff": score_gene_delta_auc(
                    matrix[:, column_index],
                    pseudotime,
                    condition,
                    bins=bins,
                    wt_label=wt_label,
                    ko_label=ko_label,
                    legacy_binning=legacy_binning,
                ),
                "nmf_weight": float(loadings[gene_index]),
                "loading_rank": column_index + 1,
            }
        )
    return pd.DataFrame(rows).sort_values(
        ["auc_abs_diff", "nmf_weight"], ascending=[False, False], ignore_index=True
    )

