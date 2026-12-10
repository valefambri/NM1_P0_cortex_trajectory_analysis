"""AnnData validation and safe lineage subsetting."""

from __future__ import annotations

from pathlib import Path
from typing import Any


def validate_input_adata(adata: Any, project: dict[str, Any]) -> None:
    """Validate the metadata and layers required by the workflow."""
    required_obs = [project["celltype_key"], project["sample_key"], project["condition_key"]]
    missing_obs = [key for key in required_obs if key not in adata.obs]
    if missing_obs:
        raise KeyError(f"Required .obs fields are missing: {missing_obs}")

    required_layers = [project["counts_layer"], project["marker_layer"]]
    missing_layers = [key for key in required_layers if key not in adata.layers]
    if missing_layers:
        raise KeyError(f"Required expression layers are missing: {missing_layers}")

    conditions = set(adata.obs[project["condition_key"]].astype(str))
    expected = {project["wt_label"], project["ko_label"]}
    if not expected.issubset(conditions):
        raise ValueError(f"Expected conditions {sorted(expected)}, observed {sorted(conditions)}")


def subset_lineage(adata: Any, project: dict[str, Any], lineage: dict[str, Any]) -> Any:
    """Subset a lineage and restore raw counts to ``.X`` before DECIPHER fitting."""
    celltype_key = project["celltype_key"]
    include = set(lineage["include_celltypes"])
    observed = set(adata.obs[celltype_key].astype(str))
    missing = include - observed
    if missing:
        raise ValueError(f"Configured cell types not found: {sorted(missing)}")

    subset = adata[adata.obs[celltype_key].astype(str).isin(include)].copy()
    subset.X = subset.layers[project["counts_layer"]].copy()
    return subset


def remove_stale_reductions(adata: Any) -> None:
    """Remove reductions inherited from the whole-dataset annotation object."""
    for key in ["distances", "connectivities"]:
        adata.obsp.pop(key, None)
    for key in ["X_pca", "X_pca_harmony", "X_umap"]:
        adata.obsm.pop(key, None)
    adata.varm.pop("PCs", None)

    stale_obs = [column for column in adata.obs if str(column).startswith("leiden_res_")]
    if stale_obs:
        adata.obs.drop(columns=stale_obs, inplace=True)


def assert_decipher_feature_match(adata: Any) -> None:
    """Fail early when a trained DECIPHER model and AnnData genes disagree."""
    metadata = adata.uns.get("decipher")
    if not metadata:
        return
    expected = metadata.get("config", {}).get("dim_genes")
    if expected is not None and int(expected) != int(adata.n_vars):
        raise RuntimeError(
            "DECIPHER feature mismatch: the trained model expects "
            f"{expected} genes but the AnnData object contains {adata.n_vars}. "
            "Reload the full-feature checkpoint; remove genes only after imputation."
        )


def checkpoint_path(config: dict[str, Any], lineage: dict[str, Any]) -> Path:
    """Return the configured checkpoint path."""
    root = Path(config["_repo_root"])
    return root / config["project"]["checkpoint_dir"] / lineage["checkpoint"]

