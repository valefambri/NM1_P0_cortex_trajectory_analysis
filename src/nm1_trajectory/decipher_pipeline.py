"""DECIPHER fitting, clustering and trajectory utilities."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np

from .io import assert_decipher_feature_match


def patch_scdecipher_012_device_transfer() -> None:
    """Apply the device-transfer fix used for the manuscript GPU fits.

    ``scdecipher==0.1.2`` may construct the tensor on CPU when the fitted model
    is on a GPU. This is the same compatibility patch used in the source
    notebook. It touches a private API and should be removed if a future
    scdecipher release fixes the issue.
    """
    import torch
    from decipher.tools._decipher.decipher import Decipher

    def _compute_v_z_numpy_fixed(self: Any, x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        device = next(self.parameters()).device
        tensor = torch.as_tensor(x, dtype=torch.float32, device=device)
        tensor = torch.log1p(tensor)
        with torch.no_grad():
            z_loc, _ = self.encoder_x_to_z(tensor)
            zx = torch.cat([z_loc, tensor], dim=-1)
            v_loc, _ = self.encoder_zx_to_v(zx)
        return v_loc.detach().cpu().numpy(), z_loc.detach().cpu().numpy()

    Decipher.compute_v_z_numpy = _compute_v_z_numpy_fixed


def fit_decipher(
    adata: Any,
    *,
    seed: int = 0,
    device: str = "default",
    apply_device_patch: bool = True,
) -> Any:
    """Fit DECIPHER to raw counts stored in ``adata.X``."""
    import decipher as dc
    import torch

    if device == "auto":
        device = "cuda" if torch.cuda.is_available() else "cpu"
    if device == "cuda" and apply_device_patch:
        patch_scdecipher_012_device_transfer()

    decipher_config = dc.tl.DecipherConfig()
    if not hasattr(decipher_config, "seed"):
        raise AttributeError("This scdecipher build does not expose DecipherConfig.seed.")
    decipher_config.seed = seed
    kwargs: dict[str, Any] = {
        "plot_every_k_epochs": -2,
        "plot_kwargs": {"color": "batch", "palette": None},
    }
    if device != "default":
        kwargs["device"] = device

    dc.tl.decipher_train(adata, decipher_config, **kwargs)
    return adata


def cluster_decipher(adata: Any, *, resolution: float, random_state: int = 0) -> Any:
    """Cluster a fitted DECIPHER latent space using the manuscript helper."""
    import decipher as dc
    # Preserve the exact DECIPHER call used in the source notebook. In the
    # pinned Scanpy version its Leiden default is random_state=0.
    dc.tl.cell_clusters(adata, leiden_resolution=resolution)
    return adata


def marker_table(
    adata: Any,
    *,
    group_key: str = "decipher_clusters",
    layer: str = "l1p",
) -> Any:
    """Calculate a complete Wilcoxon marker table for cluster annotation."""
    import scanpy as sc

    sc.tl.rank_genes_groups(adata, groupby=group_key, method="wilcoxon", layer=layer)
    frames = []
    for group in adata.obs[group_key].cat.categories:
        table = sc.get.rank_genes_groups_df(adata, group=group)
        table.insert(0, "cluster", str(group))
        frames.append(table)
    import pandas as pd

    return pd.concat(frames, ignore_index=True)


def validate_state_map(adata: Any, clusters: list[str], cluster_key: str) -> None:
    """Confirm that every configured state exists in the checkpoint."""
    observed = set(adata.obs[cluster_key].astype(str))
    missing = set(map(str, clusters)) - observed
    if missing:
        raise ValueError(
            f"Configured clusters {sorted(missing)} are absent. Inspect marker genes and update "
            "the state map before running trajectories."
        )


def run_trajectory(
    adata: Any,
    *,
    clusters: list[str],
    trajectory_name: str,
    cluster_key: str = "decipher_clusters",
) -> Any:
    """Subset cells only, calculate pseudotime and impute expression."""
    import decipher as dc

    assert_decipher_feature_match(adata)
    clusters = [str(value) for value in clusters]
    validate_state_map(adata, clusters, cluster_key)

    branch = adata[adata.obs[cluster_key].astype(str).isin(clusters)].copy()
    # This assertion is intentionally repeated after cell-only subsetting.
    assert_decipher_feature_match(branch)

    trajectory = dc.tl.TConfig(trajectory_name, cluster_ids_list=clusters)
    dc.tl.trajectories(branch, trajectory)
    dc.tl.decipher_time(branch)
    time_key = f"decipher_time_{trajectory_name}"
    branch.obs[time_key] = branch.obs["decipher_time"].to_numpy(copy=True)
    dc.tl.decipher_gene_imputation(branch)
    dc.tl.gene_patterns(branch)
    return branch


def save_checkpoint(adata: Any, path: str | Path) -> None:
    """Write a full-feature checkpoint without mutating it downstream."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    assert_decipher_feature_match(adata)
    adata.write_h5ad(path)

