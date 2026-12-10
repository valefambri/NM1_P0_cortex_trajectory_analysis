#!/usr/bin/env python3
"""Fit and cluster one DECIPHER lineage, then write an immutable checkpoint."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import scanpy as sc

from nm1_trajectory.config import get_lineage, load_config, resolve_project_path
from nm1_trajectory.decipher_pipeline import (
    cluster_decipher,
    fit_decipher,
    marker_table,
    save_checkpoint,
)
from nm1_trajectory.io import (
    checkpoint_path,
    remove_stale_reductions,
    subset_lineage,
    validate_input_adata,
)
from nm1_trajectory.reproducibility import write_session_info


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lineage", required=True, choices=["astrocyte", "excitatory", "interneuron"])
    parser.add_argument("--config", default="config/manuscript.yaml")
    parser.add_argument("--input", help="Override project.input_h5ad")
    parser.add_argument(
        "--device",
        choices=["default", "auto", "cpu", "cuda"],
        help="Override the lineage-specific device used in the source notebook.",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Replace an existing checkpoint. Omit this for the safe default.",
    )
    parser.add_argument(
        "--no-device-patch",
        action="store_true",
        help="Disable the scdecipher 0.1.2 GPU compatibility patch.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    config = load_config(args.config)
    project = config["project"]
    lineage = get_lineage(config, args.lineage)
    seeds = config["seeds"]
    input_path = Path(args.input).resolve() if args.input else resolve_project_path(
        config, project["input_h5ad"]
    )
    output_path = checkpoint_path(config, lineage)
    if output_path.exists() and not args.overwrite:
        raise FileExistsError(
            f"Checkpoint already exists: {output_path}. Use --overwrite only after preserving it."
        )

    adata = sc.read_h5ad(input_path)
    validate_input_adata(adata, project)
    adata = subset_lineage(adata, project, lineage)
    remove_stale_reductions(adata)
    sc.pp.filter_genes(adata, min_cells=config["analysis"]["min_gene_cells"])

    fit_decipher(
        adata,
        seed=seeds["decipher"],
        device=args.device or lineage["training_device"],
        apply_device_patch=not args.no_device_patch,
    )
    cluster_decipher(
        adata,
        resolution=float(lineage["leiden_resolution"]),
        random_state=seeds["leiden"],
    )
    save_checkpoint(adata, output_path)

    output_dir = resolve_project_path(config, project["output_dir"]) / args.lineage / "fit"
    output_dir.mkdir(parents=True, exist_ok=True)
    marker_table(
        adata,
        group_key="decipher_clusters",
        layer=project["marker_layer"],
    ).to_csv(output_dir / "cluster_markers.csv", index=False)
    marker_dict = {
        label: [gene for gene in genes if gene in adata.var_names]
        for label, genes in lineage.get("annotation_markers", {}).items()
    }
    marker_dict = {label: genes for label, genes in marker_dict.items() if genes}
    if marker_dict:
        dotplot = sc.pl.dotplot(
            adata,
            var_names=marker_dict,
            groupby="decipher_clusters",
            layer=project["marker_layer"],
            standard_scale="var",
            show=False,
            return_fig=True,
        )
        dotplot.savefig(output_dir / "configured_annotation_markers.svg")
        plt.close("all")
    (
        adata.obs.groupby(
            [project["sample_key"], project["condition_key"], "decipher_clusters"],
            observed=True,
        )
        .size()
        .rename("n_cells")
        .reset_index()
        .to_csv(output_dir / "cluster_counts_by_mouse.csv", index=False)
    )
    write_session_info(output_dir / "session_info.json")
    print(f"Saved full-feature checkpoint: {output_path}")
    print(f"Inspect markers before accepting the configured state map: {output_dir}")


if __name__ == "__main__":
    main()

