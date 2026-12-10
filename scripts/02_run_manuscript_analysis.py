#!/usr/bin/env python3
"""Run the configured manuscript analyses from a full DECIPHER checkpoint."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import decipher as dc
import matplotlib.pyplot as plt
import scanpy as sc

from nm1_trajectory.composition import state_fractions_by_sample
from nm1_trajectory.config import get_lineage, load_config, resolve_project_path
from nm1_trajectory.decipher_pipeline import run_trajectory
from nm1_trajectory.io import assert_decipher_feature_match, checkpoint_path
from nm1_trajectory.nmf import (
    module_condition_difference,
    module_loadings,
    rank_module_genes_by_delta_auc,
    run_nmf,
)
from nm1_trajectory.plotting import (
    module_weight_difference_table,
    plot_all_module_activities,
    plot_module_weights_and_difference,
    plot_observed_scores,
    plot_state_composition,
    save_figure,
)
from nm1_trajectory.reproducibility import write_session_info
from nm1_trajectory.scoring import observed_pseudobulk_score


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lineage", required=True, choices=["astrocyte", "excitatory", "interneuron"])
    parser.add_argument("--config", default="config/manuscript.yaml")
    parser.add_argument("--checkpoint", help="Override the configured checkpoint path")
    return parser.parse_args()


def write_lines(path: Path, values: list[str]) -> None:
    path.write_text("\n".join(values) + "\n", encoding="utf-8")


def main() -> None:
    args = parse_args()
    config = load_config(args.config)
    project = config["project"]
    analysis = config["analysis"]
    lineage = get_lineage(config, args.lineage)
    seeds = config["seeds"]
    source_path = Path(args.checkpoint).resolve() if args.checkpoint else checkpoint_path(config, lineage)
    adata = sc.read_h5ad(source_path)
    assert_decipher_feature_match(adata)

    output_root = resolve_project_path(config, project["output_dir"]) / args.lineage
    output_root.mkdir(parents=True, exist_ok=True)

    states = [str(value) for value in lineage["composition_states"]]
    state_labels = {str(key): str(value) for key, value in lineage["state_labels"].items()}
    lineage_cells = adata[adata.obs["decipher_clusters"].astype(str).isin(states)].copy()
    composition, difference = state_fractions_by_sample(
        lineage_cells,
        states=states,
        state_labels=state_labels,
        sample_key=project["sample_key"],
        condition_key=project["condition_key"],
        wt_label=project["wt_label"],
        ko_label=project["ko_label"],
    )
    composition.to_csv(output_root / "state_composition_by_mouse.csv", index=False)
    difference.to_csv(output_root / "state_composition_KO_minus_WT.csv", index=False)
    composition_order = [state_labels[state] for state in states]
    figure = plot_state_composition(
        composition,
        difference,
        state_order=composition_order,
        condition_key=project["condition_key"],
        wt_label=project["wt_label"],
        ko_label=project["ko_label"],
        title=f"{args.lineage.capitalize()}-lineage state composition",
    )
    save_figure(figure, output_root / "state_composition.svg")

    manifest: dict[str, object] = {
        "lineage": args.lineage,
        "checkpoint": str(source_path),
        "checkpoint_shape": [int(adata.n_obs), int(adata.n_vars)],
        "trajectories": {},
    }

    for branch_name, branch_config in lineage["trajectories"].items():
        branch_dir = output_root / branch_name
        branch_dir.mkdir(parents=True, exist_ok=True)
        clusters = [str(value) for value in branch_config["clusters"]]
        trajectory_name = str(branch_config["trajectory_name"])
        time_key = f"decipher_time_{trajectory_name}"

        branch = run_trajectory(
            adata,
            clusters=clusters,
            trajectory_name=trajectory_name,
        )
        dc.pl.trajectories(
            branch,
            trajectory_names=trajectory_name,
            color="decipher_clusters",
        )
        plt.savefig(branch_dir / "decipher_trajectory.svg", dpi=300, bbox_inches="tight")
        plt.close("all")
        sc.pl.embedding(
            branch,
            basis="decipher_v",
            color=["decipher_clusters", time_key],
            frameon=False,
            cmap="magma",
            show=False,
        )
        plt.savefig(branch_dir / "decipher_pseudotime.svg", dpi=300, bbox_inches="tight")
        plt.close("all")
        nmf_adata, nmf_model = run_nmf(
            branch,
            n_components=int(branch_config["n_components"]),
            target_sum=float(analysis["target_sum"]),
            n_top_genes=int(analysis["nmf_hvgs"]),
            min_fraction_nonzero=branch_config["min_fraction_nonzero_after_imputation"],
            exclude_genes=list(branch_config.get("exclude_genes", [])),
            init=str(analysis["nmf_init"]),
            random_state=int(seeds["nmf"]),
            max_iter=int(analysis["nmf_max_iter"]),
        )

        loadings = module_loadings(nmf_adata)
        loadings.to_csv(branch_dir / "nmf_all_module_loadings.csv", index=False)
        module_differences = module_condition_difference(
            nmf_adata,
            condition_key=project["condition_key"],
            wt_label=project["wt_label"],
            ko_label=project["ko_label"],
            legacy_binning=bool(analysis["legacy_auc_binning"]),
        )
        module_differences.to_csv(branch_dir / "nmf_module_condition_differences.csv", index=False)

        selected_module = int(branch_config["selected_module"])
        ranking = rank_module_genes_by_delta_auc(
            nmf_adata,
            module_index=selected_module,
            time_key=time_key,
            condition_key=project["condition_key"],
            top_loaded=int(analysis["module_top_loaded"]),
            bins=int(analysis["auc_bins"]),
            wt_label=project["wt_label"],
            ko_label=project["ko_label"],
        )
        ranking.to_csv(branch_dir / "selected_module_top50_delta_auc.csv", index=False)
        top_30 = ranking.head(int(analysis["go_top_genes"]))
        top_12 = ranking.head(int(analysis["figure_top_genes"]))
        top_30.to_csv(branch_dir / "top30_genes.csv", index=False)
        top_12.to_csv(branch_dir / "top12_genes.csv", index=False)
        write_lines(branch_dir / "background_genes.txt", list(map(str, nmf_adata.var_names)))

        activity_figure, activity_source = plot_all_module_activities(
            nmf_adata,
            time_key=time_key,
            condition_key=project["condition_key"],
            bins=int(analysis["curve_bins"]),
        )
        activity_source.to_csv(branch_dir / "module_activity_pseudotime_source.csv", index=False)
        save_figure(activity_figure, branch_dir / "module_activity_pseudotime.svg")

        weight_table = module_weight_difference_table(
            nmf_adata,
            genes=top_12["gene"].tolist(),
            module_index=selected_module,
            time_key=time_key,
            condition_key=project["condition_key"],
            wt_label=project["wt_label"],
            ko_label=project["ko_label"],
            bins=int(analysis["curve_bins"]),
        )
        weight_table.to_csv(branch_dir / "top12_weights_and_expression_difference.csv", index=False)
        weight_figure = plot_module_weights_and_difference(
            weight_table,
            title=f"Module {selected_module} – top 12 genes",
        )
        save_figure(weight_figure, branch_dir / "top12_weights_and_expression_difference.svg")

        selected_genes = top_12["gene"].tolist()
        lineage_scores = observed_pseudobulk_score(
            branch,
            genes=selected_genes,
            sample_key=project["sample_key"],
            condition_key=project["condition_key"],
            counts_layer=project["counts_layer"],
            min_cells=int(analysis["min_cells_per_score"]),
        )
        state_scores = observed_pseudobulk_score(
            branch,
            genes=selected_genes,
            sample_key=project["sample_key"],
            condition_key=project["condition_key"],
            counts_layer=project["counts_layer"],
            state_key="decipher_clusters",
            min_cells=int(analysis["min_cells_per_score"]),
        )
        state_scores["state"] = state_scores["decipher_clusters"].astype(str).map(state_labels)
        lineage_scores.to_csv(branch_dir / "top12_observed_score_by_mouse.csv", index=False)
        state_scores.to_csv(branch_dir / "top12_observed_score_by_mouse_and_state.csv", index=False)
        observed_figure = plot_observed_scores(
            lineage_scores,
            state_scores,
            condition_key=project["condition_key"],
            state_order=[state_labels[state] for state in clusters],
            title=args.lineage,
            wt_label=project["wt_label"],
            ko_label=project["ko_label"],
        )
        save_figure(observed_figure, branch_dir / "top12_observed_scores.svg")

        manifest["trajectories"][branch_name] = {
            "clusters": clusters,
            "trajectory_name": trajectory_name,
            "branch_shape_before_nmf": [int(branch.n_obs), int(branch.n_vars)],
            "nmf_shape": [int(nmf_adata.n_obs), int(nmf_adata.n_vars)],
            "selected_module": selected_module,
            "nmf_iterations": int(nmf_model.n_iter_),
            "nmf_reconstruction_error": float(nmf_model.reconstruction_err_),
            "top12_genes": selected_genes,
        }

    (output_root / "analysis_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    write_session_info(output_root / "session_info.json")
    print(f"Completed manuscript analyses: {output_root}")


if __name__ == "__main__":
    main()

