"""Verify Figure 2 gene-ranking sensitivity using the saved neuronal checkpoints.

Run in the dn177 scdecipher environment, supplying the analysis directory that
contains drive_download/ and nm1_check/. No files are written by this script.
"""
import argparse
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from anndata.io import read_elem, sparse_dataset

LINEAGES = {
    "excitatory": ("exn_prog", ["0", "1", "2", "3"]),
    "interneuron": ("cin_prog", ["0", "1", "2"]),
}
EXCLUDED = ["Gm8797", "AC149090.1"]


def expression_for_candidates(checkpoint, selected_rows, genes, candidates):
    """Normalize by all retained genes before extracting the 50 candidates."""
    source = checkpoint["layers/decipher_imputed"]
    matrix = sparse_dataset(source) if isinstance(source, h5py.Group) else source
    indices = genes.get_indexer(candidates)
    if min(indices) < 0:
        raise ValueError("A figure candidate is absent from the checkpoint.")
    excluded = np.flatnonzero(genes.isin(EXCLUDED))
    chunks = []
    for start in range(0, len(selected_rows), 512):
        block = matrix[start:start + 512, :]
        rows = block[selected_rows[start:start + 512]]
        if rows.shape[0] == 0:
            continue
        totals = np.asarray(rows.sum(axis=1)).ravel()
        totals = totals - np.asarray(rows[:, excluded].sum(axis=1)).ravel()
        values = rows[:, indices]
        if hasattr(values, "toarray"):
            values = values.toarray()
        chunks.append(np.log1p(values * (10_000 / totals[:, None])))
    return np.concatenate(chunks)


def rank_intervals(bins, weights, values, condition):
    scores = np.zeros(values.shape[1])
    occupancies = []
    for interval in np.unique(bins[bins >= 0]):
        ko = values[(bins == interval) & (condition == "NM1 KO")]
        wt = values[(bins == interval) & (condition == "WT")]
        occupancies.append(min(len(ko), len(wt)))
        if occupancies[-1] == 0:
            raise ValueError(f"Empty genotype in bin {interval}")
        scores += weights[interval] * np.abs(ko.mean(axis=0) - wt.mean(axis=0))
    if not np.all(np.isfinite(scores)):
        raise ValueError("Nonfinite interval scores")
    return np.argsort(-scores)[:12], occupancies


def rank_and_report(label, bins, weights, values, condition, candidates):
    order, occupancies = rank_intervals(bins, weights, values, condition)
    print(f"{label}: {len(occupancies)} bins, minimum per genotype {min(occupancies)}, "
          f"overlap {sum(order < 12)}/12")
    print(", ".join(candidates[i] for i in order))
    return order


def compare(root, lineage, suffix, clusters):
    ranking = root / "nm1_check" / f"{lineage}_top50_deltaAUC_legacyTrue.csv"
    candidates = list(pd.read_csv(ranking)["gene"])
    path = root / "drive_download" / f"decipher_{suffix}.h5"
    with h5py.File(path, "r") as checkpoint:
        obs = read_elem(checkpoint["obs"])
        genes = read_elem(checkpoint["var"]).index.astype(str)
        keep = obs["decipher_clusters"].astype(str).isin(clusters).values
        condition = obs["condition"].astype(str).values[keep]
        times = obs["decipher_time"].to_numpy()[keep]
        values = expression_for_candidates(checkpoint, keep, genes, candidates)

    print(f"\n{lineage}")
    # The disputed ordinal construction breaks ties in input order.
    ordinal = pd.Series(times).rank(method="first").to_numpy() - 1
    ordinal_bins = (ordinal * 25 // len(times)).astype(int)
    counts = pd.crosstab(ordinal_bins, condition)
    print("Ordinal bins with an empty genotype:", counts[(counts == 0).any(axis=1)].index.tolist())

    # Match the original convention exactly for the positive control: xmin is
    # included, internal bins are left closed, and exactly xmax is excluded.
    edges = np.linspace(times.min(), times.max(), 26)
    bins = np.digitize(times, edges) - 1
    bins[bins == 25] = -1
    control = rank_and_report("Published equal-width", bins, np.ones(25),
                              values, condition, candidates)
    if not np.array_equal(control, np.arange(12)):
        raise ValueError("Original 12-gene ranking did not reproduce.")

    # qcut includes xmin, uses right-closed intervals, and keeps ties together.
    # Duplicate cutpoints collapse. Equal-bin and time-width weights answer
    # distinct questions when those surviving intervals have unequal lengths.
    bins, edges = pd.qcut(times, 25, duplicates="drop", retbins=True, labels=False)
    rank_and_report("Tie-safe quantiles, equal weights", bins, np.ones(len(edges) - 1),
                    values, condition, candidates)
    rank_and_report("Tie-safe quantiles, time-width weights", bins, np.diff(edges),
                    values, condition, candidates)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="Parent of drive_download/ and nm1_check/")
    args = parser.parse_args()
    for lineage, (suffix, clusters) in LINEAGES.items():
        compare(args.root, lineage, suffix, clusters)
