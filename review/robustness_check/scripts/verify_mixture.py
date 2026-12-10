"""Rebuild the two figure scores before and after equalizing state composition.

Usage: python verify_mixture.py PATH_TO_REPOSITORY
Outputs per-mouse scores to stdout. Only the Python standard library is used.
"""
import csv
import sys
from math import log2
from pathlib import Path
from statistics import mean, stdev


def read_rows(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def reconstruct(lineage, directory):
    stem = f"{lineage}_figure12_repo_score_by_mouse"
    whole = read_rows(directory / f"{stem}.csv")
    cells = read_rows(directory / f"{stem}_state.csv")
    metadata = {"batch", "condition", "n_cells", "total_counts", "score", "adequately_sampled"}
    genes = [key for key in whole[0] if key not in metadata]
    assert len(genes) == 12
    states = sorted({row["state"] for row in cells})
    mice = [row["batch"] for row in whole]
    profiles = {(row["batch"], row["state"]): row for row in cells}
    totals = {m: sum(int(profiles[m, s]["n_cells"]) for s in states) for m in mice}
    mixture = {s: mean(int(profiles[m, s]["n_cells"]) / totals[m] for m in mice) for s in states}
    original = {g: [float(row[g]) for row in whole] for g in genes}
    centers = {g: mean(original[g]) for g in genes}
    scales = {g: stdev(original[g]) for g in genes}

    def score(mouse, use_common_mix):
        library = {}
        for state in states:
            row = profiles[mouse, state]
            weight = mixture[state] / int(row["n_cells"]) if use_common_mix else 1.0
            library[state] = weight * float(row["total_counts"])
        z = []
        for gene in genes:
            weighted_cpm = sum((2 ** float(profiles[mouse, s][gene]) - 1) * library[s] for s in states)
            expression = log2(1 + weighted_cpm / sum(library.values()))
            z.append((expression - centers[gene]) / scales[gene])
        return mean(z)

    for row in whole:
        mouse = row["batch"]
        before = score(mouse, False)
        assert abs(before - float(row["score"])) < 0.000002
        yield lineage, mouse, row["condition"], f"{before:.6f}", f"{score(mouse, True):.6f}"


if __name__ == "__main__":
    directory = Path(sys.argv[1]) / "review/robustness_check/tables"
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["lineage", "mouse", "condition", "observed_mixture", "common_mixture"])
    for lineage in ("excitatory", "interneuron"):
        writer.writerows(reconstruct(lineage, directory))
