from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import sparse

from nm1_trajectory.composition import state_fractions_by_sample
from nm1_trajectory.nmf import score_gene_delta_auc
from nm1_trajectory.scoring import observed_pseudobulk_score


class MinimalAnnData:
    def __init__(self, obs, counts, genes):
        self.obs = obs
        self.layers = {"counts": sparse.csr_matrix(counts)}
        self.var_names = pd.Index(genes)


def test_delta_auc_matches_source_notebook_binning():
    pseudotime = np.array([0.0, 0.0, 1.0, 1.0])
    condition = np.array(["WT", "NM1 KO", "WT", "NM1 KO"])
    expression = np.array([0.0, 1.0, 0.0, 3.0])
    score = score_gene_delta_auc(
        expression,
        pseudotime,
        condition,
        bins=2,
        wt_label="WT",
        ko_label="NM1 KO",
    )
    # The source notebook used np.digitize without clipping, so the observations
    # at the exact maximum pseudotime are outside the final bin.
    assert np.isclose(score, 0.5)


def test_state_fractions_are_calculated_within_each_mouse():
    obs = pd.DataFrame(
        {
            "mouse": ["w1"] * 4 + ["k1"] * 4,
            "condition": ["WT"] * 4 + ["NM1 KO"] * 4,
            "state": ["0", "0", "0", "1", "0", "1", "1", "1"],
        }
    )
    adata = MinimalAnnData(obs, np.ones((8, 2)), ["A", "B"])
    result, difference = state_fractions_by_sample(
        adata,
        states=["0", "1"],
        state_labels={"0": "early", "1": "late"},
        sample_key="mouse",
        condition_key="condition",
        state_key="state",
    )
    assert np.allclose(result.groupby("mouse")["percentage"].sum(), 100)
    late = difference.loc[difference["state"] == "late", "KO_minus_WT_pp"].item()
    assert np.isclose(late, 50.0)


def test_observed_score_retains_cell_counts_and_exclusions():
    obs = pd.DataFrame(
        {
            "mouse": ["w1", "w1", "k1", "k1", "k1"],
            "condition": ["WT", "WT", "NM1 KO", "NM1 KO", "NM1 KO"],
            "state": ["0", "0", "0", "0", "1"],
        }
    )
    counts = np.array(
        [
            [10, 1, 4],
            [8, 2, 5],
            [2, 9, 4],
            [1, 10, 5],
            [2, 8, 4],
        ]
    )
    adata = MinimalAnnData(obs, counts, ["A", "B", "C"])
    result = observed_pseudobulk_score(
        adata,
        genes=["A", "B"],
        sample_key="mouse",
        condition_key="condition",
        state_key=None,
        min_cells=2,
    )
    assert set(result["n_cells"]) == {2, 3}
    assert result["adequately_sampled"].all()
    assert result["score"].notna().all()

