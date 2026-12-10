from pathlib import Path

from nm1_trajectory.config import get_lineage, load_config


def test_manuscript_configuration_has_all_lineages():
    path = Path(__file__).parents[1] / "config" / "manuscript.yaml"
    config = load_config(path)
    assert set(config["lineages"]) == {"astrocyte", "excitatory", "interneuron"}
    assert get_lineage(config, "excitatory")["trajectories"]["selected_path"][
        "selected_module"
    ] == 6

