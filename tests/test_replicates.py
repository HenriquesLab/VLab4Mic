import os

import numpy as np
import pytest
import tifffile

from vlab4mic import experiments

KWARGS = dict(
    structure="7R5K",
    probe_template="NPC_Nup96_Cterminal_direct",
    labelling_efficiency=0.5,
    multimodal=["Widefield"],
    number_of_particles=2,
)


def _emitters(result):
    return np.concatenate(list(result["field_emitters"].values()))


@pytest.mark.network
def test_replicates_are_independent_and_reproducible(tmp_path):
    results, experiment = experiments.run_replicates(
        n_replicates=3, random_seed=7, export_directory=str(tmp_path), **KWARGS
    )
    assert [r["replicate"] for r in results] == [0, 1, 2]
    # each realisation has its own labelling and placement
    assert not np.array_equal(_emitters(results[0]), _emitters(results[1]))
    assert "Widefield" in results[0]["images"]
    record = results[0]["positions"]["Widefield"]["ch0"]
    assert len(list(record.values())[0]["emitters"]) > 0
    files = os.listdir(experiment.replicates_directory)
    assert any("rep000" in f and f.endswith("_emitters.csv") for f in files)

    again, _ = experiments.run_replicates(n_replicates=3, random_seed=7, **KWARGS)
    for a, b in zip(results, again):
        np.testing.assert_array_equal(_emitters(a), _emitters(b))


@pytest.mark.network
def test_replicates_save_images_and_parameters(tmp_path):
    _, experiment = experiments.run_replicates(n_replicates=1, random_seed=7, **KWARGS)
    experiment.experiment_id = "exp"

    experiment.run_replicates(3, export_directory=str(tmp_path))
    out_dir = experiment.replicates_directory
    assert out_dir == os.path.join(str(tmp_path), "exp_replicates")
    files = os.listdir(out_dir)
    assert tifffile.imread(os.path.join(out_dir, "exp_Widefield_ch0.tiff")).shape[0] == 3
    assert any("rep000" in f and f.endswith("_emitters.csv") for f in files)
    assert any(f.endswith("_parameters.yml") for f in files)

    experiment.run_replicates(3, export_directory=str(tmp_path), stack_images=False)
    out_dir = experiment.replicates_directory
    assert out_dir == os.path.join(str(tmp_path), "exp_replicates_1")
    files = os.listdir(out_dir)
    assert "exp_Widefield_ch0.tiff" not in files
    for i in range(3):
        assert f"exp_Widefield_ch0_rep{i:03d}.tiff" in files

    experiment.run_replicates(1)
    assert experiment.replicates_directory is None
