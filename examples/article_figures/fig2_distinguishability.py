"""Fig. 2 (and the data of Extended Data Fig. 1): can domed and flat clathrin lattices be told apart by their aspect ratio and brightness?

Each lattice is simulated with run_parameter_sweep. Every repetition is an
independent realisation: one particle with its own random labelling,
structural integrity, orientation, position and noise. The features of
every image are computed by the sweep (feature_metrics) and collected, for
both lattices, in one feature table with one row per image. The table is
scored per condition with distinguishability_from_features: standardised
features, logistic regression under stratified 5-fold cross-validation,
out-of-fold ROC AUC with a 95% bootstrap interval (1,000 resamples), a null
control (two random halves of the domes, expected 0.5) and a permutation
p-value (N_PERMUTATIONS permutations).

Sample: the dome and flat lattice models (Zenodo record 20719843), one
lattice per realisation in a FOV_NM x FOV_NM x 100 nm field, labelled with
the Antibody template against the heavy chain sequence ATETQ (degree of
labelling 4, template distance to epitope of 1 nm unless swept), imaged by
widefield, confocal, Airyscan, STED and SMLM at the defaults of Supp. Table
S4 unless swept. N_REALISATIONS realisations per lattice and condition.

Features: aspect ratio and brightness. The aspect ratio is the ratio of
the principal axes of the particle image (smoothed, background subtracted,
thresholded): it measures elongation and is blind to size, orientation and
brightness. Brightness is the total intensity above background: it follows
the number of labelled sites. Each image is first brought to a common field
of view. Each feature is also scored alone (aspect_ratio_auc,
brightness_auc), to show what each contributes.

Geometry: clathrin pits and plaques lie flat on the coverslip at the
ventral surface of cultured cells, so the lattices are placed flat with a
random tilt up to MAX_TILT_DEG and a random in-plane rotation; probe
normals use the "local_plane" mode, correct on flat surfaces. Every
particle is also placed at a random position (POSITION_JITTER_NM), so that
particles do not all sit at the same position relative to the pixels.
Uniform random orientations are a control (Fig. 2d).

Conditions (11 sweep blocks per lattice): a labelling efficiency x
structural integrity grid (LABELLING_EFFICIENCIES x STRUCTURAL_INTEGRITIES,
one block per labelling efficiency; its point at 1, 1 is the reference), a
linkage error sweep (PROBE_OFFSETS_A, all methods), the lateral and axial
PSF width of BLUR_MODALITY (LATERAL_BLUR_NM, AXIAL_BLUR_NM), and uniform
orientations at labelling efficiency 1.

Figure panels:
- Fig. 2b heatmaps: fig2b_distinguishability_heatmaps.png (AUC against labelling
  efficiency and structural integrity, one panel per method, colour scale
  from 0.5). The example images of Fig. 2b and the outlines linking them
  to heatmap cells are not drawn here (VLAB4MIC_SAVE_IMAGES=1 saves the
  images); Fig. 2a is a schematic.
- Fig. 2c: panel a of fig2cd_distinguishability.png (reference condition,
  both features, each feature alone and the null control, per method).
- Fig. 2d: panel b of fig2cd_distinguishability.png (ventral vs uniform).
- Panels c-f of fig2cd_distinguishability.png (labelling efficiency,
  structural integrity, linkage error, PSF width) are an overview; Extended
  Data Fig. 1 is drawn from fig2_distinguishability.csv by
  ed_fig1_clathrin_blur_linkage.py.

Outputs, in the VLab4Mic output directory (~/vlab4mic_outputs), each
prefixed with the date: fig2_features.csv (one row per image),
fig2_distinguishability.csv (one row per condition and imaging method),
fig2_settings.json, fig2cd_distinguishability.png,
fig2b_distinguishability_heatmaps.png and, with VLAB4MIC_SAVE_IMAGES=1, a
fig2_images folder with one subfolder per sweep. With --features, the
outputs go to the output directory with the date prefix of the input
table.

Run:   python fig2_distinguishability.py
Score an existing feature table again, without simulating:
       python fig2_distinguishability.py --features <...fig2_features.csv>

Environment variables: VLAB4MIC_N_REALISATIONS (100 per lattice and
condition; e.g. 5 for a quick run), VLAB4MIC_N_PERMUTATIONS (200),
VLAB4MIC_N_WORKERS (1; sweeps and scoring in parallel processes, about
4 GB of memory each), VLAB4MIC_SAVE_IMAGES (0; 1 saves the simulated images
as TIFF, one folder per sweep). The full run simulates 28,000 images and
computes 140 scores (Supp. Table S3: about 35 min with 16 processes on a
32-core workstation, scoring included);
on a laptop keep N_WORKERS low, as each worker holds its own copy of the
models.
"""

import json
import os
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
from tqdm.auto import tqdm

from vlab4mic.analysis.distinguishability import (
    distinguishability_from_features,
    feature_metrics,
    plot_distinguishability_heatmaps,
)
from vlab4mic.experiments import ExperimentParametrisation, output_path
from vlab4mic.sweep_generator import run_parameter_sweep

N_REALISATIONS = int(os.environ.get("VLAB4MIC_N_REALISATIONS", 100))
N_PERMUTATIONS = int(os.environ.get("VLAB4MIC_N_PERMUTATIONS", 200))
N_WORKERS = int(os.environ.get("VLAB4MIC_N_WORKERS", 1))
SAVE_IMAGES = os.environ.get("VLAB4MIC_SAVE_IMAGES", "0") not in ("0", "", "false", "False")
RANDOM_SEED = 24

MODALITIES = ["Widefield", "Confocal", "AiryScan", "STED", "SMLM"]
FEATURES = ["aspect_ratio", "brightness"]
CONTROLS = {"aspect_ratio": "aspect_ratio", "brightness": "brightness"}  # each alone
FOV_NM = 600  # lateral size of the virtual sample and common field of view
MAX_TILT_DEG = 10  # random tilt of the lattices on the coverslip
POSITION_JITTER_NM = 100  # random particle position, +-100 nm in x and y

# reference condition, and the values swept around it
LABELLING_EFFICIENCY = 1.0
LABELLING_EFFICIENCIES = [0.01, 0.05, 0.1, 0.2, 0.4, 0.6, 1.0]
STRUCTURAL_INTEGRITY = 1.0
STRUCTURAL_INTEGRITIES = [0.5, 0.7, 1.0]
# subunits: epitopes within 100 A; remaining lattice connected at 300 A
SI_CLUSTERS = dict(structural_integrity_small_cluster=[100],
                   structural_integrity_large_cluster=[300])
# linkage error: the Antibody template anchors its paratope PROBE_OFFSET_A
# from the epitope (in angstrom, the units of the probe model), and its
# lysine fluorophores lie 2-12 nm further out. The sweep moves the probe
# away from the epitope; each offset is reported as the mean
# epitope-to-fluorophore distance it gives (mean_linkage_error_nm):
# 6.4 nm for the template offset, then 9.8, 14.6, 19.5 and 24.4 nm
PROBE_OFFSET_A = 10  # template default
PROBE_OFFSETS_A = [50, 100, 150, 200]
BLUR_MODALITY = "STED"
LATERAL_BLUR_NM = [10, 20, 40, 80, 130]  # PSF s.d., axial at its default
AXIAL_BLUR_NM = [50, 100, 200, 300, 600]  # PSF s.d., lateral at its default

MODELS = {
    "dome": "https://zenodo.org/records/20719843/files/Dome_model_v2.0.cif",
    "flat": "https://zenodo.org/records/20719843/files/Flat_lattice_model_v2.0.cif",
}
COMMON = dict(  # arguments of every sweep
    probe_templates=["Antibody"], probe_target_type=["Sequence"],
    probe_target_value=["ATETQ"], probe_DoL=[4],
    sample_dimensions=[[FOV_NM, FOV_NM, 100]],
    structure_normal_orientation="local_plane",
    position_jitter_nm=POSITION_JITTER_NM,
    sweep_repetitions=N_REALISATIONS, use_reference=False, default_metrics=[],
    save_analysis_results=False, analysis_plots=False, return_generator=True,
)
VENTRAL = dict(random_orientations=False, random_rotations=True, orientation_tilt_max=MAX_TILT_DEG)
UNIFORM = dict(random_orientations=True, random_rotations=True)

# sweep blocks: name, geometry, swept parameters, imaging methods. The grid
# has one block per labelling efficiency, so blocks can run in parallel.
SWEEPS = [("grid", VENTRAL, dict(labelling_efficiency=[le], structural_integrity=STRUCTURAL_INTEGRITIES,
                                  **SI_CLUSTERS), MODALITIES)
          for le in LABELLING_EFFICIENCIES]
SWEEPS += [
    ("linkage_error", VENTRAL, dict(probe_distance_to_epitope=PROBE_OFFSETS_A), MODALITIES),
    ("uniform_orientation", UNIFORM, dict(labelling_efficiency=[LABELLING_EFFICIENCY]), MODALITIES),
    ("lateral_blur", VENTRAL, dict(lateral_resolution_nm=LATERAL_BLUR_NM), [BLUR_MODALITY]),
    ("axial_blur", VENTRAL, dict(axial_resolution_nm=AXIAL_BLUR_NM), [BLUR_MODALITY]),
]
CONDITIONS = ["sweep", "modality_name", "labelling_efficiency", "structural_integrity",
              "linkage_error_nm", "lateral_resolution_nm", "axial_resolution_nm"]


def download(url):
    """Download url to the temporary directory once; return the local path."""
    path = Path(tempfile.gettempdir()) / Path(url).name
    if not path.exists():
        response = requests.get(url, timeout=120)
        response.raise_for_status()
        path.write_bytes(response.content)
    return str(path)


def mean_linkage_error_nm(offset_a):
    """Mean distance (nm) from the epitope to the candidate fluorophore sites
    of the Antibody template, with its paratope offset_a angstrom from the
    epitope."""
    import contextlib
    import io

    import vlab4mic
    from vlab4mic.utils.io.yaml_functions import load_yaml
    from vlab4mic.workflows import probe_model

    configs = os.path.join(os.path.dirname(vlab4mic.__file__), "configs")
    probe = load_yaml(os.path.join(configs, "probes", "Antibody.yaml"))
    binding = dict(probe["binding"], distance=dict(probe["binding"]["distance"], to_target=offset_a))
    with contextlib.redirect_stdout(io.StringIO()):
        _, sites, anchor, _, _ = probe_model(probe["model"], binding, probe["conjugation_sites"], configs)
    return float(np.mean(np.linalg.norm(np.atleast_2d(sites) - anchor, axis=1))) / 10


def resolution(experiment, modality):
    # effective lateral and axial resolution (nm): localisation precision
    # for SMLM, PSF standard deviation otherwise
    emitters = experiment.imaging_modalities[modality].get("emitters") or {}
    if emitters.get("lateral_precision") is not None:
        return emitters["lateral_precision"], emitters["axial_precision"]
    psf = experiment.imaging_modalities[modality]["psf_params"]
    lateral, _, axial = [sd * v for sd, v in zip(psf["std_devs"], psf["voxelsize"])]
    return lateral, axial


def simulate(job):
    """One lattice, one sweep block: its feature table (one row per image)."""
    model, path, (name, geometry, swept, modalities), seed, images_dir = job
    output_directory = None
    if images_dir is not None:
        label = "_".join([name, model] + [f"{k}_{v[0]}" for k, v in swept.items()
                                          if k == "labelling_efficiency"])
        output_directory = os.path.join(images_dir, label)
        os.makedirs(output_directory, exist_ok=True)
    sweep = run_parameter_sweep(
        structures=[path], structure_is_path=True, modalities=modalities,
        custom_metrics=feature_metrics(FEATURES, fov_nm=FOV_NM),
        random_seed=seed, save_sweep_images=images_dir is not None,
        output_directory=output_directory, **COMMON, **geometry, **swept,
    )
    table = sweep.analysis["dataframes"].copy()
    table["model"] = model
    table["sweep"] = name
    table = table.rename(columns={"probe_distance_to_epitope": "probe_offset_a"})
    # parameters not swept in this block are at their reference value
    for column, value in (("labelling_efficiency", LABELLING_EFFICIENCY),
                          ("structural_integrity", STRUCTURAL_INTEGRITY),
                          ("probe_offset_a", PROBE_OFFSET_A)):
        if column not in table:
            table[column] = value
    for k, column in enumerate(("lateral_resolution_nm", "axial_resolution_nm")):
        default = table["modality_name"].map(
            {m: resolution(sweep.experiment, m)[k] for m in modalities})
        table[column] = table[column].fillna(default) if column in table else default
    return table


def make_figures(scores, prefix):
    """Figure with panels a-f (a, b: Fig. 2c, 2d; c-f: overview) and the Fig. 2b heatmaps."""
    reference = scores[scores.sweep == "reference"].set_index("modality_name").loc[MODALITIES]
    uniform = scores[scores.sweep == "uniform_orientation"].set_index("modality_name").loc[MODALITIES]
    grid = scores[scores.sweep.isin(["grid", "reference"])]
    colours = {m: f"C{k}" for k, m in enumerate(MODALITIES)}

    def errorbars(ax, x, data, **kwargs):
        ax.errorbar(x, data.auc, yerr=[data.auc - data.auc_low, data.auc_high - data.auc],
                    capsize=2, **kwargs)

    def style(ax, xlabel, title):
        ax.axhline(0.5, color="0.5", linestyle="--", linewidth=1)
        ax.set_ylim(0.3, 1.05)
        ax.set_xlabel(xlabel)
        ax.set_ylabel("ROC AUC")
        ax.set_title(title, loc="left")
        ax.spines[["top", "right"]].set_visible(False)

    fig, axes = plt.subplots(2, 3, figsize=[16, 9])
    axes = axes.ravel()
    x = np.arange(len(MODALITIES))
    errorbars(axes[0], x - 0.2, reference, fmt="o", label="aspect ratio + brightness")
    for offset, name, marker, colour in [(0.0, "aspect_ratio", "^", "C2"), (0.2, "brightness", "D", "C1")]:
        alone = reference[[f"{name}_auc", f"{name}_auc_low", f"{name}_auc_high"]].set_axis(
            ["auc", "auc_low", "auc_high"], axis=1)
        errorbars(axes[0], x + offset, alone, fmt=marker, color=colour, label=f"{name.replace('_', ' ')} alone")
    axes[0].scatter(x + 0.35, reference.null_auc, marker="x", color="k", label="null (dome vs dome)")
    axes[0].set_xticks(x, MODALITIES)
    axes[0].legend(frameon=False)
    style(axes[0], "", "a  imaging method (reference)")
    errorbars(axes[1], x - 0.1, reference, fmt="o", label="ventral")
    errorbars(axes[1], x + 0.1, uniform, fmt="s", label="uniform orientation")
    axes[1].set_xticks(x, MODALITIES)
    axes[1].legend(frameon=False)
    style(axes[1], "", "b  ventral vs uniform orientations")
    for ax, column, fixed, value, title in [
        (axes[2], "labelling_efficiency", "structural_integrity", STRUCTURAL_INTEGRITY,
         "c  labelling efficiency (integrity 1)"),
        (axes[3], "structural_integrity", "labelling_efficiency", LABELLING_EFFICIENCY,
         "d  structural integrity (labelling 1)"),
    ]:
        data = grid[np.isclose(grid[fixed], value)]
        for m in MODALITIES:
            sub = data[data.modality_name == m].sort_values(column)
            errorbars(ax, sub[column], sub, fmt="o-", color=colours[m], label=m)
        style(ax, column.replace("_", " "), title)
    axes[2].set_xscale("log")
    axes[2].legend(frameon=False, fontsize=8)
    data = scores[scores.sweep.isin(["linkage_error", "reference"])]
    for m in MODALITIES:
        sub = data[data.modality_name == m].sort_values("linkage_error_nm")
        errorbars(axes[4], sub.linkage_error_nm, sub, fmt="o-", color=colours[m], label=m)
    style(axes[4], "mean linkage error (nm)", "e  linkage error")
    for sweep, column, label in [("lateral_blur", "lateral_resolution_nm", "lateral"),
                                 ("axial_blur", "axial_resolution_nm", "axial")]:
        sub = scores[scores.sweep == sweep].sort_values(column)
        errorbars(axes[5], sub[column], sub, fmt="o-", label=f"{label} PSF width")
    axes[5].set_xscale("log")
    axes[5].legend(frameon=False)
    style(axes[5], f"{BLUR_MODALITY} PSF width, s.d. (nm)", "f  width of the blur")
    fig.tight_layout()
    fig.savefig(prefix + "fig2cd_distinguishability.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    fig = plot_distinguishability_heatmaps(grid, x="labelling_efficiency",
                                           y="structural_integrity", facet="modality_name",
                                           facet_order=MODALITIES)
    fig.savefig(prefix + "fig2b_distinguishability_heatmaps.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def main():
    """Simulate (or read --features), score every condition, save tables and figures."""
    if "--features" in sys.argv:
        features_path = sys.argv[sys.argv.index("--features") + 1]
        features = pd.read_csv(features_path)
        prefix = os.path.join(str(output_path),
                              os.path.basename(features_path).replace("fig2_features.csv", ""))
    else:
        prefix = os.path.join(str(output_path),
                              ExperimentParametrisation().date_as_string)
        images_dir = prefix + "fig2_images" if SAVE_IMAGES else None
        paths = {name: download(url) for name, url in MODELS.items()}
        blocks = [(model, path, block) for block in SWEEPS for model, path in paths.items()]
        seeds = np.random.SeedSequence(RANDOM_SEED).generate_state(len(blocks))
        jobs = [block + (int(seed), images_dir) for block, seed in zip(blocks, seeds)]
        print(f"{len(jobs)} sweeps, {N_REALISATIONS} realisations per lattice and condition, "
              f"{N_WORKERS} worker(s)")
        if N_WORKERS > 1:
            with ProcessPoolExecutor(N_WORKERS) as pool:
                tables = list(tqdm(pool.map(simulate, jobs), total=len(jobs), desc="sweeps"))
        else:
            tables = [simulate(job) for job in tqdm(jobs, desc="sweeps")]
        features = pd.concat(tables, ignore_index=True)
        linkage = {a: mean_linkage_error_nm(a) for a in features.probe_offset_a.unique()}
        features["linkage_error_nm"] = features.probe_offset_a.map(linkage).round(1)
        reference =((features.sweep == "grid")
                     & np.isclose(features.labelling_efficiency, LABELLING_EFFICIENCY)
                     & np.isclose(features.structural_integrity, STRUCTURAL_INTEGRITY))
        features.loc[reference, "sweep"] = "reference"
        features.to_csv(prefix + "fig2_features.csv", index=False)
        settings = {k: v for k, v in globals().items()
                    if k.isupper() and isinstance(v, (int, float, str, list, dict))}
        with open(prefix + "fig2_settings.json", "w") as handle:
            json.dump(settings, handle, indent=1, default=str)

    scores = distinguishability_from_features(
        features, "model", ("dome", "flat"), FEATURES, by=CONDITIONS, controls=CONTROLS,
        replicate_column="Replica", n_permutations=N_PERMUTATIONS,
        random_state=RANDOM_SEED, n_workers=N_WORKERS,
    )
    scores.to_csv(prefix + "fig2_distinguishability.csv", index=False)
    make_figures(scores, prefix)
    print(scores[["sweep", "modality_name", "labelling_efficiency", "structural_integrity",
                  "auc", "auc_low", "auc_high", "null_auc", "p_value"]].to_string())


if __name__ == "__main__":
    main()
