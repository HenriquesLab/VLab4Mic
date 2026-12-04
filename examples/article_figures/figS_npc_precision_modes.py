"""Nuclear pore SMLM: fixed localisation precision against photon-limited precision.

Answers R2.5 and R2.15 (a reasonable SMLM precision). One structure, the
nuclear pore (7R5K, Nup96 C-terminal motif ELAVGSL), labelled with the three
probes used for the ring radii (SNAP-tag, anti-GFP nanobody, GFP + anti-GFP
antibody) at the labelling efficiencies published for the reference dataset
(Thevathasan et al. 2019), as in fig2_npc_label_distinguishability.py.

Conditions (SMLM, pore axis along z, random in-plane rotation):
- fixed: lateral and axial precision set by hand (FIXED_PRECISIONS_NM):
  5/5 nm (SMLM.yaml default, used in the other figures), 5/12.5 nm (axial
  2.5 x lateral, a routine astigmatic 3D value, R2.15) and 10/10 nm
  (conservative).
- photon_limited: the lateral precision follows from the photons per
  localisation (Mortensen et al. 2010, SMLM.yaml camera and background
  parameters), the axial precision is axial_precision_ratio (2.5) x lateral.
  Photons per localisation are swept (PHOTONS_PER_LOCALISATION) by setting the
  exposure time: photons = fluorophore photons per second x exposure.

For each probe and condition, N independent realisations (one pore each):
- lateral: ring radius and width from a circle fit to the localisations seen
  from above (pores covering at least MIN_CORNERS of the eight corners, as in
  figS2_npc_three_labels.py).
- axial: separation of the cytoplasmic and nuclear rings, from a
  two-component Gaussian mixture fitted to the z of the localisations (no
  ground truth used), and Ashman's D; the rings count as resolved when
  D > 2. The separation of the two rings of emitters is the ground truth.

Outputs (in <vlab4mic_outputs>/<date>_npc_precision_modes/), elements for
assembling the figure:
- images/: per condition and probe, the SMLM image seen from above (VLab4Mic
  rendering) and the side view (x-z, localisations rendered with a Gaussian of
  the lateral and axial precision), for one pore and summed over all
  realisations, as 32-bit TIFF (pixel size in the metadata). The single pore
  is the one closest to the median Ashman's D and ring radius of its
  condition (each in units of its s.d.). Plus overview
  montages (png) with scale bars.
- plots (png and svg, editable text): precision vs photons, ring radius vs
  photons (published radii dotted), ring width vs photons, ring separation
  and fraction of pores with resolved rings vs photons. Each plot has the
  fixed conditions in a left panel and the photon-limited sweep on the
  right, with a shared y axis.
- csv: one row per pore, a summary per probe and condition, and the
  precision curve.

Set VLAB4MIC_N_REALISATIONS to change the number of realisations (default 100).
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import tifffile
from matplotlib.font_manager import FontProperties
from mpl_toolkits.axes_grid1.anchored_artists import AnchoredSizeBar
from scipy import ndimage
from sklearn.mixture import GaussianMixture

from vlab4mic import experiments
from vlab4mic.analysis.particle_measures import count_occupied_sectors, fit_circle, ring_measures
from vlab4mic.utils.transform.points_transforms import photon_limited_lateral_precision

N_REALISATIONS = int(os.environ.get("VLAB4MIC_N_REALISATIONS", 100))
RANDOM_SEED = 44
OUTPUT_NAME = "npc_precision_modes"

STRUCTURE = "7R5K"
SAMPLE_DIMENSIONS = [600, 600, 100]  # one pore at the centre of the field of view
TARGET = dict(probe_target_type="Sequence", probe_target_value="ELAVGSL")  # Nup96 C-terminus
LABELS = {
    "SNAP-tag": [dict(probe_template="SNAP-tag", probe_name="SNAP-tag", **TARGET)],
    "anti-GFP nanobody": [dict(probe_template="GFP_w_nanobody", probe_name="GFP_w_nanobody",
                               probe_DoL=2, **TARGET)],
    "anti-GFP antibody": [
        dict(probe_template="GFP", probe_name="Nup96-GFP", as_primary=True,
             labelling_efficiency=1.0, **TARGET),
        dict(probe_template="Antibody", probe_name="anti-GFP",
             probe_target_type="Primary", probe_target_value="Nup96-GFP"),
    ],
}
LABELLING_EFFICIENCIES = {"SNAP-tag": 0.58, "anti-GFP nanobody": 0.613, "anti-GFP antibody": 0.653}
PUBLISHED_RADIUS_NM = {
    "SNAP-tag": (53.7, 2.1),
    "anti-GFP nanobody": (55.0, 1.9),
    "anti-GFP antibody": (64.3, 2.6),
}
LABEL_COLOURS = {"SNAP-tag": "C0", "anti-GFP nanobody": "C1", "anti-GFP antibody": "C2"}

# fixed mode: (lateral, axial) precision in nm. 5/5: SMLM.yaml default, used in the other
# figures (e.g. the ring radii of figS2_npc_three_labels.py); 5/12.5: routine astigmatic 3D
# (axial 2.5 x lateral, R2.15); 10/10: a conservative precision
FIXED_PRECISIONS_NM = [(5, 5), (5, 12.5), (10, 10)]
FIXED_PHOTONS = 1000  # photons per localisation in the fixed mode (brightness only)
# photon-limited mode: photons per localisation (dSTORM with AF647: ~1000-5000)
PHOTONS_PER_LOCALISATION = [250, 500, 1000, 2500, 5000, 10000]
CONDITIONS = {f"fixed_{lat:g}_{ax:g}": dict(precision_model="fixed", photons=FIXED_PHOTONS,
                                            lateral=lat, axial=ax)
              for lat, ax in FIXED_PRECISIONS_NM}
CONDITIONS.update({f"photon_limited_{n}": dict(precision_model="photon_limited", photons=n)
                   for n in PHOTONS_PER_LOCALISATION})
FIXED_CONDITIONS = [c for c, s in CONDITIONS.items() if s["precision_model"] == "fixed"]


def condition_title(condition):
    s = CONDITIONS[condition]
    if s["precision_model"] == "fixed":
        return f"fixed {s['lateral']:g}/{s['axial']:g} nm"
    return f"{s['photons']} photons"

MIN_CORNERS = 5
MIN_LOCALISATIONS_Z = 10  # fewer: no two-ring fit
RESOLVED_ASHMAN_D = 2
# images: crop around the pore (image centre), side view z range, pixel size of the side view
CROP_NM = 240
SIDE_Z_NM = 160
SIDE_PIXEL_NM = 2
SCALEBAR_NM = 50

plt.rcParams["svg.fonttype"] = "none"  # editable text in the svg files


def measure_pore(record):
    """Lateral and axial measures of one pore from its localisations."""
    points = record["localisations"]
    params = record["parameters"]
    out = dict(lateral_precision_nm=params.get("lateral_precision_nm"),
               axial_precision_nm=params.get("axial_precision_nm"),
               photons_per_localisation=params.get("photons_per_localisation"),
               n_localisations=0 if points is None else len(points))
    emitters = record["emitters"]
    # ground truth ring separation: emitters split at their mean z
    upper = emitters[:, 2] > emitters[:, 2].mean()
    out["emitter_ring_separation_nm"] = emitters[upper, 2].mean() - emitters[~upper, 2].mean()
    if points is None or len(points) < 3:
        return dict(out, used_lateral=False, used_axial=False)
    corners = count_occupied_sectors(points, 8, fit_circle(emitters)[0])
    out["corners"] = corners
    out["used_lateral"] = corners >= MIN_CORNERS
    if out["used_lateral"]:
        measures = ring_measures(points)
        out.update(radius_nm=measures["radius"], width_nm=measures["width"])
    out["used_axial"] = len(points) >= MIN_LOCALISATIONS_Z
    if out["used_axial"]:
        gmm = GaussianMixture(2, random_state=0).fit(points[:, 2:3])
        means = gmm.means_.ravel()
        sds = np.sqrt(gmm.covariances_.ravel())
        separation = abs(means[0] - means[1])
        out["ring_separation_nm"] = separation
        out["ashman_d"] = np.sqrt(2) * separation / np.sqrt((sds ** 2).sum())
    return out


def distance_to_median(measures, all_measures, keys=("ashman_d", "radius_nm")):
    """Distance of one pore to the median pore of its condition, each measure in units of its s.d."""
    distance = 0
    for k in keys:
        values = np.array([m[k] for m in all_measures])
        sd = values.std() or 1
        distance += ((measures[k] - np.median(values)) / sd) ** 2
    return np.sqrt(distance)


def crop_centre(image, pixel_nm):
    half = int(round(CROP_NM / pixel_nm / 2))
    r, c = image.shape[0] // 2, image.shape[1] // 2
    return image[r - half:r + half, c - half:c + half]


def render_side(points, lateral_nm, axial_nm):
    """Side view (x horizontal, z vertical, top up) around the field centre."""
    edges_x = np.arange(-CROP_NM / 2, CROP_NM / 2 + SIDE_PIXEL_NM, SIDE_PIXEL_NM)
    edges_z = np.arange(-SIDE_Z_NM / 2, SIDE_Z_NM / 2 + SIDE_PIXEL_NM, SIDE_PIXEL_NM)
    x = points[:, 0] - SAMPLE_DIMENSIONS[0] / 2
    z = points[:, 2]
    hist, _, _ = np.histogram2d(z, x, bins=[edges_z, edges_x])
    image = ndimage.gaussian_filter(hist, sigma=(axial_nm / SIDE_PIXEL_NM, lateral_nm / SIDE_PIXEL_NM))
    return image[::-1].astype(np.float32)


def save_tif(path, image, pixel_nm):
    tifffile.imwrite(path, np.asarray(image, dtype=np.float32), imagej=True,
                     resolution=(1000 / pixel_nm, 1000 / pixel_nm), metadata={"unit": "um"})


# simulate
rows = []
images = {}  # (view, kind, condition, label) -> image
top_pixel_nm = None
for i, (label, probes) in enumerate(LABELS.items()):
    _, _, experiment = experiments.image_vsample(
        structure=STRUCTURE,
        probe_list=[dict({"labelling_efficiency": LABELLING_EFFICIENCIES[label]}, **p) for p in probes],
        multimodal=["SMLM"],
        number_of_particles=1,
        sample_dimensions=SAMPLE_DIMENSIONS,
        sample_inital_orientation=[0, 0, 1],
        run_simulation=False,
        clear_experiment=True,
        random_seed=RANDOM_SEED + i,
    )
    experiment.set_virtualsample_params(random_orientations=False, random_rotations=True)
    detector = experiment.imaging_modalities["SMLM"]["detector"]
    top_pixel_nm = detector["pixelsize"] * detector["scale"] / 1e-9
    fluorophore = list(experiment.imager.fluorophore_params)[0]
    photons_per_second = experiment.imager.fluorophore_params[fluorophore]["photons_per_second"]
    for condition, settings in CONDITIONS.items():
        if settings["precision_model"] == "fixed":
            experiment.update_modality(modality_name="SMLM", precision_model="fixed",
                                       lateral_precision=settings["lateral"], axial_precision=settings["axial"])
        else:
            experiment.update_modality(modality_name="SMLM", precision_model="photon_limited")
        experiment.set_modality_acq(modality_name="SMLM", exp_time=settings["photons"] / photons_per_second)
        top_sum, side_sum = 0, 0
        candidates = []  # (measures, top, side) of pores used in both the lateral and axial fits
        for result in experiment.run_replicates(N_REALISATIONS, modality="SMLM"):
            record = list(result["positions"]["SMLM"]["ch0"].values())[0]
            measures = measure_pore(record)
            rows.append(dict(label=label, condition=condition, precision_model=settings["precision_model"],
                             photons=settings["photons"], replicate=result["replicate"], **measures))
            top = crop_centre(np.asarray(result["images"]["SMLM"]["ch0"])[0].astype(np.float32), top_pixel_nm)
            side = render_side(record["localisations"], measures["lateral_precision_nm"],
                               measures["axial_precision_nm"])
            top_sum, side_sum = top_sum + top, side_sum + side
            if measures["used_lateral"] and measures["used_axial"]:
                candidates.append((measures, top, side))
        # one pore: the closest to the median Ashman's D and ring radius of the condition
        if candidates:
            _, top, side = min(candidates, key=lambda c: distance_to_median(c[0], [m for m, _, _ in candidates]))
            images[("top", "single", condition, label)] = top
            images[("side", "single", condition, label)] = side
        images[("top", "sum", condition, label)] = top_sum
        images[("side", "sum", condition, label)] = side_sum
    experiment.save_parameters(experiment.output_directory, name=f"{OUTPUT_NAME}_{label.replace(' ', '_')}")

out_dir = os.path.join(experiment.output_directory, experiment.date_as_string + OUTPUT_NAME)
image_dir = os.path.join(out_dir, "images")
os.makedirs(image_dir, exist_ok=True)
prefix = os.path.join(out_dir, OUTPUT_NAME + "_")

# tables
results = pd.DataFrame(rows)
results.to_csv(prefix + "pores.csv", index=False)
groups = results.groupby(["label", "condition"], sort=False)
summary = groups.agg(
    precision_model=("precision_model", "first"), photons=("photons", "first"),
    lateral_precision_nm=("lateral_precision_nm", "mean"), axial_precision_nm=("axial_precision_nm", "mean"),
    n_total=("replicate", "size"), n_used_lateral=("used_lateral", "sum"), n_used_axial=("used_axial", "sum"),
    emitter_ring_separation_nm=("emitter_ring_separation_nm", "mean"),
)
lateral = results[results.used_lateral].groupby(["label", "condition"], sort=False)
axial = results[results.used_axial].groupby(["label", "condition"], sort=False)
summary["radius_mean"] = lateral.radius_nm.mean()
summary["radius_sd"] = lateral.radius_nm.std()
summary["width_mean"] = lateral.width_nm.mean()
summary["width_sd"] = lateral.width_nm.std()
summary["ring_separation_mean"] = axial.ring_separation_nm.mean()
summary["ring_separation_sd"] = axial.ring_separation_nm.std()
summary["fraction_rings_resolved"] = axial.ashman_d.apply(lambda d: np.mean(d > RESOLVED_ASHMAN_D))
summary["published_radius"] = [PUBLISHED_RADIUS_NM[l][0] for l in summary.index.get_level_values("label")]
summary["published_sd"] = [PUBLISHED_RADIUS_NM[l][1] for l in summary.index.get_level_values("label")]
summary.to_csv(prefix + "summary.csv")
print(summary.to_string())

# precision curve of the photon-limited mode (SMLM.yaml parameters, as recorded by the simulation)
params = list(experiment.imager.get_positions()["SMLM"]["ch0"].values())[0]["parameters"]
photon_axis = np.logspace(np.log10(min(PHOTONS_PER_LOCALISATION) / 1.5),
                          np.log10(max(PHOTONS_PER_LOCALISATION) * 1.5), 200)
lateral_curve = np.array([photon_limited_lateral_precision(
    n, psf_sigma_nm=params["detection_psf_sigma_nm"], pixelsize_nm=params["camera_pixelsize_nm"],
    background_photons=params["background_photons"], excess_noise_factor=params["excess_noise_factor"])
    for n in photon_axis])
axial_curve = lateral_curve * params["axial_precision_ratio"]
pd.DataFrame(dict(photons_per_localisation=photon_axis, lateral_precision_nm=lateral_curve,
                  axial_precision_nm=axial_curve)).to_csv(prefix + "precision_curve.csv", index=False)


def save_plot(fig, name):
    for ext in ("png", "svg"):
        fig.savefig(prefix + name + "." + ext, dpi=300, bbox_inches="tight")
    plt.close(fig)


def fixed_and_sweep_axes():
    """Left: fixed conditions (categorical x); right: photon-limited sweep (log x); shared y."""
    fig, (ax_fixed, ax_sweep) = plt.subplots(1, 2, sharey=True, figsize=[5.5, 3.5],
                                             gridspec_kw=dict(width_ratios=[1, 2], wspace=0.08))
    ax_fixed.set_xticks(range(len(FIXED_CONDITIONS)))
    ax_fixed.set_xticklabels([condition_title(c).replace("fixed ", "") for c in FIXED_CONDITIONS],
                             rotation=45, ha="right")
    ax_fixed.set_xlim(-0.5, len(FIXED_CONDITIONS) - 0.5)
    ax_fixed.set_xlabel("fixed (lateral/axial)")
    ax_sweep.set_xscale("log")
    ax_sweep.set_xlabel("photons per localisation")
    return fig, ax_fixed, ax_sweep


# precision: fixed conditions and photon-limited curve
fig, ax_fixed, ax_sweep = fixed_and_sweep_axes()
x = np.arange(len(FIXED_CONDITIONS))
ax_fixed.plot(x - 0.1, [CONDITIONS[c]["lateral"] for c in FIXED_CONDITIONS], "o", color="k")
ax_fixed.plot(x + 0.1, [CONDITIONS[c]["axial"] for c in FIXED_CONDITIONS], "o", color="k",
              markerfacecolor="white")
ax_sweep.plot(photon_axis, lateral_curve, "-", color="k", label="lateral")
ax_sweep.plot(photon_axis, axial_curve, "--", color="k", label="axial")
sweep = summary.xs("SNAP-tag", level="label")
sweep = sweep[sweep.precision_model == "photon_limited"]
ax_sweep.plot(sweep.photons, sweep.lateral_precision_nm, "o", color="k")
ax_sweep.plot(sweep.photons, sweep.axial_precision_nm, "o", color="k", markerfacecolor="white")
ax_fixed.set_yscale("log")
ax_fixed.set_ylabel("localisation precision (nm)")
ax_sweep.legend(handles=[plt.Line2D([], [], color="k", marker="o", label="lateral"),
                         plt.Line2D([], [], color="k", marker="o", markerfacecolor="white",
                                    linestyle="--", label="axial")],
                fontsize=7, frameon=False, loc="upper left", bbox_to_anchor=(1.02, 1))
save_plot(fig, "precision_vs_photons")


def plot_vs_photons(column, sd_column, ylabel, name, reference=None):
    """Per probe (mean +/- s.d.): fixed conditions on the left, photon-limited sweep on the right."""
    fig, ax_fixed, ax_sweep = fixed_and_sweep_axes()
    offsets = np.linspace(-0.2, 0.2, len(LABEL_COLOURS))
    for offset, (label, colour) in zip(offsets, LABEL_COLOURS.items()):
        s = summary.loc[label]
        sweep = s[s.precision_model == "photon_limited"]
        fixed = s.loc[FIXED_CONDITIONS]
        yerr = (lambda d: None if sd_column is None else d[sd_column])
        ax_fixed.errorbar(np.arange(len(fixed)) + offset, fixed[column], yerr=yerr(fixed),
                          fmt="o", color=colour, capsize=2)
        ax_sweep.errorbar(sweep.photons, sweep[column], yerr=yerr(sweep),
                          fmt="o-", color=colour, capsize=2, label=label)
        if reference is not None:
            for ax in (ax_fixed, ax_sweep):
                ax.axhline(reference[label][0], color=colour, linestyle=":", linewidth=1.5)
    ax_fixed.set_ylabel(ylabel)
    handles, labels = ax_sweep.get_legend_handles_labels()
    if reference is not None:
        handles.append(plt.Line2D([], [], color="grey", linestyle=":"))
        labels.append("published")
    ax_sweep.legend(handles, labels, fontsize=7, frameon=False, loc="upper left", bbox_to_anchor=(1.02, 1))
    save_plot(fig, name)


plot_vs_photons("radius_mean", "radius_sd", "ring radius (nm)", "radius_vs_photons", PUBLISHED_RADIUS_NM)
plot_vs_photons("width_mean", "width_sd", "ring width (nm)", "width_vs_photons")
plot_vs_photons("ring_separation_mean", "ring_separation_sd", "ring separation in z (nm)",
                "ring_separation_vs_photons")
plot_vs_photons("fraction_rings_resolved", None, f"pores with resolved rings (D > {RESOLVED_ASHMAN_D})",
                "rings_resolved_vs_photons")

# images: one tif per view, kind, condition and probe, and one montage per view and kind
for (view, kind, condition, label), image in images.items():
    pixel = top_pixel_nm if view == "top" else SIDE_PIXEL_NM
    save_tif(os.path.join(image_dir, f"{view}_{kind}_{condition}_{label.replace(' ', '_')}.tif"), image, pixel)

for view in ("top", "side"):
    pixel = top_pixel_nm if view == "top" else SIDE_PIXEL_NM
    for kind in ("single", "sum"):
        fig, axes = plt.subplots(len(LABELS), len(CONDITIONS), squeeze=False,
                                 figsize=[1.8 * len(CONDITIONS), 1.8 * len(LABELS) * (SIDE_Z_NM / CROP_NM if view == "side" else 1) + 0.6])
        for r, label in enumerate(LABELS):
            for c, condition in enumerate(CONDITIONS):
                ax = axes[r, c]
                image = images.get((view, kind, condition, label))
                if image is not None:
                    h, w = image.shape
                    ax.imshow(image, cmap="magma", extent=[0, w * pixel, h * pixel, 0])
                ax.set_xticks([])
                ax.set_yticks([])
                if r == 0:
                    ax.set_title(condition_title(condition), fontsize=8)
                if c == 0:
                    ax.set_ylabel(label, fontsize=8)
        axes[-1, -1].add_artist(AnchoredSizeBar(axes[-1, -1].transData, SCALEBAR_NM, f"{SCALEBAR_NM} nm",
                                                "lower right", color="white", frameon=False, size_vertical=1.5,
                                                fontproperties=FontProperties(size=7)))
        fig.savefig(prefix + f"montage_{view}_{kind}.png", dpi=300, bbox_inches="tight")
        plt.close(fig)

print("Outputs in", out_dir)
