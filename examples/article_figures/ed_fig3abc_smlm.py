"""SMLM column of Extended Data Fig. 3a/b/c: NPCs placed at the local maxima of an image rendered from experimental SMLM localisations.

This script makes the SMLM experimental and simulated images that
ed_fig3abc_quantifications.py assembles into Extended Data Fig. 3 (a: images,
b: intensity histograms, c: cumulative distributions and Wasserstein W1 distance).

What it does
- Reads the 2D SMLM localisations of Nup96-SNAP from Thevathasan et al. 2019
  (BioImage Archive S-BIAD8, Gallery Fig 1/dSTORM2D/SNAP_Gallery-STORM-2D_181214_1_sml.csv),
  keeping the first localisation of each group (numberInGroup == 1).
- Renders the "experimental" image with VLab4Mic: the localisations of a 4 µm field
  (centred at 70% of the x and y range of the data) are imaged as point emitters with
  a Gaussian of the largest experimental precision (locprecnm), 10 nm pixels.
- Detects local maxima in this image (background 0, Gaussian smoothing sigma 5 px,
  threshold 0.01, minimum distance 100 nm) and places one NPC at each.
- NPC model: PDB 7R5K, labelled at the Nup96 C-terminus (sequence ELAVGSL) with the
  SNAP-tag template at a labelling efficiency of 0.58, random in-plane rotation,
  random seed 24.
- Simulates SMLM localisations with a lateral and axial precision equal to the mean
  experimental precision, rendered with the same kernel as the experimental image
  (the largest experimental precision), 10 nm pixels, exposure time 0.2 ms.
- Fits circles (Hough transform, radius 40-70 nm) to both images and plots the radii;
  this is a side analysis, not part of Extended Data Fig. 3.
- Computes per-image intensity histograms (minimum subtracted, up to the 99.9th
  percentile, and normalised to it) as a quick check; the histograms of the figure are
  recomputed by ed_fig3abc_quantifications.py from the saved TIFF files.

How to run
    python ed_fig3abc_smlm.py
Run the five method scripts (ed_fig3abc_widefield.py, ed_fig3abc_confocal.py,
ed_fig3abc_airyscan.py, ed_fig3abc_sted.py, ed_fig3abc_smlm.py) in any order, one
at a time, then ed_fig3abc_quantifications.py, which reads the TIFF files below.
Needs an internet connection to read the localisation file.

Runtime and memory
Two simulations (the rendering of the experimental localisations and the NPC
simulation) of a 4 µm field; memory hungry (several GB). Do not run several of these
scripts in parallel.

Outputs, in YYYYMMDD_ed_fig3_smlm/ of the VLab4Mic output directory (~/vlab4mic_outputs,
or VLAB4MIC_OUTPUT_DIR if set); every file name starts with YYYYMMDD_ed_fig3_smlm
- _experimental.tif, _simulated.tif: rendered experimental image and simulated image
  (float32, ImageJ TIFF with the pixel size), the inputs of
  ed_fig3abc_quantifications.py
- _measurements.csv and YYYYMMDD_ed_fig3_smlm.png: circle-fit radii and the images
  side by side
- _intensity_histograms.png, _intensity_histograms.csv,
  _intensity_histograms_summary.csv: per-image intensity histograms
"""
from vlab4mic import experiments
from vlab4mic.experiments import generate_virtual_sample
from vlab4mic.analysis import metrics
import pandas as pd
import seaborn as sns
import requests
import tifffile as tif
import io
import os
import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.axes_grid1.anchored_artists import AnchoredSizeBar
import matplotlib.font_manager as fm
random_seed= 24

smlm_experimental_path = "https://ftp.ebi.ac.uk/biostudies/fire/S-BIAD/S-BIAD0-99/S-BIAD8/Files/Library/Gallery%20Fig%201/dSTORM2D/SNAP_Gallery-STORM-2D_181214_1_sml.csv"

localisations_all = pd.read_csv(smlm_experimental_path)
smlm_experimental_locs = localisations_all[localisations_all.numberInGroup == 1]

# SMLM
loc_prec = np.max(smlm_experimental_locs.locprecnm)
xrange = smlm_experimental_locs.xnm.max() - smlm_experimental_locs.xnm.min()
yrange = smlm_experimental_locs.ynm.max() - smlm_experimental_locs.ynm.min()
####################
def render_from_localisations(localisations, crop_size_nm = 3000, centerx = None, centery = None,precision_nm=None, random_seed=None, pixelsize=10, voxelsize=5):
    """Image of the localisations in a square field, rendered with the VLab4Mic SMLM modality.

    The localisations within crop_size_nm of (centerx, centery) (in nm from the
    minimum x and y of the data; the centre of the data if None) are rescaled to span
    the field and used as particle positions at z = 0, with no structure. They are
    imaged as emitters (no localisation step) with a Gaussian of precision_nm (mean
    locprecnm if None), at pixelsize and voxelsize nm, exposure time 1 s.

    Returns
    -------
    list_of_positions : list of [x, y, z] relative positions
    images : dict of images returned by run_simulation
    experiment : the experiment used for the rendering
    """
    if precision_nm is None:
        precision_nm = np.mean(localisations.locprecnm)
    minx = np.min(localisations.xnm)
    maxx = np.max(localisations.xnm)
    miny = np.min(localisations.ynm)
    maxy = np.max(localisations.ynm)
    xrange_nm = maxx - minx
    yrange_nm = maxy - miny
    newlocs_x = localisations.xnm - minx
    newlocs_y = localisations.ynm - miny
    if centerx is not None:
        centerx_nm = centerx
    else:
        centerx_nm = xrange_nm / 2
        print(centerx_nm, xrange_nm )
    if centery is not None:
        centery_nm = centery
    else:
        centery_nm = yrange_nm / 2
        print(centery_nm, yrange_nm)
    crop_minx = centerx_nm - crop_size_nm / 2
    crop_maxx = centerx_nm + crop_size_nm / 2
    crop_miny = centery_nm - crop_size_nm / 2
    crop_maxy = centery_nm + crop_size_nm / 2
    x_cropped = []
    y_cropped = []
    for x,y in zip(newlocs_x, newlocs_y):
        if (x >= crop_minx) and (x <= crop_maxx) and (y >= crop_miny) and (y <= crop_maxy):
            x_cropped.append(x)
            y_cropped.append(y)
    normalised_x = (np.array(x_cropped) - np.array(x_cropped).min()) / np.array(x_cropped).max()
    normalised_x = normalised_x / normalised_x.max()
    normalised_y = (np.array(y_cropped) - np.array(y_cropped).min()) / np.array(y_cropped).max()
    normalised_y = normalised_y / normalised_y.max()
    sample, experiment = generate_virtual_sample(
        structure=None,
        particle_positions=(normalised_x, normalised_y),
        random_seed=random_seed
    )
    experiment.clear_structure()
    experiment.remove_probes()
    experiment.clear_labelled_structure()
    experiment.clear_virtual_sample()
    list_of_positions = [ [x,y,z] for x,y,z in zip(normalised_x, normalised_y, np.zeros_like(normalised_x))]
    experiment.set_virtualsample_params(
        sample_dimensions=(crop_size_nm, crop_size_nm, 100),
        particle_positions=list_of_positions
    )
    experiment.add_modality("SMLM", modality_template="SMLM")
    experiment.build(modules=["coordinate_field", "imager",])
    experiment.update_modality(modality_name="SMLM",lateral_resolution_nm = precision_nm, simulate_localistations=False, pixelsize_nm=pixelsize, psf_voxel_nm=voxelsize)
    experiment.set_modality_acq(modality_name="SMLM", exp_time=1)
    #images = {}
    images, noiseless = experiment.run_simulation(modality="SMLM")
    return list_of_positions, images, experiment

FOV_nm = 4000
smlm_pixelsize = 10
list_of_positions, rendered_smlm, smlm_experiment = render_from_localisations(
    smlm_experimental_locs,
    crop_size_nm = FOV_nm,
    centery = yrange*0.7,
    centerx = xrange*0.7,
    precision_nm=loc_prec,
    pixelsize=smlm_pixelsize,
    voxelsize=smlm_pixelsize,
    random_seed=random_seed
    )

# parameters for simulation
structure = "7R5K"
# the SMLM data of the reference dataset label Nup96 with a SNAP-tag
probe_template = "SNAP-tag"
probe_target_type = "Sequence"
probe_target_value = "ELAVGSL" # Sequence in the C-terminal of Nup96
# Published labelling efficiency (Thevathasan et al. 2019), as in archived/npc_panel.py
snap_labelling_efficiency = 0.58  # Nup96-SNAP-tag (SMLM)
modalities = ["SMLM", ]

# Prepare experiment object
_1, _2, experiment = experiments.image_vsample(
    structure=structure,
    probe_template=probe_template,
    probe_target_type=probe_target_type,
    probe_target_value=probe_target_value,
    labelling_efficiency=snap_labelling_efficiency,
    multimodal=modalities,
    random_rotations=True,  # random in-plane rotation, as in archived/npc_panel.py
    SMLM={"exp_time": 0.0002},
    clear_experiment=True,
    run_simulation=False,
    random_seed=random_seed
)
results_directory = os.path.join(experiment.output_directory, experiment.date_as_string + 'ed_fig3_smlm')
os.makedirs(results_directory, exist_ok=True)
output_prefix = os.path.join(results_directory, experiment.date_as_string + 'ed_fig3_smlm')

experimental_img = np.array(rendered_smlm["SMLM"]["ch0"][0], dtype=int)
background = 0
sigma = 5
min_distance = 10*smlm_pixelsize
threshold = 0.01

# Use experimental image for positioning
experiment.use_image_for_positioning(
    img=experimental_img,
    mode="localmaxima",
    sigma=sigma,
    background=background,
    threshold=threshold,
    pixelsize=smlm_pixelsize,
    min_distance=min_distance)

# Run simulation
# localisations displaced by the dataset precision, rendered with the same
# kernel as the experimental localisations
experiment.update_modality(
    modality_name="SMLM",
    simulate_localistations=True,
    lateral_precision=np.mean(smlm_experimental_locs.locprecnm),
    axial_precision=np.mean(smlm_experimental_locs.locprecnm),
    rendering_kernel_nm=loc_prec,
    pixelsize_nm=smlm_pixelsize,
    psf_voxel_nm=smlm_pixelsize,
)
experiment.set_modality_acq(modality_name="SMLM", exp_time=0.0002)
images, noiselsess = experiment.run_simulation()


# Analyse images: fit circles
# expected parameters of objects
expected_min_radius = 40  # in nanometers
expected_MAX_radius = 70  # in nanometers
min_radius_px = expected_min_radius / smlm_pixelsize
MAX_radius_px = expected_MAX_radius / smlm_pixelsize
minRadius_round = np.ceil(min_radius_px).astype('int64')
maxRadius_round = np.ceil(MAX_radius_px).astype('int64')
minDist = minRadius_round
HCparams = dict(dp=1, minDist=maxRadius_round, 
        param1=1, param2=7, minRadius=minRadius_round, maxRadius=maxRadius_round)
if images["SMLM"]["ch0"][0].min() < 0:
    images["SMLM"]["ch0"][0] += -images["SMLM"]["ch0"][0].min()

#### Simulated Data
circles_sim, img_blurred_sim, c_params_sim = metrics.get_circles(blur_px=1, img=images["SMLM"]["ch0"][0].astype(np.uint8), **HCparams)
radii_simulated= []
for (x, y, r) in circles_sim[0]:
    radii_simulated.append((r*smlm_pixelsize))

#### Experimental Data
circles_exp, img_blurred_exp, c_params_exp = metrics.get_circles(blur_px=1, img=experimental_img, **HCparams)
radii_experimental = []
for (x, y, r) in circles_exp[0]:
    radii_experimental.append((r*smlm_pixelsize))

# Measurements table and summary
method = f"native {smlm_pixelsize} nm/px"
measurements = [dict(image="Experimental", measure="circle radius", method=method, value_nm=r) for r in radii_experimental]
measurements += [dict(image="Simulated", measure="circle radius", method=method, value_nm=r) for r in radii_simulated]
measurements = pd.DataFrame(measurements, columns=["image", "measure", "method", "value_nm"])
measurements.to_csv(output_prefix + '_measurements.csv', index=False)
print(measurements.groupby(["measure", "method", "image"]).value_nm.describe()[["count", "25%", "50%", "75%"]])

# Experimental crop and simulated image shown in the figure
for name, img in [("experimental", experimental_img), ("simulated", images["SMLM"]["ch0"][0])]:
    tif.imwrite(f"{output_prefix}_{name}.tif", np.asarray(img, dtype=np.float32),
                imagej=True, resolution=(1000 / smlm_pixelsize, 1000 / smlm_pixelsize), metadata={"unit": "um"})

# Plot experimental vs simulated image

plt.rcParams['figure.figsize'] = [15, 5]

fig, axs = plt.subplots(1, 3)
axs[0].imshow(experimental_img, cmap="grey")
axs[0].set_title("Experimental example SMLM")
axs[1].imshow(images["SMLM"]["ch0"][0], cmap="grey")
axs[1].set_title("VLab4Mic simulated image SMLM")

df = pd.DataFrame({
    'value': np.concatenate([radii_experimental, radii_simulated]),
    'Condition': ['Experimental'] * len(radii_experimental) + ['Simulated'] * len(radii_simulated)
})
sns.histplot(data=df, x="value", hue="Condition", binrange=[40,70], bins=15, kde=True, ax=axs[2], common_norm=True)
plt.xlabel("Radius of circle fit (nm)")

length_nm = 1000
nm = 1e-09
pixelsize = (experiment.imaging_modalities["SMLM"]["detector"]["scale"] / nm) * experiment.imaging_modalities["SMLM"]["detector"]["pixelsize"]
pixelsize = np.ceil(pixelsize)
length_px = length_nm / pixelsize
hight_px = length_px / 10


fontprops = fm.FontProperties(size=20)
scalebar = AnchoredSizeBar(axs[1].transData,
                           length_px, '1 µm', 'lower right', 
                           pad=2,
                           color='white',
                           frameon=False,
                           size_vertical=5,
                           fontproperties=fontprops)
axs[1].add_artist(scalebar)
# remove axis ticks
axs[0].set_xticks([])
axs[0].set_yticks([])
axs[1].set_xticks([])
axs[1].set_yticks([])
plt.tight_layout()

# save figure
filename = output_prefix + '.png'
fig.savefig(filename, dpi=300, bbox_inches='tight')
plt.close()

# Intensity histograms of the two images of the figure. Each image minus its background
# (its minimum pixel value, so the histograms start at 0), drawn up to its 99.9th
# percentile: a few brighter pixels (e.g. repeated blinking in SMLM) would stretch the axis.
# Last panel: both images divided by their 99.9th percentile, to compare the shapes
# the simulated image must not have negative pixels
simulated = np.asarray(images["SMLM"]["ch0"][0])
if simulated.min() < 0:
    raise ValueError(f"Simulated image has {np.sum(simulated < 0)} negative pixels (min {simulated.min():.1f})")
fig, axs = plt.subplots(1, 3, figsize=(15, 4))
normalised = {}
histograms = []  # data of the histograms, saved as csv
summary = []
for ax, img, title in [(axs[0], experimental_img, "Experimental (crop)"),
                       (axs[1], images["SMLM"]["ch0"][0], "VLab4Mic simulated")]:
    img = np.asarray(img, dtype=float)
    img_background = img.min()
    values = np.ravel(img) - img_background
    upper = np.percentile(values, 99.9)
    counts, edges, _ = ax.hist(values, bins=100, range=(0, upper))
    histograms.append(pd.DataFrame(dict(image=title, histogram="intensity above background (counts)",
                                        bin_start=edges[:-1], bin_end=edges[1:], value=counts)))
    summary.append(dict(image=title, n_pixels=values.size, background=img_background, percentile_99_9=upper,
                        max_above_background=values.max(), pixels_above_percentile=np.sum(values > upper)))
    ax.set_yscale("log")
    ax.set_title(f"{title}\n{np.sum(values > upper)} pixels above {upper:.0f} not shown (max {values.max():.0f})")
    ax.set_xlabel("Intensity above background (counts)")
    ax.set_ylabel("Number of pixels")
    print(f"{title}: background {img_background:.0f}, 99.9th percentile {upper:.0f}, "
          f"max {values.max():.0f} counts above background")
    normalised[title] = values / upper
bin_edges = np.linspace(0, 1, 101)
for title, values in normalised.items():
    density, edges, _ = axs[2].hist(values, bins=bin_edges, density=True, histtype="step", linewidth=1.5, label=title)
    histograms.append(pd.DataFrame(dict(image=title, histogram="density, normalised to the 99.9th percentile",
                                        bin_start=edges[:-1], bin_end=edges[1:], value=density)))
axs[2].set_yscale("log")
axs[2].set_title("Normalised to the 99.9th percentile")
axs[2].set_xlabel("Intensity above background / 99.9th percentile")
axs[2].set_ylabel("Density")
axs[2].legend()
fig.tight_layout()
fig.savefig(output_prefix + '_intensity_histograms.png', dpi=300, bbox_inches='tight')
plt.close(fig)
pd.concat(histograms).to_csv(output_prefix + '_intensity_histograms.csv', index=False)
pd.DataFrame(summary).to_csv(output_prefix + '_intensity_histograms_summary.csv', index=False)
