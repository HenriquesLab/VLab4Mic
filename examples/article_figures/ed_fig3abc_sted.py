"""STED column of Extended Data Fig. 3a/b/c: NPCs placed at the local maxima of an experimental STED image.

This script makes the STED experimental and simulated images that
ed_fig3abc_quantifications.py assembles into Extended Data Fig. 3 (a: images,
b: intensity histograms, c: cumulative distributions and Wasserstein W1 distance).

What it does
- Downloads the experimental STED image of Nup96-GFP from Thevathasan et al. 2019
  (BioImage Archive S-BIAD8, Gallery Fig 1/STED/GFP_Gallery-STED_181026_1.tif)
  and keeps a central crop of 400 x 400 pixels (6 µm at 15 nm per pixel).
- Detects local maxima in the crop (background 32768, Gaussian smoothing sigma 2 px,
  threshold 4, minimum distance 90 nm) and places one NPC at each maximum.
- NPC model: PDB 7R5K, labelled at the Nup96 C-terminus (sequence ELAVGSL) with the
  anti-GFP nanobody template ("GFP_w_nanobody", degree of labelling 2) at a labelling
  efficiency of 0.613, random in-plane rotation, random seed 24.
- Simulates STED with a PSF sigma of 15 nm lateral and 20 nm axial, PSF voxel 5 nm,
  depth of field 100 nm, pixel size 15 nm, exposure time 0.2 ms and detection
  efficiency (binomial p) 0.7. The PSF stack is cut to +-4 sigma to limit memory.
- Fits circles (Hough transform, radius 40-70 nm) to both images and plots the radii;
  this is a side analysis, not part of Extended Data Fig. 3.
- Computes per-image intensity histograms (minimum subtracted, up to the 99.9th
  percentile, and normalised to it) as a quick check; the histograms of the figure are
  recomputed by ed_fig3abc_quantifications.py from the saved TIFF files.

How to run
    python ed_fig3abc_sted.py
Run the five method scripts (ed_fig3abc_widefield.py, ed_fig3abc_confocal.py,
ed_fig3abc_airyscan.py, ed_fig3abc_sted.py, ed_fig3abc_smlm.py) in any order, one
at a time, then ed_fig3abc_quantifications.py, which reads the TIFF files below.
Needs an internet connection to download the experimental image.

Runtime and memory
The 3D convolution of this 6 µm field needs about 12 GB of RAM or more, even with the
trimmed PSF. Do not run several of these scripts in parallel.

Outputs, in YYYYMMDD_ed_fig3_sted/ of the VLab4Mic output directory (~/vlab4mic_outputs,
or VLAB4MIC_OUTPUT_DIR if set); every file name starts with YYYYMMDD_ed_fig3_sted
- _experimental.tif, _simulated.tif: experimental crop and simulated image (float32,
  ImageJ TIFF with the pixel size), the inputs of ed_fig3abc_quantifications.py
- _measurements.csv and YYYYMMDD_ed_fig3_sted.png: circle-fit radii and the images
  side by side
- _intensity_histograms.png, _intensity_histograms.csv,
  _intensity_histograms_summary.csv: per-image intensity histograms
"""
from vlab4mic import experiments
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

# parameters for simulation
structure = "7R5K"
probe_template = "GFP_w_nanobody"
probe_target_type = "Sequence"
probe_target_value = "ELAVGSL" # Sequence in the C-terminal of Nup96
# Published labelling efficiency (Thevathasan et al. 2019), as in archived/npc_panel.py
gfp_nanobody_labelling_efficiency = 0.613  # Nup96-GFP + anti-GFP nanobody
probe_DoL = 2
modalities = ["STED", ]

# fetch experimental image from URL 
STED_example = "https://ftp.ebi.ac.uk/biostudies/fire/S-BIAD/S-BIAD0-99/S-BIAD8/Files/Library/Gallery%20Fig%201/STED/GFP_Gallery-STED_181026_1.tif"
print("Downloading experimental image from Thevathasan et al. 2019")
print("#### If you find this image useful, please consider citing: ####")
print("Jervis Vermal Thevathasan, Maurice Kahnwald, Konstanty Cieśliński, Philipp Hoess, Sudheer Kumar Peneti, Manuel Reitberger, Daniel Heid, Krishna Chaitanya Kasuba, Sarah Janice Hoerner, Yiming Li, Yu-Le Wu, Markus Mund, Ulf Matti, Pedro Matos Pereira, Ricardo Henriques, Bianca Nijmeijer, Moritz Kueblbeck, Vilma Jimenez Sabinina, Jan Ellenberg & Jonas Ries (2019). Nuclear pores as versatile reference standards for quantitative superresolution microscopy . BioStudies, S-BIAD8. Retrieved from https://www.ebi.ac.uk/biostudies/BioImages/studies/S-BIAD8")
print("########")
resp = requests.get(STED_example)
img_tif = tif.imread(io.BytesIO(resp.content))


# Prepare experiment object
_1, _2, experiment = experiments.image_vsample(
    structure=structure,
    probe_template=probe_template,
    probe_target_type=probe_target_type,
    probe_target_value=probe_target_value,
    probe_DoL=probe_DoL,
    labelling_efficiency=gfp_nanobody_labelling_efficiency,
    multimodal=modalities,
    random_rotations=True,  # random in-plane rotation, as in archived/npc_panel.py
    clear_experiment=True,
    run_simulation=False,
    random_seed=random_seed
)
results_directory = os.path.join(experiment.output_directory, experiment.date_as_string + 'ed_fig3_sted')
os.makedirs(results_directory, exist_ok=True)
output_prefix = os.path.join(results_directory, experiment.date_as_string + 'ed_fig3_sted')

# Get a crop of the experimental image to reduce the field of view
experimental_img = np.array(img_tif, dtype=int)
halfpatch = 200
center = int(experimental_img.shape[0]/2)
experimental_img_processed = experimental_img[center-halfpatch:center+halfpatch:,center-halfpatch:center+halfpatch]
# parameters from experimental image metadata
background = 32768 # background level
pixelsize = 15 # in nm
# parameters for spot detection
sigma = 2 # in pixels
min_distance = 6*pixelsize # in physical size, in nm
threshold = 4

# Use experimental image for positioning
experiment.use_image_for_positioning(
    img=experimental_img_processed,
    mode="localmaxima",
    sigma=sigma,
    background=background,
    threshold=threshold,
    pixelsize=pixelsize,
    min_distance=min_distance)

# Run simulation
## Modality parameter of pixelsize_nm is set to match Thevathasan et al. 2019.
## All other parameters are estimations to emulate Thevathasan et al. 2019 STED modality
psf_voxel_nm = 5
lateral_resolution_nm = 15
axial_resolution_nm = 20
depth_of_field_nm = 100
# The default PSF stack (150x150x150 voxels) sets the size of the 3D FFT
# convolution (~15 GB here). Fit it to +-4 sigma laterally, and axially to the
# projected depth plus 4 sigma, which keeps the image and cuts memory ~3x
lateral_px = 2 * int(np.ceil(4 * lateral_resolution_nm / psf_voxel_nm)) + 1
axial_px = 2 * int(np.ceil((depth_of_field_nm / 2 + 4 * axial_resolution_nm) / psf_voxel_nm)) + 1
experiment.imaging_modalities["STED"]["psf_params"]["shape"] = [lateral_px, lateral_px, axial_px]
experiment.update_modality(
    modality_name="STED",
    lateral_resolution_nm=lateral_resolution_nm,
    axial_resolution_nm=axial_resolution_nm,
    psf_voxel_nm=psf_voxel_nm,
    depth_of_field_nm=depth_of_field_nm,
    pixelsize_nm=15)
experiment.set_modality_acq(
    modality_name="STED",
    exp_time=0.0002)
experiment.imager.modalities["STED"]["detector"]["noise_model"]["binomial"]["p"] = 0.7
images, noiselsess = experiment.run_simulation()

# Analyse images: fit circles
# expected parameters of objects
expected_min_radius = 40  # in nanometers
expected_MAX_radius = 70  # in nanometers
min_radius_px = expected_min_radius / pixelsize
MAX_radius_px = expected_MAX_radius / pixelsize
minRadius_round = np.ceil(min_radius_px).astype('int64')
maxRadius_round = np.ceil(MAX_radius_px).astype('int64')
minDist = minRadius_round

if images["STED"]["ch0"][0].min() < 0:
    images["STED"]["ch0"][0] += -images["STED"]["ch0"][0].min()

def to_uint8(img):
    """Image scaled from its minimum to its maximum onto 0-255, as uint8, for the circle fit.

    Casting 16-bit data to uint8 directly would wrap values modulo 256.
    """
    img = np.asarray(img, dtype=float)
    img = img - img.min()
    return np.uint8(img / img.max() * 255) if img.max() > 0 else np.uint8(img)

#### Simulated Data
HCparams = dict(dp=1, minDist=maxRadius_round, 
        param1=10, param2=7, minRadius=minRadius_round, maxRadius=maxRadius_round)
circles_sim, img_blurred_sim, c_params_sim = metrics.get_circles(to_uint8(images["STED"]["ch0"][0]), **HCparams)
radii_simulated= []
for (x, y, r) in circles_sim[0]:
    radii_simulated.append((r*pixelsize))

#### Experimental Data
circles_exp, img_blurred_exp, c_params_exp = metrics.get_circles(to_uint8(experimental_img_processed), **HCparams)
radii_experimental = []
for (x, y, r) in circles_exp[0]:
    radii_experimental.append((r*pixelsize))

# Measurements table and summary
method = f"native {pixelsize} nm/px"
measurements = [dict(image="Experimental", measure="circle radius", method=method, value_nm=r) for r in radii_experimental]
measurements += [dict(image="Simulated", measure="circle radius", method=method, value_nm=r) for r in radii_simulated]
measurements = pd.DataFrame(measurements, columns=["image", "measure", "method", "value_nm"])
measurements.to_csv(output_prefix + '_measurements.csv', index=False)
print(measurements.groupby(["measure", "method", "image"]).value_nm.describe()[["count", "25%", "50%", "75%"]])

# Experimental crop and simulated image shown in the figure
for name, img in [("experimental", experimental_img_processed), ("simulated", images["STED"]["ch0"][0])]:
    tif.imwrite(f"{output_prefix}_{name}.tif", np.asarray(img, dtype=np.float32),
                imagej=True, resolution=(1000 / pixelsize, 1000 / pixelsize), metadata={"unit": "um"})

# Plot experimental vs simulated image

plt.rcParams['figure.figsize'] = [15, 5]

fig, axs = plt.subplots(1, 3)
axs[0].imshow(experimental_img_processed, cmap="grey")
axs[0].set_title("Modified from Thevathasan et al. 2019. Nature Methods.")
axs[1].imshow(images["STED"]["ch0"][0], cmap="grey")
axs[1].set_title("VLab4Mic simulated image")

df = pd.DataFrame({
    'value': np.concatenate([radii_experimental, radii_simulated]),
    'Condition': ['Experimental'] * len(radii_experimental) + ['Simulated'] * len(radii_simulated)
})
sns.histplot(data=df, x="value", hue="Condition", binrange=[45,70], bins=15, kde=True, ax=axs[2])
plt.xlabel("Radius of circle fit (nm)")

length_nm = 1000
nm = 1e-09
pixelsize = (experiment.imaging_modalities["STED"]["detector"]["scale"] / nm) * experiment.imaging_modalities["STED"]["detector"]["pixelsize"]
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
simulated = np.asarray(images["STED"]["ch0"][0])
if simulated.min() < 0:
    raise ValueError(f"Simulated image has {np.sum(simulated < 0)} negative pixels (min {simulated.min():.1f})")
fig, axs = plt.subplots(1, 3, figsize=(15, 4))
normalised = {}
histograms = []  # data of the histograms, saved as csv
summary = []
for ax, img, title in [(axs[0], experimental_img_processed, "Experimental (crop)"),
                       (axs[1], images["STED"]["ch0"][0], "VLab4Mic simulated")]:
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
