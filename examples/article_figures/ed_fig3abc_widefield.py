"""Widefield column of Extended Data Fig. 3a/b/c: NPCs placed at the local maxima of an experimental widefield image.

This script makes the widefield experimental and simulated images that
ed_fig3abc_quantifications.py assembles into Extended Data Fig. 3 (a: images,
b: intensity histograms, c: cumulative distributions and Wasserstein W1 distance).

What it does
- Downloads the experimental widefield image of Nup96-GFP from Thevathasan et al. 2019
  (BioImage Archive S-BIAD8, Gallery Fig 1/Widefield/GFP_Gallery-Widefield_190124_1.tif)
  and keeps a crop of 60 x 60 pixels (6 µm at 100 nm per pixel) centred at pixel
  (238, 234), inside the nucleus.
- Downloads the 2D SMLM localisations of the same study
  (dSTORM2D/SNAP_Gallery-STORM-2D_181214_1_sml.csv, first localisation of each
  group only); the mean fitted PSF width (PSFxnm) becomes the widefield PSF sigma.
- Detects local maxima in the crop (background: crop minimum, Gaussian smoothing
  sigma 0.5 px, threshold 2000, minimum distance 100 nm) and places one NPC at each.
- NPC model: PDB 7R5K, labelled at the Nup96 C-terminus (sequence ELAVGSL) with the
  anti-GFP nanobody template ("GFP_w_nanobody", degree of labelling 2) at a labelling
  efficiency of 0.613, random in-plane rotation, random seed 24.
- Simulates widefield with pixel size 100 nm and detection efficiency (binomial p) 0.8.
  The camera baseline is the background of the experimental crop (5th percentile of
  the smoothed image) and the read noise its background noise. The simulation is run
  twice: the exposure time (first 10 ms) is scaled so that the median NPC intensity
  matches the experimental one.
- Side analyses, not part of Extended Data Fig. 3: circle fits (radius 40-70 nm) at the
  native pixel size and after upsampling to 15 nm, and the apparent blob size (FWHM of
  a 2D Gaussian fitted around each NPC position) with a one- vs two-component
  Gaussian mixture fit.
- Computes per-image intensity histograms (minimum subtracted, up to the 99.9th
  percentile, and normalised to it) as a quick check; the histograms of the figure are
  recomputed by ed_fig3abc_quantifications.py from the saved TIFF files.

How to run
    python ed_fig3abc_widefield.py
Run the five method scripts (ed_fig3abc_widefield.py, ed_fig3abc_confocal.py,
ed_fig3abc_airyscan.py, ed_fig3abc_sted.py, ed_fig3abc_smlm.py) in any order, one
at a time, then ed_fig3abc_quantifications.py, which reads the TIFF files below.
Needs an internet connection to download the experimental image and localisations.

Runtime and memory
The simulation runs twice and is memory hungry (several GB). Do not run several of
these scripts in parallel.

Outputs, in YYYYMMDD_ed_fig3_widefield/ of the VLab4Mic output directory (~/vlab4mic_outputs,
or VLAB4MIC_OUTPUT_DIR if set); every file name starts with YYYYMMDD_ed_fig3_widefield
- _experimental.tif, _simulated.tif: experimental crop and simulated image (float32,
  ImageJ TIFF with the pixel size), the inputs of ed_fig3abc_quantifications.py
- _measurements.csv, _fwhm_bimodal_fit.csv, _circle_fit_failures.csv (if any) and
  YYYYMMDD_ed_fig3_widefield.png: circle radii and blob sizes, with the images side by side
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
from scipy import ndimage
from scipy.stats import norm
from scipy.optimize import curve_fit
from sklearn.mixture import GaussianMixture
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
modalities = ["Widefield", ]

# fetch experimental image from URL
Widefield_example = "https://ftp.ebi.ac.uk/biostudies/fire/S-BIAD/S-BIAD0-99/S-BIAD8/Files/Library/Gallery%20Fig%201/Widefield/GFP_Gallery-Widefield_190124_1.tif"
print("Downloading experimental image from Thevathasan et al. 2019")
print("#### If you find this image useful, please consider citing: ####")
print("Jervis Vermal Thevathasan, Maurice Kahnwald, Konstanty Cieśliński, Philipp Hoess, Sudheer Kumar Peneti, Manuel Reitberger, Daniel Heid, Krishna Chaitanya Kasuba, Sarah Janice Hoerner, Yiming Li, Yu-Le Wu, Markus Mund, Ulf Matti, Pedro Matos Pereira, Ricardo Henriques, Bianca Nijmeijer, Moritz Kueblbeck, Vilma Jimenez Sabinina, Jan Ellenberg & Jonas Ries (2019). Nuclear pores as versatile reference standards for quantitative superresolution microscopy . BioStudies, S-BIAD8. Retrieved from https://www.ebi.ac.uk/biostudies/BioImages/studies/S-BIAD8")
print("########")
resp = requests.get(Widefield_example)
img_tif = tif.imread(io.BytesIO(resp.content))
# SMLM localisations of the same study: their fitted PSF sets the Widefield resolution
smlm_experimental_path = "https://ftp.ebi.ac.uk/biostudies/fire/S-BIAD/S-BIAD0-99/S-BIAD8/Files/Library/Gallery%20Fig%201/dSTORM2D/SNAP_Gallery-STORM-2D_181214_1_sml.csv"
localisations_all = pd.read_csv(smlm_experimental_path)
smlm_experimental_locs = localisations_all[localisations_all.numberInGroup == 1]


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
results_directory = os.path.join(experiment.output_directory, experiment.date_as_string + 'ed_fig3_widefield')
os.makedirs(results_directory, exist_ok=True)
output_prefix = os.path.join(results_directory, experiment.date_as_string + 'ed_fig3_widefield')

# Get a crop of the experimental image to reduce the field of view
experimental_img = np.array(img_tif, dtype=int)
pixelsize = 100 # in nm
halfpatch = 30 # same field of view as STED (6 µm)
# crop inside the nucleus with the lowest out-of-focus background relative to the NPC signal
centery, centerx = 238, 234
experimental_img_processed = experimental_img[centery-halfpatch:centery+halfpatch, centerx-halfpatch:centerx+halfpatch]
# background: minimum of the crop; pixel size from the experimental image metadata
background = experimental_img_processed.min() # background level
min_distance = 1*pixelsize # in physical size, in nm
min_distance_px = int(np.ceil(min_distance / pixelsize))

# parameters for spot detection (maxima at the image edges excluded): sigma of archived/npc_panel.py;
# threshold in the gap between the maxima of the background (< 500 counts above the crop
# minimum) and the NPC blobs (> 3500)
sigma = 0.5 # in pixels
threshold = 2000

# Analyse images: fit circles
# expected parameters of objects
expected_min_radius = 40  # in nanometers
expected_MAX_radius = 70  # in nanometers

def to_uint8(img):
    """Image scaled from its minimum to its maximum onto 0-255, as uint8, for the circle fit.

    Casting 16-bit data to uint8 directly would wrap values modulo 256.
    """
    img = np.asarray(img, dtype=float)
    img = img - img.min()
    return np.uint8(img / img.max() * 255) if img.max() > 0 else np.uint8(img)

circle_fit_failures = []

def fit_circles(img, pixelsize, image_label, method):
    """Circles (x, y, r in pixels of img) found in img; None if none, and the settings
    are recorded in circle_fit_failures."""
    minRadius_round = np.ceil(expected_min_radius / pixelsize).astype('int64')
    maxRadius_round = np.ceil(expected_MAX_radius / pixelsize).astype('int64')
    HCparams = dict(dp=1, minDist=maxRadius_round,
            param1=10, param2=7, minRadius=minRadius_round, maxRadius=maxRadius_round)
    failure = dict(image=image_label, method=method, pixelsize_nm=pixelsize, **HCparams)
    if maxRadius_round <= minRadius_round:
        # expected radii within one pixel: cv2.HoughCircles would replace maxRadius by
        # minRadius + 2 and return circles outside the expected range
        circle_fit_failures.append(dict(failure, reason="radius range within one pixel"))
        return None
    circles, _, _ = metrics.get_circles(to_uint8(img), **HCparams)
    try:
        return np.asarray(circles[0])
    except TypeError:  # get_circles returns None when no circle is found
        circle_fit_failures.append(dict(failure, reason="no circles found"))
        return None

def upsample(img):
    """img resampled (cubic spline) from pixelsize to upsampled_pixelsize."""
    return ndimage.zoom(np.asarray(img, dtype=float), pixelsize / upsampled_pixelsize, order=3)

#### Circle fit at the native pixel size, and on images upsampled to the STED pixel size
upsampled_pixelsize = 15 # in nm
native_method = f"native {pixelsize} nm/px"
upsampled_method = f"upsampled {upsampled_pixelsize} nm/px"
radii = {}

def fit_both(img, image_label):
    """Radii (nm) of the circles of the native and upsampled fits, stored in radii."""
    for method, fit_img, fit_pixelsize in [(native_method, img, pixelsize),
                                           (upsampled_method, upsample(img), upsampled_pixelsize)]:
        circles = fit_circles(fit_img, fit_pixelsize, image_label, method)
        radii[(image_label, method)] = [] if circles is None else list(circles[:, 2] * fit_pixelsize)

#### 2D Gaussian fit around each local maximum: blob size
# window: ring radius + 2 PSF standard deviations
blob_half_window_nm = 300

def gaussian_2d(xy, amplitude, x0, y0, s, offset):
    """Isotropic 2D Gaussian with offset at the (x, y) grid xy, flattened for curve_fit."""
    x, y = xy
    return (amplitude * np.exp(-((x - x0)**2 + (y - y0)**2) / (2 * s**2)) + offset).ravel()

def blob_gaussian_fwhms(img, peaks, pixelsize, half_nm=blob_half_window_nm):
    """FWHM (nm) of each blob from a fit of a 2D Gaussian (isotropic, with offset) to the
    window of half_nm around the peak. Blobs at the image edge, fits that do not converge,
    and fits centred more than 2 pixels from the peak or wider than the window are skipped."""
    img = np.asarray(img, dtype=float)
    half = int(round(half_nm / pixelsize))
    y, x = np.mgrid[-half:half+1, -half:half+1]
    widths = []
    for row, col in peaks:
        if row - half < 0 or col - half < 0 or row + half + 1 > img.shape[0] or col + half + 1 > img.shape[1]:
            continue
        win = img[row-half:row+half+1, col-half:col+half+1]
        p0 = [win.max() - win.min(), 0, 0, 1.5, win.min()]
        try:
            (amplitude, x0, y0, s, offset), _ = curve_fit(gaussian_2d, (x, y), win.ravel(), p0=p0, maxfev=2000)
        except RuntimeError:
            continue
        if amplitude > 0 and abs(x0) < 2 and abs(y0) < 2 and 0.3 < abs(s) < half:
            widths.append(2 * np.sqrt(2 * np.log(2)) * abs(s) * pixelsize)
    return widths

#### Positions of the NPCs: local maxima of the experimental image
peaks_exp, _ = metrics.local_maxima_positions(
    experimental_img_processed, min_distance=min_distance_px,
    threshold=threshold, background=background, sigma=sigma)
print(f"{len(peaks_exp)} NPCs placed at the local maxima of the experimental image")

image_size_nm = np.array(experimental_img_processed.shape) * pixelsize
xyz_relative = metrics.pixel_positions_to_relative(
    peaks_exp, image_sizes=image_size_nm, pixelsize=pixelsize, elevation_img=None)
experiment.set_virtualsample_params(
    sample_dimensions=[image_size_nm[0], image_size_nm[1], 100],
    particle_positions=xyz_relative,
    number_of_particles=len(xyz_relative),
    random_orientations=False,
    random_placing=False,
    minimal_distance=min_distance)
experiment.build(modules=["coordinate_field", "imager"])

# Run simulation
## Pixel size matches Thevathasan et al. 2019; the PSF sigma is the mean fitted PSF width
## of their SMLM localisations, and the camera and exposure settings are fitted below
widefield_lateral_resolution_nm = np.mean(smlm_experimental_locs.PSFxnm)
experiment.update_modality(
    modality_name="Widefield",
    lateral_resolution_nm=widefield_lateral_resolution_nm,
    pixelsize_nm=100)

def intensities(img):
    """Background (5th percentile of the smoothed image), NPC intensity above it (median over the
    NPC positions of the maximum of the 3x3 smoothed pixels) and background noise SD (residual of
    the smoothing in the lowest quarter of pixels)."""
    img = np.asarray(img, dtype=float)
    smoothed = ndimage.gaussian_filter(img, 1)
    img_background = np.percentile(smoothed, 5)
    local_max = ndimage.maximum_filter(smoothed, size=3)
    npc_intensity = np.median(local_max[peaks_exp[:, 0], peaks_exp[:, 1]]) - img_background
    noise = np.std((img - smoothed)[smoothed <= np.percentile(smoothed, 25)])
    return img_background, npc_intensity, noise

## camera parameters from the experimental image: baselevel = its background,
## read noise = its background noise
background_exp, npc_intensity_exp, noise_exp = intensities(experimental_img_processed)
noise_model = experiment.imager.modalities["Widefield"]["detector"]["noise_model"]
noise_model["binomial"]["p"] = 0.8
noise_model["baselevel"]["bl"] = background_exp
noise_model["gaussian"]["sigma"] = noise_exp
## exposure time matching the NPC intensity (proportional to it), scaled from a first simulation
exp_time = 0.01
experiment.set_modality_acq(modality_name="Widefield", exp_time=exp_time)
images, _ = experiment.run_simulation()
exp_time *= npc_intensity_exp / intensities(images["Widefield"]["ch0"][0])[1]
experiment.set_modality_acq(modality_name="Widefield", exp_time=exp_time)
images, _ = experiment.run_simulation()
print("Background, NPC intensity, noise SD: experimental %.0f, %.0f, %.0f; simulated %.0f, %.0f, %.0f "
      "(exposure time %.4f s)" % (background_exp, npc_intensity_exp, noise_exp,
                                  *intensities(images["Widefield"]["ch0"][0]), exp_time))

simulated_img = images["Widefield"]["ch0"][0]

#### Circle fit of the experimental and simulated images
fit_both(experimental_img_processed, "Experimental")
fit_both(simulated_img, "Simulated")

if circle_fit_failures:
    circle_fit_failures = pd.DataFrame(circle_fit_failures)
    print("No circles found with these parameters:")
    print(circle_fit_failures.to_string(index=False))
    circle_fit_failures.to_csv(output_prefix + '_circle_fit_failures.csv', index=False)

#### Apparent blob size: FWHM of a 2D Gaussian fitted around each NPC position
# simulated image: blobs at the positions where the NPCs were placed
gaussian_fwhm_experimental = blob_gaussian_fwhms(experimental_img_processed, peaks_exp, pixelsize)
gaussian_fwhm_simulated = blob_gaussian_fwhms(simulated_img, peaks_exp, pixelsize)

def bimodal(values):
    """Two-component Gaussian mixture of values, and the BIC difference to a single Gaussian."""
    values = np.asarray(values).reshape(-1, 1)
    gmm = {k: GaussianMixture(n_components=k, random_state=random_seed, n_init=5).fit(values) for k in (1, 2)}
    delta_bic = gmm[2].bic(values) - gmm[1].bic(values)
    order = np.argsort(gmm[2].means_.ravel())
    return pd.DataFrame(dict(
        component=[1, 2],
        mean_nm=gmm[2].means_.ravel()[order],
        sd_nm=np.sqrt(gmm[2].covariances_.ravel())[order],
        weight=gmm[2].weights_[order],
        delta_bic_2_minus_1=delta_bic))

# Bimodal fit of the experimental and simulated blob size, compared to a single Gaussian
gaussian_fwhms = {"Experimental": gaussian_fwhm_experimental, "Simulated": gaussian_fwhm_simulated}
bimodal_fits = {image_label: bimodal(values) for image_label, values in gaussian_fwhms.items()}
bimodal_fit = pd.concat(bimodal_fits, names=["image"]).reset_index(level=0)
bimodal_fit.to_csv(output_prefix + '_fwhm_bimodal_fit.csv', index=False)
print("Bimodal fit of the blob FWHM")
print(bimodal_fit.round(2).to_string(index=False))

# Measurements table and summary
measurements = [dict(image=image_label, measure="circle radius", method=method, value_nm=r)
                for (image_label, method), values in radii.items() for r in values]
for image_label, values in [("Experimental", gaussian_fwhm_experimental), ("Simulated", gaussian_fwhm_simulated)]:
    measurements += [dict(image=image_label, measure="blob FWHM", method="gaussian fit", value_nm=w) for w in values]
measurements = pd.DataFrame(measurements, columns=["image", "measure", "method", "value_nm"])
measurements.to_csv(output_prefix + '_measurements.csv', index=False)
print(measurements.groupby(["measure", "method", "image"]).value_nm.describe()[["count", "25%", "50%", "75%"]])

# Experimental crop and simulated image shown in the figure
for name, img in [("experimental", experimental_img_processed), ("simulated", simulated_img)]:
    tif.imwrite(f"{output_prefix}_{name}.tif", np.asarray(img, dtype=np.float32),
                imagej=True, resolution=(1000 / pixelsize, 1000 / pixelsize), metadata={"unit": "um"})

# Plot experimental vs simulated image

plt.rcParams['figure.figsize'] = [20, 5]

fig, axs = plt.subplots(1, 4)
axs[0].imshow(experimental_img_processed, cmap="grey")
axs[0].set_title("Modified from Thevathasan et al. 2019. Nature Methods.")
axs[1].imshow(simulated_img, cmap="grey")
axs[1].set_title("VLab4Mic simulated image")

df = measurements[measurements.measure == "circle radius"].copy()
df['Condition'] = df.image + " (" + df.method + ")"
if len(df):
    sns.histplot(data=df, x="value_nm", hue="Condition", binrange=[45,70], bins=15, kde=True, ax=axs[2])
    sns.move_legend(axs[2], "center left")
axs[2].text(0.02, 0.98, f"Expected radius: {expected_min_radius}–{expected_MAX_radius} nm",
            transform=axs[2].transAxes, va="top", ha="left")
axs[2].set_xlabel("Radius of circle fit (nm)")

df = measurements[measurements.measure == "blob FWHM"].rename(columns={"image": "Condition"})
bin_edges = np.histogram_bin_edges(df.value_nm, bins=20)
condition_colours = dict(zip(gaussian_fwhms, sns.color_palette(n_colors=len(gaussian_fwhms))))
sns.histplot(data=df, x="value_nm", hue="Condition", bins=bin_edges, palette=condition_colours, ax=axs[3])
x = np.linspace(bin_edges[0], bin_edges[-1], 300)
fit_text = []
for image_label, fit in bimodal_fits.items():
    colour = sns.set_hls_values(condition_colours[image_label], l=0.3)  # darker than the bars
    scale = len(gaussian_fwhms[image_label]) * (bin_edges[1] - bin_edges[0])
    components = [c.weight * norm.pdf(x, c.mean_nm, c.sd_nm) * scale for c in fit.itertuples()]
    for component in components:
        axs[3].plot(x, component, color=colour, linestyle="--", linewidth=1)
    axs[3].plot(x, np.sum(components, axis=0), color=colour, linewidth=1.5)
    fit_text.append(f"{image_label}, bimodal fit:\n"
                    + "\n".join(f"μ = {c.mean_nm:.0f} nm, σ = {c.sd_nm:.0f} nm ({c.weight:.0%})" for c in fit.itertuples())
                    + f"\nΔBIC (2 − 1 components) = {fit.delta_bic_2_minus_1.iloc[0]:+.1f}")
axs[3].text(0.98, 0.72, "\n\n".join(fit_text), transform=axs[3].transAxes, va="top", ha="right", fontsize=8)
axs[3].set_title("Blob size: 2D Gaussian fit")
axs[3].set_xlabel("Apparent blob size, FWHM (nm)")

length_px = 1000 / pixelsize  # 1 µm
fontprops = fm.FontProperties(size=20)
scalebar = AnchoredSizeBar(axs[1].transData,
                           length_px, '1 µm', 'lower right',
                           pad=2,
                           color='white',
                           frameon=False,
                           size_vertical=2,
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
simulated = np.asarray(simulated_img)
if simulated.min() < 0:
    raise ValueError(f"Simulated image has {np.sum(simulated < 0)} negative pixels (min {simulated.min():.1f})")
fig, axs = plt.subplots(1, 3, figsize=(15, 4))
normalised = {}
histograms = []  # data of the histograms, saved as csv
summary = []
for ax, img, title in [(axs[0], experimental_img_processed, "Experimental (crop)"),
                       (axs[1], simulated_img, "VLab4Mic simulated")]:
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
