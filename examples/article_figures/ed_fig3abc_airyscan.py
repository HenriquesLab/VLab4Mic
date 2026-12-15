"""Airyscan column of Extended Data Fig. 3a/b/c: NPCs placed at the local maxima of an experimental Airyscan image.

This script makes the Airyscan experimental and simulated images that
ed_fig3abc_quantifications.py assembles into Extended Data Fig. 3 (a: images,
b: intensity histograms, c: cumulative distributions and Wasserstein W1 distance).

What it does
- Downloads the experimental Airyscan image of Nup96-GFP from Thevathasan et al. 2019
  (BioImage Archive S-BIAD8, Gallery Fig 1/Airy/GFP_Gallery-Airy_181122_1.tif)
  and keeps a central crop of 150 x 150 pixels (6 µm at 40 nm per pixel).
- Counts local maxima for a grid of smoothing sigmas (0.5-2 px) and thresholds
  (0-400) as a calibration, then detects local maxima with sigma 1 px, threshold 150
  (above the crop minimum) and minimum distance 40 nm, and places one NPC at each.
- NPC model: PDB 7R5K, labelled at the Nup96 C-terminus (sequence ELAVGSL) with the
  anti-GFP nanobody template ("GFP_w_nanobody", degree of labelling 2) at a labelling
  efficiency of 0.613, random in-plane rotation, random seed 24.
- Simulates Airyscan with a lateral PSF sigma of 60 nm (other PSF values: defaults),
  pixel size 40 nm, exposure time 10 ms, detection efficiency (binomial p) 0.8,
  baseline 600 and Gaussian read noise sigma 25.
- Side analyses, not part of Extended Data Fig. 3: circle fits (radius 40-70 nm) at the
  native pixel size and after upsampling to 15 nm, and the apparent blob size (FWHM of
  a 2D Gaussian fitted around each local maximum) with a one- vs two-component
  Gaussian mixture fit.
- Computes per-image intensity histograms (minimum subtracted, up to the 99.9th
  percentile, and normalised to it) as a quick check; the histograms of the figure are
  recomputed by ed_fig3abc_quantifications.py from the saved TIFF files.

How to run
    python ed_fig3abc_airyscan.py
Run the five method scripts (ed_fig3abc_widefield.py, ed_fig3abc_confocal.py,
ed_fig3abc_airyscan.py, ed_fig3abc_sted.py, ed_fig3abc_smlm.py) in any order, one
at a time, then ed_fig3abc_quantifications.py, which reads the TIFF files below.
Needs an internet connection to download the experimental image.

Runtime and memory
The simulation of the 6 µm field is memory hungry (several GB). Do not run several of
these scripts in parallel.

Outputs, in YYYYMMDD_ed_fig3_airyscan/ of the VLab4Mic output directory (~/vlab4mic_outputs,
or VLAB4MIC_OUTPUT_DIR if set); every file name starts with YYYYMMDD_ed_fig3_airyscan
- _experimental.tif, _simulated.tif: experimental crop and simulated image (float32,
  ImageJ TIFF with the pixel size), the inputs of ed_fig3abc_quantifications.py
- _localmaxima_calibration.csv and .png: number of local maxima per sigma and threshold
- _measurements.csv, _fwhm_bimodal_fit.csv, _circle_fit_failures.csv (if any) and
  YYYYMMDD_ed_fig3_airyscan.png: circle radii and blob sizes, with the images side by side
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
modalities = ["AiryScan", ]

# fetch experimental image from URL
AiryScan_example = "https://ftp.ebi.ac.uk/biostudies/fire/S-BIAD/S-BIAD0-99/S-BIAD8/Files/Library/Gallery%20Fig%201/Airy/GFP_Gallery-Airy_181122_1.tif"
print("Downloading experimental image from Thevathasan et al. 2019")
print("#### If you find this image useful, please consider citing: ####")
print("Jervis Vermal Thevathasan, Maurice Kahnwald, Konstanty Cieśliński, Philipp Hoess, Sudheer Kumar Peneti, Manuel Reitberger, Daniel Heid, Krishna Chaitanya Kasuba, Sarah Janice Hoerner, Yiming Li, Yu-Le Wu, Markus Mund, Ulf Matti, Pedro Matos Pereira, Ricardo Henriques, Bianca Nijmeijer, Moritz Kueblbeck, Vilma Jimenez Sabinina, Jan Ellenberg & Jonas Ries (2019). Nuclear pores as versatile reference standards for quantitative superresolution microscopy . BioStudies, S-BIAD8. Retrieved from https://www.ebi.ac.uk/biostudies/BioImages/studies/S-BIAD8")
print("########")
resp = requests.get(AiryScan_example)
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
results_directory = os.path.join(experiment.output_directory, experiment.date_as_string + 'ed_fig3_airyscan')
os.makedirs(results_directory, exist_ok=True)
output_prefix = os.path.join(results_directory, experiment.date_as_string + 'ed_fig3_airyscan')

# Get a crop of the experimental image to reduce the field of view
experimental_img = np.array(img_tif, dtype=int)
halfpatch = 75 # same field of view as STED (6 µm)
center = int(experimental_img.shape[0]/2)
experimental_img_processed = experimental_img[center-halfpatch:center+halfpatch:,center-halfpatch:center+halfpatch]
# background: minimum of the crop; pixel size from the experimental image metadata
background = experimental_img_processed.min() # background level
pixelsize = 40 # in nm
min_distance = 1*pixelsize # in physical size, in nm
min_distance_px = int(np.ceil(min_distance / pixelsize))

# Calibration of the spot detection: number of local maxima for each sigma and threshold
calibration_sigmas = [0.5, 1, 1.5, 2]
calibration_thresholds = np.arange(0, 425, 25)
calibration = []
for s in calibration_sigmas:
    for t in calibration_thresholds:
        xy, _ = metrics.local_maxima_positions(
            experimental_img_processed, min_distance=min_distance_px,
            threshold=t, background=background, sigma=s)
        calibration.append(dict(sigma=s, threshold=t, n_maxima=len(xy)))
calibration = pd.DataFrame(calibration)
print("Number of local maxima (rows: threshold, columns: sigma)")
print(calibration.pivot(index="threshold", columns="sigma", values="n_maxima"))
calibration.to_csv(output_prefix + '_localmaxima_calibration.csv', index=False)

# parameters for spot detection (local maxima used for the blob size)
# for sigma = 1 the number of maxima is flat for thresholds between 100 and 200
# (noise maxima removed, NPC maxima kept): threshold in the middle of the plateau
sigma = 1 # in pixels
threshold = 150

fig, ax = plt.subplots(figsize=(5, 4))
sns.lineplot(data=calibration, x="threshold", y="n_maxima", hue="sigma", marker="o", palette="viridis", ax=ax)
chosen = calibration[(calibration.sigma == sigma) & (calibration.threshold == threshold)]
ax.scatter(chosen.threshold, chosen.n_maxima, s=150, facecolors="none", edgecolors="red", zorder=3, label="chosen")
ax.set_xlabel("Threshold (counts above background)")
ax.set_ylabel("Number of local maxima")
ax.legend(title="sigma (px)")
fig.tight_layout()
fig.savefig(output_prefix + '_localmaxima_calibration.png', dpi=300, bbox_inches='tight')
plt.close(fig)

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
    """Circles (x, y, r in pixels of img) found in img, and the Hough parameters used.

    The circles are None if none is found, and the settings are then recorded in
    circle_fit_failures."""
    minRadius_round = np.ceil(expected_min_radius / pixelsize).astype('int64')
    maxRadius_round = np.ceil(expected_MAX_radius / pixelsize).astype('int64')
    HCparams = dict(dp=1, minDist=maxRadius_round,
            param1=10, param2=7, minRadius=minRadius_round, maxRadius=maxRadius_round)
    circles, img_blurred, c_params = metrics.get_circles(to_uint8(img), **HCparams)
    try:
        return np.asarray(circles[0]), HCparams
    except TypeError:  # get_circles returns None when no circle is found
        circle_fit_failures.append(dict(image=image_label, method=method, pixelsize_nm=pixelsize, **HCparams))
        return None, HCparams

def upsample(img):
    """img resampled (cubic spline) from pixelsize to upsampled_pixelsize."""
    return ndimage.zoom(np.asarray(img, dtype=float), pixelsize / upsampled_pixelsize, order=3)

#### Circle fit at the native pixel size, and on images upsampled to the STED pixel size
upsampled_pixelsize = 15 # in nm
native_method = f"native {pixelsize} nm/px"
upsampled_method = f"upsampled {upsampled_pixelsize} nm/px"
radii = {}

def fit_both(img, image_label):
    """Circles of the native and upsampled fits, as (row, col, radius) in pixels of img.

    The radii (nm) of each fit are also stored in radii."""
    circles_px = {}
    circles, _ = fit_circles(img, pixelsize, image_label, native_method)
    if circles is not None:
        circles_px[native_method] = np.c_[circles[:, 1], circles[:, 0], circles[:, 2]]
    img_upsampled = upsample(img)
    circles, _ = fit_circles(img_upsampled, upsampled_pixelsize, image_label, upsampled_method)
    if circles is not None:
        # index of the upsampled grid to index of the original grid (ndimage.zoom)
        to_original = (img.shape[0] - 1) / (img_upsampled.shape[0] - 1)
        circles_px[upsampled_method] = np.c_[circles[:, 1] * to_original, circles[:, 0] * to_original,
                                             circles[:, 2] * upsampled_pixelsize / pixelsize]
    for method in (native_method, upsampled_method):
        radii[(image_label, method)] = list(circles_px[method][:, 2] * pixelsize) if method in circles_px else []
    return circles_px

#### Local maxima of the experimental image: positions of the NPCs
peaks_exp, img_pre_exp = metrics.local_maxima_positions(
    experimental_img_processed, min_distance=min_distance_px,
    threshold=threshold, background=background, sigma=sigma)
print(f"{len(peaks_exp)} NPCs placed at the local maxima of the experimental image")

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
## All other parameters are estimations to emulate Thevathasan et al. 2019 AiryScan modality
experiment.update_modality(
    modality_name="AiryScan",
    lateral_resolution_nm=60,
    pixelsize_nm=40)
experiment.set_modality_acq(
    modality_name="AiryScan",
    exp_time=0.01)
experiment.imager.modalities["AiryScan"]["detector"]["noise_model"]["binomial"]["p"] = 0.8
experiment.imager.modalities["AiryScan"]["detector"]["noise_model"]["baselevel"]["bl"] = 600
experiment.imager.modalities["AiryScan"]["detector"]["noise_model"]["gaussian"]["sigma"] = 25
images, noiselsess = experiment.run_simulation()

if images["AiryScan"]["ch0"][0].min() < 0:
    images["AiryScan"]["ch0"][0] += -images["AiryScan"]["ch0"][0].min()
simulated_img = images["AiryScan"]["ch0"][0]
# check that the simulated NPCs are where the experimental ones are, not transposed
smooth_sim, smooth_exp = (ndimage.gaussian_filter(np.asarray(img, dtype=float), sigma).ravel()
                          for img in (simulated_img, experimental_img_processed))
print("Correlation of simulated with experimental image: %.2f (transposed: %.2f)" % (
    np.corrcoef(smooth_sim, smooth_exp)[0, 1],
    np.corrcoef(smooth_sim, ndimage.gaussian_filter(experimental_img_processed.T.astype(float), sigma).ravel())[0, 1]))

#### Circle fit of the experimental and simulated images
circles_exp = fit_both(experimental_img_processed, "Experimental")
circles_sim = fit_both(simulated_img, "Simulated")

if circle_fit_failures:
    circle_fit_failures = pd.DataFrame(circle_fit_failures)
    print("No circles found with these parameters:")
    print(circle_fit_failures.to_string(index=False))
    circle_fit_failures.to_csv(output_prefix + '_circle_fit_failures.csv', index=False)

#### Apparent blob size: FWHM of a 2D Gaussian fitted around each local maximum
# window: ring radius + 2 PSF standard deviations
blob_half_window_nm = 200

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

# simulated intensities are in other units: same threshold relative to the maximum
peaks_sim, img_pre_sim = metrics.local_maxima_positions(
    simulated_img, min_distance=min_distance_px,
    threshold=None, background=simulated_img.min(), sigma=sigma,
    threshold_rel=threshold / img_pre_exp.max())
gaussian_fwhm_experimental = blob_gaussian_fwhms(experimental_img_processed, peaks_exp, pixelsize)
gaussian_fwhm_simulated = blob_gaussian_fwhms(simulated_img, peaks_sim, pixelsize)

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
print(f"Local maxima: experimental {len(peaks_exp)}, simulated {len(peaks_sim)}")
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

length_nm = 1000
nm = 1e-09
pixelsize = (experiment.imaging_modalities["AiryScan"]["detector"]["scale"] / nm) * experiment.imaging_modalities["AiryScan"]["detector"]["pixelsize"]
pixelsize = np.ceil(pixelsize)
length_px = length_nm / pixelsize
hight_px = length_px / 10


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
