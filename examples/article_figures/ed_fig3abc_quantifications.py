"""Extended Data Fig. 3a/b/c: experimental and simulated NPC images across five imaging methods, their intensity histograms and W1 distances.

Assembles the figure from the TIFF files written by the five method scripts
(ed_fig3abc_widefield.py, ed_fig3abc_confocal.py, ed_fig3abc_airyscan.py,
ed_fig3abc_sted.py, ed_fig3abc_smlm.py). No simulation is run here.

Panels, one column per method (Widefield, Confocal, Airyscan, STED, SMLM)
- a: 1.5 µm crops of the experimental (top) and simulated (bottom) images, each
  minus its minimum and divided by the 99.9th percentile of the whole image, with
  values above it set to 1; scale bar 500 nm. Crop starts are fixed for Widefield,
  STED and SMLM (crop_starts_nm) and centred otherwise.
- b: normalised intensity histograms (density, log scale) of the whole saved images:
  each image minus its minimum, divided by its 99.9th percentile, with bins up to
  that percentile (pixels above it are left out of the histogram).
- c: cumulative distributions of the same values, with pixels above the 99.9th
  percentile set to 1; the shaded area between them is the Wasserstein distance W1
  (scipy.stats.wasserstein_distance), printed in b and c.

How to run
    python ed_fig3abc_quantifications.py [data folder ...]
Run after the five method scripts. Without arguments, the most recent
YYYYMMDD_ed_fig3_<method> folder (method: widefield, confocal, airyscan, sted, smlm)
of each method that holds both _experimental.tif and _simulated.tif is used, from the
VLab4Mic output directory (~/vlab4mic_outputs, or VLAB4MIC_OUTPUT_DIR if set).
Folders given as arguments are used in the order given. Light on memory and quick (seconds).

Outputs, in ed_fig3_quantifications/ of the VLab4Mic output directory
- ed_fig3abc_images_intensity_histograms_distances.png and .pdf: the figure
- ed_fig3_intensity_histograms_distances.csv: W1 per method
- per method: <folder>_intensity_histograms_aligned_bins.csv,
  <folder>_intensity_histograms_aligned_bins_summary.csv and
  <folder>_intensity_histogram_distances.csv
- raw_data/: copies of the TIFF files used
"""
import os
import sys
import glob
import shutil
import numpy as np
import pandas as pd
import tifffile as tif
import matplotlib.pyplot as plt
from scipy.stats import wasserstein_distance
from mpl_toolkits.axes_grid1.anchored_artists import AnchoredSizeBar
from matplotlib.textpath import TextPath
from matplotlib.font_manager import FontProperties
from matplotlib.transforms import offset_copy

vlab4mic_outputs = os.environ.get("VLAB4MIC_OUTPUT_DIR", os.path.join(os.path.expanduser("~"), "vlab4mic_outputs"))
default_modalities = ["widefield", "confocal", "airyscan", "sted", "smlm"]  # order of archived/npc_panel.py
modality_labels = dict(widefield="Widefield", confocal="Confocal", airyscan="Airyscan", sted="STED", smlm="SMLM")  # folder name -> label
titles = {"experimental": "Experimental (crop)", "simulated": "VLab4Mic simulated"}
colors = {"experimental": "#1f77b4", "simulated": "#ff7f0e"}  # matplotlib default C0 / C1
ink, muted, axis_color, gap_color = "#0b0b0b", "#52514e", "#c3c2b7", "#898781"
crop_nm = 1500  # field of view of archived/npc_panel.py
length_nm = 500  # scale bar
# start (y, x) of the crops, in nm, chosen among 1.5 µm fields in 50 nm steps with most NPCs in both images.
# Widefield: NPC centres as local maxima after a ~60 nm Gaussian smoothing. STED and SMLM: NPCs as the objects above
# the Otsu threshold after a 20 nm Gaussian smoothing, and no touching NPCs (no object longer than ~220 nm, one NPC
# is ~180 nm). In the simulated STED image no field with more than 5 NPCs has none touching, so for STED: no touching
# NPCs in the experimental image and at most one close pair in the simulated one. Modalities not listed: centred crop
crop_starts_nm = dict(widefield=(2900, 900), sted=(3950, 2950), smlm=(1250, 50))
fontsize = 20  # labels of a; titles of b, the other text of b and c a bit smaller

def latest_folder(modality):
    """Most recent YYYYMMDD_ed_fig3_<modality> folder with both images (the date prefix sorts by name).

    Exits if there is none."""
    folders = [folder for folder in glob.glob(os.path.join(vlab4mic_outputs, "*_ed_fig3_" + modality))
               if all(os.path.isfile(os.path.join(folder, f"{os.path.basename(folder)}_{name}.tif"))
                      for name in ["experimental", "simulated"])]
    if not folders:
        sys.exit(f"No Extended Data Fig. 3 results for {modality} in {vlab4mic_outputs}")
    return max(folders)

folders = [os.path.normpath(folder) for folder in sys.argv[1:] or map(latest_folder, default_modalities)]
# outputs in the VLab4Mic output directory, not in the scripts folder
output_folder = os.path.join(vlab4mic_outputs, "ed_fig3_quantifications")
raw_data_folder = os.path.join(output_folder, "raw_data")
os.makedirs(raw_data_folder, exist_ok=True)

def histogram_edges(values, upper, n_bins=100):
    """Bin edges from 0 to upper, at most n_bins bins.

    Integer images: bins of the same whole number of levels, centred on them.
    Fewer bins until none is empty between the first and last non-empty ones (small
    images have a sparse bright tail)."""
    integer = np.all(values == np.round(values))
    for n in range(n_bins, 1, -1):
        if integer:
            width = max(1, int(np.ceil((upper + 1) / n)))
            edges = np.arange(-0.5, upper + width, width)
        else:
            edges = np.linspace(0, upper, n + 1)
        counts, _ = np.histogram(values, bins=edges)
        filled = np.nonzero(counts)[0]
        if np.all(counts[filled[0]:filled[-1] + 1] > 0):
            break
    return edges

def histogram_data(image_prefix, output_prefix, modality):
    """Histograms and W1 distance of the experimental and simulated images of one method.

    Each image (image_prefix + _experimental.tif / _simulated.tif, also copied to
    raw_data) minus its minimum is histogrammed in counts and as a density of the
    values divided by its 99.9th percentile. W1 is computed between the normalised
    values with those above the percentile set to 1. Writes the histograms, a summary
    and the distance as csv files with output_prefix.

    Returns
    -------
    summary : DataFrame, one row per image
    distances : dict with the modality and the Wasserstein distance
    images : dict per image of the clipped normalised values, density and bin edges
    """
    histograms = []
    summary = []
    images = {}
    for name, title in titles.items():
        image_file = f"{image_prefix}_{name}.tif"
        shutil.copy2(image_file, raw_data_folder)  # keep the data used with the outputs
        img = np.asarray(tif.imread(image_file), dtype=float)
        img_background = img.min()
        values = np.ravel(img) - img_background
        upper = np.percentile(values, 99.9)
        edges = histogram_edges(values, upper)
        counts, _ = np.histogram(values, bins=edges)
        histograms.append(pd.DataFrame(dict(image=title, histogram="intensity above background (counts)",
                                            bin_start=edges[:-1], bin_end=edges[1:], value=counts)))
        density, _ = np.histogram(values / upper, bins=edges / upper, density=True)
        histograms.append(pd.DataFrame(dict(image=title, histogram="density, normalised to the 99.9th percentile",
                                            bin_start=edges[:-1] / upper, bin_end=edges[1:] / upper, value=density)))
        summary.append(dict(image=title, n_pixels=values.size, background=img_background, percentile_99_9=upper,
                            max_above_background=values.max(), pixels_above_percentile=np.sum(values > upper),
                            n_bins=edges.size - 1, bin_width=edges[1] - edges[0]))
        images[name] = dict(normalised=np.minimum(values / upper, 1), density=density, edges=edges / upper)
    pd.concat(histograms).to_csv(output_prefix + '_intensity_histograms_aligned_bins.csv', index=False)
    summary = pd.DataFrame(summary)
    summary.to_csv(output_prefix + '_intensity_histograms_aligned_bins_summary.csv', index=False)
    experimental, simulated = images["experimental"]["normalised"], images["simulated"]["normalised"]
    distances = dict(modality=modality, wasserstein=wasserstein_distance(experimental, simulated))
    pd.DataFrame([distances]).to_csv(output_prefix + '_intensity_histogram_distances.csv', index=False)
    return summary, distances, images

def read_crop(image_file, start_nm=None):
    """Crop of crop_nm starting at start_nm (y, x), centred if None, and the pixel size (nm).

    The crop is above background (image minimum) and divided by the 99.9th percentile
    of the whole image, as in the histograms, with values above 1 set to 1; the pixel
    size comes from the ImageJ resolution (pixels per µm)."""
    with tif.TiffFile(image_file) as image:
        numerator, denominator = image.pages[0].tags["XResolution"].value
        img = image.asarray().astype(float)
    pixelsize = round(1000 * denominator / numerator, 3)
    n = int(round(crop_nm / pixelsize))
    if start_nm is None:
        y, x = (img.shape[0] - n) // 2, (img.shape[1] - n) // 2
    else:
        y, x = (int(round(start / pixelsize)) for start in start_nm)
    img = img - img.min()
    return np.minimum(img[y:y + n, x:x + n] / np.percentile(img, 99.9), 1), pixelsize

def cumulative(normalised, grid):
    """Empirical cumulative distribution of normalised at the values of grid."""
    return np.searchsorted(np.sort(normalised), grid, side="right") / normalised.size

def style(ax):
    """Histogram axes style: no top and right spines, grey axes, ticks at 0, 0.5 and 1."""
    for side in ["top", "right"]:
        ax.spines[side].set_visible(False)
    for side in ["left", "bottom"]:
        ax.spines[side].set_color(axis_color)
    ax.set_xticks([0, 0.5, 1])
    ax.tick_params(colors=muted, labelsize=fontsize - 6)

def annotate(ax, text, x=0.97, y=0.97, ha="right", va="top"):
    """Monospace text at (x, y) in axes coordinates, top right by default."""
    ax.text(x, y, text, transform=ax.transAxes, ha=ha, va=va, fontsize=fontsize - 4, color=ink, family="monospace")

def boxed_label(ax, text, side, fontsize=fontsize, inset=0.02, thickness=0.22, gap=0.03):
    """Black-edged box spanning the image (inset at both ends), with centred text.

    The box is above the image if side is "top", and to its left (text rotated) otherwise."""
    if side == "top":
        xy, width, height = (inset, 1 + gap), 1 - 2*inset, thickness
        centre, rotation = (0.5, 1 + gap + thickness/2), 0
    else:
        xy, width, height = (-gap - thickness, inset), thickness, 1 - 2*inset
        centre, rotation = (-gap - thickness/2, 0.5), 90
    ax.add_patch(plt.Rectangle(xy, width, height, transform=ax.transAxes, clip_on=False,
                               facecolor="white", edgecolor="black", linewidth=2))
    # Centre the word's glyph outline along the box, and the capital height across it,
    # so all labels share a common baseline regardless of descenders
    glyphs = TextPath((0, 0), text, size=fontsize, prop=FontProperties()).get_extents()
    cap = TextPath((0, 0), "H", size=fontsize, prop=FontProperties()).get_extents()
    cx, cy = (glyphs.x0 + glyphs.x1) / 2, (cap.y0 + cap.y1) / 2
    dx, dy = (-cx, -cy) if rotation == 0 else (cy, -cx)
    ax.text(*centre, text, transform=offset_copy(ax.transAxes, fig=ax.figure, x=dx, y=dy, units="points"),
            ha="left", va="baseline", rotation=rotation, rotation_mode="anchor",
            fontsize=fontsize, color="black")

def draw_images(ax_experimental, ax_simulated, crops, pixelsize, modality):
    """Panel a, one column: experimental and simulated crops (0-1, grey), method label and 500 nm scale bar."""
    for ax, name in [(ax_experimental, "experimental"), (ax_simulated, "simulated")]:
        ax.imshow(crops[name], cmap="grey", vmin=0, vmax=1)
        ax.tick_params(left=False, bottom=False, labelleft=False, labelbottom=False)
    boxed_label(ax_experimental, modality, "top")
    length_px = length_nm / pixelsize
    ax_simulated.add_artist(AnchoredSizeBar(ax_simulated.transData, length_px, '', 'lower right', pad=2,
                                            color='white', frameon=False, size_vertical=length_px / 10))

def draw_histograms(ax, distances, images):
    """Panel b, one column: both normalised histograms overlapped, with the Wasserstein distance."""
    for name, image in images.items():
        ax.stairs(image["density"], image["edges"], color=colors[name], linewidth=1.5, label=titles[name])
    ax.set_yscale("log")
    ax.set_title(distances["modality"], fontsize=fontsize, color=ink)
    annotate(ax, f"W1 = {distances['wasserstein']:.3f}")
    style(ax)

def panel_letter(fig, letter, y_in):
    """Bold lowercase letter at the left edge of the figure, its top y_in inches below the top."""
    fig.text(0.05 / fig.get_figwidth(), 1 - y_in / fig.get_figheight(), letter, fontsize=24, fontweight="bold",
             ha="left", va="top", color=ink)

def save_figure(fig, axs, filename, extensions, legend_y_in):
    """Add the histogram legend and save the figure in output_folder with each extension.

    Fixed margins (no tight_layout, which shrinks the images to fit the labels outside
    them); legend of the histograms centred legend_y_in inches below the top."""
    handles, labels = axs[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="center", ncol=2, frameon=False, fontsize=fontsize - 2,
               bbox_to_anchor=(0.5, 1 - legend_y_in / fig.get_figheight()))
    for extension in extensions:
        fig.savefig(os.path.join(output_folder, filename + extension), dpi=300, bbox_inches="tight")
    plt.close(fig)

results = []
crops = []
for folder in folders:
    image_prefix = os.path.join(folder, os.path.basename(folder))
    output_prefix = os.path.join(output_folder, os.path.basename(folder))
    modality_key = os.path.basename(folder).split("_")[-1].lower()
    modality = modality_labels.get(modality_key, modality_key)
    summary, distances, images = histogram_data(image_prefix, output_prefix, modality)
    print(os.path.basename(folder))
    print(summary.round(1).to_string(index=False))
    results.append((distances, images))
    crop = {name: read_crop(f"{image_prefix}_{name}.tif", crop_starts_nm.get(modality_key)) for name in titles}
    crops.append(({name: img for name, (img, _) in crop.items()}, crop["experimental"][1]))
    print(f"crop: {crops[-1][0]['experimental'].shape[0]} px of {crops[-1][1]} nm")

# figure: one column per modality; a: experimental and simulated crops, b: histograms,
# c: cumulative distributions (the area between them is W1). Sizes in inches
n = len(results)
width, left, right = 3.4 * n, 1.2, 0.15
image_space = 0.04  # between images, fraction of the image size
image = (width - left - right) / (n + (n - 1) * image_space)  # square images filling their cells
images_top = 0.3 * image  # room for the modality boxes
images_height = (2 + image_space) * image
plots_top = images_top + images_height + 1.3  # room for the legend and the histogram titles
plot, plot_space = 3.0, 0.4
plots_height = (2 + plot_space) * plot
height = plots_top + plots_height + 0.9  # room for the x label
fig = plt.figure(figsize=(width, height))
def block(top, block_height, wspace, hspace):
    """Grid of 2 rows by n columns, top and block_height in inches from the top of the figure."""
    return fig.add_gridspec(2, n, left=left / width, right=1 - right / width, top=1 - top / height,
                            bottom=1 - (top + block_height) / height, wspace=wspace, hspace=hspace)
axs_images = block(images_top, images_height, image_space, image_space).subplots(squeeze=False)
axs = block(plots_top, plots_height, 0.35, plot_space).subplots(squeeze=False)
for column, ((distances, images), (crop, pixelsize)) in enumerate(zip(results, crops)):
    draw_images(axs_images[0, column], axs_images[1, column], crop, pixelsize, distances["modality"])
    draw_histograms(axs[0, column], distances, images)
    ax = axs[1, column]
    grid = np.union1d(images["experimental"]["normalised"], images["simulated"]["normalised"])
    experimental, simulated = (cumulative(images[name]["normalised"], grid) for name in titles)
    ax.fill_between(grid, experimental, simulated, step="post", color=gap_color, alpha=0.35, linewidth=0)
    for name, cdf in [("experimental", experimental), ("simulated", simulated)]:
        ax.step(grid, cdf, where="post", color=colors[name], linewidth=1.5)
    ax.set_ylim(0, 1.02)
    annotate(ax, f"W1 = {distances['wasserstein']:.3f}", y=0.05, va="bottom")
    style(ax)
boxed_label(axs_images[0, 0], "Experimental", "left")
boxed_label(axs_images[1, 0], "Simulated", "left")
for ax, label in zip(axs[:, 0], ["Density", "Cumulative fraction\nof pixels"]):
    ax.set_ylabel(label, fontsize=fontsize - 2, color=muted)
for ax in axs[:, n // 2]:  # one x label per row, too long for a column
    ax.set_xlabel("Intensity above background / 99.9th percentile", fontsize=fontsize - 2, color=muted)
for letter, top in [("a", 0), ("b", plots_top - 0.45), ("c", plots_top + (1 + plot_space) * plot - 0.35)]:
    panel_letter(fig, letter, top)
save_figure(fig, axs, "ed_fig3abc_images_intensity_histograms_distances", [".png", ".pdf"],
            legend_y_in=images_top + images_height + 0.4)

distances = pd.DataFrame([distances for distances, _ in results])
distances.to_csv(os.path.join(output_folder, "ed_fig3_intensity_histograms_distances.csv"), index=False)
print(distances.round(4).to_string(index=False))
