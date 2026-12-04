"""Fig. 1b: diverse structures and probes, labelled models and SMLM images.

Simulates one particle per structure in the default virtual sample (one
particle at a random position in a 1 x 1 um field), with random seed 24 and
SMLM at its defaults (Supp. Table S4):

- nuclear pore complex (PDB 7R5K) with the GFP-nanobody against the Nup96
  C-terminus (sequence ELAVGSL; degree of labelling 2);
- clathrin-coated pit (PDB 1XI5) with a primary antibody against the heavy
  chain (sequence EQATETQ; template degree of labelling) and a secondary
  antibody against the primary (degree of labelling 1.5, wobble 15 deg);
- T4 bacteriophage capsid (PDB 8GMO) with NHS-ester at 1% labelling
  efficiency, randomly oriented with a 90 deg yz orientation;
- HIV-1 capsid (PDB 3J3Y) with the Antibody template against p24 (sequence
  SPRTLNA; degree of labelling 6). This fourth structure is not in the
  Fig. 1b legend or in Supp. Table S2.

Labelling efficiency is 1 except for the T4 capsid.

Figures: the four labelled particles in one 3D rendering (NPC, clathrin,
T4, HIV-1, side by side), and their SMLM images (central 400 x 400 nm,
same order) with one 250 nm scale bar on the last (HIV-1) image. The 50 nm
scale bars of the labelled structures are not drawn by the script.

Run:   python fig1b_multiple_structures.py
Parsing the four assemblies (8GMO and 3J3Y are large) takes several GB of
memory and some minutes.

Outputs, in the VLab4Mic output directory (~/vlab4mic_outputs), each
prefixed with the date:
- fig1b_multiple_structures_labelled.png: the 3D rendering;
- fig1b_multiple_structures_image_simulations.png: the SMLM images.
"""
from vlab4mic.experiments import image_vsample
import matplotlib.pyplot as plt
from IPython.utils import io
from matplotlib.transforms import Bbox
import os
import numpy as np
from vlab4mic.analysis.metrics import zoom_img
from mpl_toolkits.axes_grid1.anchored_artists import AnchoredSizeBar

random_seed = 24
modalities = ["SMLM",]
target_colour="#01579D"


############  NPC 
image_outputs1, image_outputs_noiseless1, experiment1 = image_vsample(
    structure = "7R5K",
    probe_template = "GFP_w_nanobody",
    probe_target_type = "Sequence",
    probe_target_value = "ELAVGSL",
    probe_DoL = 2,
    multimodal=modalities,
    clear_experiment=True,
    random_seed=random_seed
)
############  T4 capsid head
image_outputs2, image_outputs_noiseless2, experiment2 = image_vsample(
    structure = "8GMO",
    probe_template = "NHS_ester",
    labelling_efficiency = 0.01,
    multimodal=modalities,
    random_orientations=True,
    yz_orientations=[90,],
    clear_experiment=True,
    random_seed=random_seed
)
############  HIV-capsid
image_outputs3, image_outputs_noiseless3, experiment3 = image_vsample(
    structure = "3J3Y",
    probe_template = "Antibody",
    probe_target_type = "Sequence",
    probe_target_value = "SPRTLNA",
    probe_DoL = 6,
    multimodal=modalities,
    clear_experiment=True,
    random_seed=random_seed
)
############ Clathrin coated pit, primary and secondary labelling

primary = dict(
    probe_template = "Antibody",
    probe_name="Primary-clathrin",
    probe_target_type = "Sequence",
    probe_target_value = "EQATETQ",
)
secondary = dict(
    probe_template = "Antibody",
    probe_name="Secondary-clathrin",
    probe_target_type = "Primary",
    probe_target_value = "Primary-clathrin",
    probe_DoL = 1.5,
    probe_wobble_theta = 15,  # secondary antibody wobble (Supp. Table S6)
)
image_outputs4, image_outputs_noiseless4, experiment4 = image_vsample(
    structure = "1XI5",
    primary_probe = primary,
    secondary_probe = secondary,
    multimodal=modalities,
    clear_experiment=True,
    run_simulation=True,
    random_seed=random_seed
)


############ save images as figures
#######
figx = 15
figy = 10
fig = plt.figure(figsize=[figy,figx])
ax_general = plt.axes(projection='3d')
#ax_general = fig.add_subplot(111, projection="3d")
hide_axes=True
experiment1.particle.transform_translate(np.array([0,0,0]))
experiment1.particle.gen_axis_plot(axesoff=hide_axes, with_sources=True, axis_object=ax_general,target_colour=target_colour, source_plotsize=5, emitter_plotsize=5, source_plotmarker="o")

experiment4.particle.transform_translate(np.array([0,1400,0]))
experiment4.particle.gen_axis_plot(axesoff=hide_axes,with_sources=True, axis_object=ax_general,target_colour=target_colour, source_plotsize=2, emitter_plotsize=5, source_plotalpha=1, source_plotmarker="o")

experiment2.particle.transform_translate(np.array([0,2600,0]))

experiment2.particle.gen_axis_plot(axesoff=hide_axes, with_sources=True, axis_object=ax_general,target_colour=target_colour, source_plotsize=0.5, emitter_plotsize=10, source_plotalpha=0.05, source_plotmarker="o")

experiment3.particle.transform_translate(np.array([0,3800,0]))
experiment3.particle.gen_axis_plot(axesoff=hide_axes, with_sources=True, axis_object=ax_general,target_colour=target_colour, source_plotsize=1, emitter_plotsize=2, source_plotalpha=1, source_plotmarker="o")
ax_general.set_zlim3d(bottom=-300, top=1000)
ax_general.set_ylim3d(bottom=-500, top=4500)
ax_general.set_xlim3d(left=0, right=1000)

ax_general.set_box_aspect(
        [
            ub - lb
            for lb, ub in (
                getattr(ax_general, f"get_{a}lim")() for a in "xyz"
            )
        ],
    )
x0,x1 = figx*0.08, figx*0.59
y0,y1 = figy*0.64, figy*0.82

bbox = Bbox([[x0,y0],[x1,y1]])
filename_ = experiment1.date_as_string + 'fig1b_multiple_structures_labelled.png'
filename1 = os.path.join(experiment1.output_directory, filename_)
fig.savefig(filename1, dpi=300, bbox_inches=bbox)

fig = plt.figure(figsize=[figy,figx])
ax = fig.add_subplot(141)
img_zoom = 0.6
ax.imshow(zoom_img(image_outputs1["SMLM"]["ch0"][0], img_zoom), cmap="grey")
ax.set_axis_off()
ax = fig.add_subplot(142)
ax.imshow(zoom_img(image_outputs4["SMLM"]["ch0"][0],img_zoom), cmap="grey")
ax.set_axis_off()
ax = fig.add_subplot(143)
ax.imshow(zoom_img(image_outputs2["SMLM"]["ch0"][0],img_zoom), cmap="grey")
ax.set_axis_off()
ax = fig.add_subplot(144)
ax.imshow(zoom_img(image_outputs3["SMLM"]["ch0"][0],img_zoom), cmap="grey")
ax.set_axis_off()
length_nm = 250
mods_scalebar = dict()
nm = 1e-9
pixelsize = (experiment3.imaging_modalities["SMLM"]["detector"]["scale"] / nm) * experiment3.imaging_modalities["SMLM"]["detector"]["pixelsize"]
pixelsize = np.ceil(pixelsize)
length_px = length_nm / pixelsize
hight_px = length_px / 20 # to get a ratio of 1:10 aspect 
#print(f"{mod} pixelsize: {pixelsize} nm, scalebar length: {length_px} px for {length_nm} nm")
mods_scalebar
scalebar = AnchoredSizeBar(ax.transData,
                           length_px, 
                           #str(length_px)+' nm', 
                           "",
                           "lower right",
                           borderpad=0,
                           color='white',
                           frameon=False,
                           size_vertical=hight_px)
ax.add_artist(scalebar)

plt.tight_layout()

x0,x1 = figx*0, figx*0.67
y0,y1 = figy*0.6, figy*0.89

bbox = Bbox([[x0,y0],[x1,y1]])

filename = experiment1.date_as_string + 'fig1b_multiple_structures_image_simulations.png'
filename2 = os.path.join(experiment1.output_directory, filename)
fig.savefig(filename2,dpi=300, bbox_inches=bbox)