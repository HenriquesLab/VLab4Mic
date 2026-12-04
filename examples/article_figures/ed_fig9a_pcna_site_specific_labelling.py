"""Extended Data Fig. 9a: single-channel site-specific labelling of PCNA.

Simulates the human PCNA homotrimer (PDB 4ZTD) labelled at the C-alpha atom
of SER-186 in every chain. The probe is the Linker template placed at 0 nm
from the epitope, with a fluorophore of constant emission (100,000
photons/s), so each target site carries one emitter and there is no linkage
error. One particle is placed in a 500 x 500 x 100 nm virtual sample
(NumPy random seed 44).

The sample is imaged with two modalities built from the SMLM template,
SMLM1 and SMLM2: Gaussian PSF of standard deviation 2 nm and 1 nm, 2 nm
pixels, 1 nm PSF voxels, 500 nm depth of field and 1 s exposure.
Localisations are simulated (update_modality) with a lateral localisation
precision of 2 nm (SMLM1) and 1 nm (SMLM2) and 20 localisations per
emitter on average; the axial precision and the rendering kernel are the
SMLM defaults (configs/modalities/SMLM.yaml).

Panels, left to right: target sites (SER-186) on the atoms of the
structure (x axis in nm); the 2 nm image; the 1 nm image. The images are
centre crops (zoom 0.88) with 20 nm scale bars.

Run:     python ed_fig9a_pcna_site_specific_labelling.py
Cost:    light (one small structure, two images).
Output, in the VLab4Mic output directory: ed_fig9a_site_specific_labelling.png
"""

from vlab4mic.experiments import image_vsample
import matplotlib.pyplot as plt
import os
from mpl_toolkits.axes_grid1.axes_rgb import RGBAxes
from mpl_toolkits.axes_grid1.anchored_artists import AnchoredSizeBar 
import numpy as np
from vlab4mic.analysis.metrics import zoom_img
np.random.seed(44)

# parameters for simulation
structure = "4ZTD"
modalities = ["SMLM1", "SMLM2"]
probe_1 = dict(
    probe_template = "Linker",
    probe_name = "pcnb_A",
    probe_target_type = "Atom_residue",
    probe_target_value = {
            "atoms": ["CA", ],
            "residues": ["SER", ],
            "position": 186,
    },
    probe_distance_to_epitope = 0,
    probe_fluorophore = "fluorophore1",
    fluorophore_parameters = {
        "emission":{
            "type": "constant",
            "photon_yield": 100000
        }
    }
)
# Create experiment 
images, noisless_images, my_experiment = image_vsample(
    structure=structure,
    probe_list=[probe_1,],
    multimodal=modalities,
    SMLM1={"exp_time":1, 
          "channels":["ch0",], 
          "lateral_resolution_nm":2, # PSF sigma
          "pixelsize_nm":2, # each pixel in the final image represents 2nm
          "psf_voxel_nm":1, # sampling rate for PSF model
          "depth_of_field_nm":500,
          "modality_template":"SMLM"},
    SMLM2={"exp_time":1, 
          "channels":["ch0",], 
          "lateral_resolution_nm":1, # PSF sigma
          "pixelsize_nm":2, # each pixel in the final image represents 2nm
          "psf_voxel_nm":1, # sampling rate for PSF model
          "depth_of_field_nm":500,
          "modality_template":"SMLM"},
    sample_dimensions=[500,500,100],
    run_simulation=False,
    clear_experiment=True,
)
my_experiment.update_modality(modality_name="SMLM1", simulate_localistations=True, lateral_precision=2, nlocalisations=20)
my_experiment.update_modality(modality_name="SMLM2", simulate_localistations=True, lateral_precision=1, nlocalisations=20)
images, noisless_images = my_experiment.run_simulation()

# prepare output image for multichannel plot
zoom_factor = 0.88 # focus on the center of the image
modalitiy_name1 = modalities[0]
image_zoomed1 = zoom_img(
    images[modalitiy_name1]["ch0"][0], 
    zoom_in=zoom_factor,
)
modalitiy_name2 = modalities[1]
image_zoomed2 = zoom_img(
    images[modalitiy_name2]["ch0"][0], 
    zoom_in=zoom_factor,
)
# create figure
plt.rcParams['figure.figsize'] = [15, 5]

fig = plt.figure(figsize=[10,10])
ax1 = fig.add_subplot(1,3,1, projection="3d")
my_experiment.structure.show_target_labels(
    view_init=[90,0,0],
    show_axis=False,
    with_assembly_atoms=True,
    assembly_fraction=1,
    reference_point=False,
    axis_object=ax1,
    target_size=30,
    axesoff=False
    )
ax1.set_xlabel("Nanometers")
ax1.set_zticks([])
ax1.set_yticklabels([])
# structure coordinates are in Angstroms; place ticks every 2 nm from the axis origin
xmin, xmax = ax1.get_xlim()
xticks_nm = np.arange(0, (xmax - xmin) / 10 + 1e-9, 2)
ax1.set_xticks(xmin + xticks_nm * 10)
ax1.set_xticklabels([f"{t:g}" for t in xticks_nm])
# 
ax2 = fig.add_subplot(1,3,2)
ax2.imshow(image_zoomed1, cmap="grey")
ax2.set_axis_off()
scalebar = AnchoredSizeBar(ax2.transData,
                           10, '20 nm', 'lower right', # pixelsize is 2 nm/pixel
                           pad=2,
                           color='white',
                           frameon=False,
                           size_vertical=1)
ax2.add_artist(scalebar)
#
ax3 = fig.add_subplot(1,3,3)
ax3.imshow(image_zoomed2, cmap="grey")
ax3.set_axis_off()
scalebar = AnchoredSizeBar(ax3.transData,
                           10, '20 nm', 'lower right', # pixelsize is 2 nm/pixel
                           pad=2,
                           color='white',
                           frameon=False,
                           size_vertical=1)
ax3.add_artist(scalebar)

# save figure
filename = os.path.join(my_experiment.output_directory, 'ed_fig9a_site_specific_labelling.png')
fig.savefig(filename, dpi=300, bbox_inches='tight')
plt.close()