"""Supp. Fig. S1: simulation of an AlphaFold model.

Uses the AlphaFold model of mouse tyrosine-protein kinase ABL1
(AF-P00520-F1, model v6) from a local mmCIF file. Download the file first
and set `structure` below to its path (see `instructions`); the script
stops with these instructions if the file is not found.

The structure is labelled with the default probe of image_vsample,
NHS_ester, which targets the C-alpha atom of every lysine. One copy is
placed in the default virtual sample (square1x1um_randomised: 1 x 1 um x
100 nm, random position and orientation) and imaged with STED and SMLM at
their default parameters. The virtual sample is then expanded
isotropically by a factor of 10 and imaged again; only the SMLM image of
the expanded sample is plotted.

Panels, left to right: target sites (lysines) on the atoms of the
structure; the expanded virtual sample; the simulated SMLM image. The
scale bar is 200 nm in expanded units (100 pixels at the default SMLM
pixel size of 2 nm).

Run:     python si_fig1_alphafold.py   (after setting `structure`)
Cost:    moderate; the sample is imaged twice in two modalities.
Output, in the VLab4Mic output directory:
si_fig1_alphafold_from_local_file.pdf
"""

import numpy as np
import os
import matplotlib.pyplot as plt
from vlab4mic import experiments
from mpl_toolkits.axes_grid1.anchored_artists import AnchoredSizeBar
from matplotlib.ticker import FuncFormatter
np.random.seed(44)

smlm_pixelsize = 2  # nm, default SMLM detector pixel size
scale_bar_nm = 200  # in expanded units

structure = "PATH/TO/YOUR/LOCAL/MODEL/AF-P00520-F1-model_v6.cif"
# name shown in the figure title
structure_name = os.path.splitext(os.path.basename(structure))[0]

instructions = (
    "## Instructions to obtain a custom structure for this example:\n"
    "# 1. Go to AlphaFold Protein Structure Database:\n"
    "#    https://alphafold.ebi.ac.uk/\n"
    "# 2. Search for your protein of interest using its UniProt ID\n"
    "#    for instance: https://alphafold.ebi.ac.uk/entry/AF-P00520-F1\n"
    "#    (For this example, we used AF-P00520-F1-v6)\n"
    "# 3. Download the CIF (mmCIF) file of the predicted structure,\n"
    "# 4. Set 'structure' to the path of the downloaded CIF file.\n"
    "# Example:\n"
    "#    structure = 'PATH/TO/YOUR/LOCAL/MODEL/AF-P00520-F1-model_v6.cif'\n"
    "# 5. Run the python script with the new structure path."
)

# Check if the structure file exists
if not os.path.isfile(structure):
    raise FileNotFoundError(
        f"Structure file not found at: {structure}\n\n{instructions}"
    )

modalities = ["STED", "SMLM",]
# Run simulation
try:
    images , noiseless_,  experiment = experiments.image_vsample(
        structure=structure,
        structure_is_path=True,
        clear_experiment=True,
        multimodal=modalities,
        run_simulation=True
    )
except Exception as e:
    raise RuntimeError(
        f"Failed to run image_vsample simulation: {e}\n\n{instructions}"
    )

# expand sample for better visualization
experiment.coordinate_field.expand_isotropically(factor=10.0)
experiment.build(modules=["imager",])
images , noiseless =  experiment.run_simulation()

# Plotting figure with 3 panels
# panel 1
fig = plt.figure(figsize=[20,20])
ax = fig.add_subplot(131, projection="3d")
experiment.structure.show_target_labels(
    axis_object=ax,
    with_assembly_atoms=True,
    assembly_fraction=0.1,
    atoms_alpha=0.1,
    show_axis=False,
    axesoff=False,
    reference_point=False
)
ax.set_title('Target sites on structure \n' + f' ({structure_name})')
# structure coordinates are in Angstroms; show tick values in nanometers
angstrom_to_nm = FuncFormatter(lambda v, pos: f"{v/10:g}")
ax.yaxis.set_major_formatter(angstrom_to_nm)
ax.zaxis.set_major_formatter(angstrom_to_nm)
ax.set_ylabel('Nanometers')
ax.set_xticklabels([])
# panel 2
ax = fig.add_subplot(132, projection="3d")
experiment.coordinate_field.show_field(axis_object=ax, view_init=[90,0,0], emitters_plotsize=4)
ax.set_title('Virtual Sample \n (expanded 10x)')
ax.set_yticklabels([])
ax.set_zticklabels([])
ax.set_zlabel(None)
ax.set_ylabel(None)
ax.set_xlabel('Nanometers')
#panel 3

ax = fig.add_subplot(133)
ax.imshow(images["SMLM"]["ch0"][0], cmap="grey")
ax.set_xticks([])
ax.set_yticks([])
ax.set_title('Simulated SMLM Image')
scalebar = AnchoredSizeBar(ax.transData,
                           100, '', 'lower right',
                           pad=2,
                           color='white',
                           frameon=False,
                           size_vertical=5)
ax.add_artist(scalebar)
filename = os.path.join(experiment.output_directory, 'si_fig1_alphafold_from_local_file.pdf')
fig.savefig(filename, dpi=300, bbox_inches='tight')
plt.close()