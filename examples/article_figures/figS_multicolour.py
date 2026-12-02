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
modalities = ["SMLM",]
probe_1 = dict(
    probe_template = "Linker",
    probe_name = "pcnb_A",
    probe_target_type = "Atom_residue",
    probe_target_value = {
            "atoms": ["CA", ],
            "residues": ["SER", ],
            "position": 186,
            "chains": ["A",] # specific for chain A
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
probe_2 = dict(
    probe_template = "Linker",
    probe_name = "pcnb_B",
    probe_target_type = "Atom_residue",
    probe_target_value = {
            "atoms": ["CA", ],
            "residues": ["SER", ],
            "position": 186,
            "chains": ["B",] # specific for chain B
    },
    probe_distance_to_epitope = 0,
    probe_fluorophore = "fluorophore2",
    fluorophore_parameters = {
        "emission":{
            "type": "constant",
            "photon_yield": 100000
        }
    }
)
probe_3 = dict(
    probe_template = "Linker",
    probe_name = "pcnb_C",
    probe_target_type = "Atom_residue",
    probe_target_value = {
            "atoms": ["CA", ],
            "residues": ["SER", ],
            "position": 186,
            "chains": ["C",] # specific for chain C
    },
    probe_distance_to_epitope = 0,
    probe_fluorophore = "fluorophore3",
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
    probe_list=[probe_1, probe_2, probe_3],
    multimodal=modalities,
    SMLM={"exp_time":1, 
          "channels":["ch0","ch1","ch2"], 
          "lateral_resolution_nm":2, # PSF sigma
          "pixelsize_nm":2, # each pixel in the final image represents 2nm
          "psf_voxel_nm":1, # sampling rate for PSF model
          "depth_of_field_nm":200},
    sample_dimensions=[500,500,100],
    expansion_factor=5,
    run_simulation=False,
    clear_experiment=True,
)
my_experiment.update_modality(modality_name="SMLM", simulate_localistations=False)
images, noisless_images = my_experiment.run_simulation()

# prepare output image for multichannel plot
zoom_factor = 0.8 # focus on the center of the image
modalitiy_name = modalities[0]
A = zoom_img(images[modalitiy_name]["ch0"][0], zoom_in=zoom_factor)
A = A / np.max(A)
B = zoom_img(images[modalitiy_name]["ch1"][0], zoom_in=zoom_factor)
B = B / np.max(B)
C = zoom_img(images[modalitiy_name]["ch2"][0], zoom_in=zoom_factor)
C = C / np.max(C)
# colour each chain: A magenta, B green, C cyan
magenta, green, cyan = (1, 0, 1), (0, 1, 0), (0, 1, 1)
def colorise(img, colour):
    return np.dstack([img * colour[0], img * colour[1], img * colour[2]])
A_rgb = colorise(A, magenta)
B_rgb = colorise(B, green)
C_rgb = colorise(C, cyan)
merge = np.clip(A_rgb + B_rgb + C_rgb, 0, 1)
# plot
fig = plt.figure()
ax = RGBAxes(fig, [0.1, 0.1, 0.8, 0.8], pad=0.0)
ax.RGB.imshow(merge)
ax.R.imshow(A_rgb)
ax.G.imshow(B_rgb)
ax.B.imshow(C_rgb)
for panel in (ax.RGB, ax.R, ax.G, ax.B):
    panel.set_xticks([])
    panel.set_yticks([])
scalebar = AnchoredSizeBar(ax.RGB.transData,
                           10, '20 nm', 'lower right', # we know each pixel is 2nm
                           pad=2,
                           color='white',
                           frameon=False,
                           size_vertical=2)
ax.RGB.add_artist(scalebar)
ax.RGB.text(x=22, y=3, s="Merge", c="white", fontsize=15)
ax.R.text(x=10, y=10, s="Chain A", c="white", fontsize=15)
ax.G.text(x=10, y=10, s="Chain B", c="white", fontsize=15)
ax.B.text(x=10, y=10, s="Chain C", c="white", fontsize=15)

# save figure
filename = os.path.join(my_experiment.output_directory, 'VLab4Mic_multicolour_example.png')
fig.savefig(filename, dpi=300, bbox_inches='tight')
plt.close()