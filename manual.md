# VLab4Mic: A Virtual Laboratory for Microscopy

For full documentation, visit the website: https://vlab4mic.henriqueslab.org/

## What to expect from this manual

This manual covers minimal steps required for running imaging simulations, parameter sweeps and distinguishability analyses with VLab4Mic, either by using our codeless notebooks or using it as a python package.

### Usage Options

VLab4Mic main usage can be done in three ways, depending on your coding experience:
- **Jupyter Notebooks with GUI** - No coding required (recommended for beginners)
- **Jupyter Notebooks with code** - Moderate coding (recommended for intermediate users)
- **Python scripts** - Full coding control (recommended for advanced users)

This tutorial will cover **Jupyter Notebooks with GUI** and **Python Scripts**.


# VLab4Mic with Jupyter Notebooks with GUI

VLab4Mic codeless notebooks allow you to use its methods **without writing code**.
The following table lists our notebooks tailored to use VLab4Mic in Google Colab or in a local installation (your own computer, for instance).
 

## Table of available Notebooks 

| Category | Description | Notebook | Colab Link |
| --- | --- | --- | --- |
| **Main Interface** | Create virtual samples and simulate image acquisition with multiple imaging modalities | [![Jupyter Notebook](https://img.shields.io/badge/jupyter-blue.svg?style=flat&logo=jupyter&logoColor=white)](https://github.com/HenriquesLab/VLab4Mic/blob/main/notebooks/VLab4Mic_main.ipynb) | [![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://githubtocolab.com/HenriquesLab/VLab4Mic/blob/main/notebooks/VLab4Mic_main.ipynb) |
| **Parameter Sweeps** | Generate and analyze simulations over parameter ranges for optimization | [![Jupyter Notebook](https://img.shields.io/badge/jupyter-blue.svg?style=flat&logo=jupyter&logoColor=white)](https://github.com/HenriquesLab/VLab4Mic/blob/main/notebooks/VLab4Mic_parameter_sweeps.ipynb) | [![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://githubtocolab.com/HenriquesLab/VLab4Mic/blob/main/notebooks/VLab4Mic_parameter_sweeps.ipynb) |
| **Structural Distinguishability** | Score how well imaging methods tell two candidate structures apart, and sweep the parameters that matter | [![Jupyter Notebook](https://img.shields.io/badge/jupyter-blue.svg?style=flat&logo=jupyter&logoColor=white)](https://github.com/HenriquesLab/VLab4Mic/blob/main/notebooks/VLab4Mic_distinguishability.ipynb) | [![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://githubtocolab.com/HenriquesLab/VLab4Mic/blob/main/notebooks/VLab4Mic_distinguishability.ipynb) |

## Video Tutorials

| Tutorial | Video |
| --- | --- |
| Tutorial 1 | [![Watch Tutorial 1](https://img.youtube.com/vi/YkbJg9YjsTY/hqdefault.jpg)](https://youtu.be/YkbJg9YjsTY) |
| Tutorial 2 | [![Watch Tutorial 2](https://img.youtube.com/vi/HLtcZQz92EU/hqdefault.jpg)](https://youtu.be/HLtcZQz92EU) |
| Tutorial 3 | [![Watch Tutorial 3](https://img.youtube.com/vi/Sk4gfXF-R-Q/hqdefault.jpg)](https://youtu.be/Sk4gfXF-R-Q) |

## Option 1: 📚 Use Jupyter Notebooks in Google Colab
Google Colab is an online service that provides computing resources to run Jupyter Notebooks without prior set up. This means that you don't need to install VLab4Mic in your computer, nor create virtual environments for it.  

To use VLab4Mic in Colab, click on the "Open in Colab" badge. This will open a new tab in your browser with the selected notebook. 

When the notebooks opens, follow the instructions in the notebook to get started!

### Troubleshooting:

If the Colab Link does not work, you can still use the codeless notebooks from your personal Google Colab by following these steps:
- Click on the "jupyter" badge of the notebook you want to use
- Download the notebook file by clicking on "Download raw file"
- Log in to Google Colab with your own Google account
- Upload a copy of the notebook from File > Upload Notebook 

The notebook should open once it finish uploading.

## Option 2: 📚 Use Jupyter Notebooks in a local installation

To use a notebook locally, you need to install VLab4Mic. Here's summary of the steps to follow:

- Install VLab4Mic in your local environment
- Download the python notebook
- Open Jupyter Lab in your local environment
- Locate and run your local copy of the notebook

Follow the steps below to set up VLab4Mic and use Jupyter notebooks locally.

> 🐍 **Python version:** VLab4Mic requires **Python 3.10 or later** (3.10, 3.11, 3.12, and 3.13 are tested and supported).

> 💡 We recommend installing VLab4Mic in a dedicated virtual environment to avoid dependency conflicts. The examples below use Python's built-in `venv`; pyenv or Conda can also be used as alternatives.

### Step 1️⃣: Create and Activate a Virtual Environment

```bash
python3 -m venv .venv
source .venv/bin/activate
```

### Step 2️⃣: Install VLab4Mic

Installation time depends on your hardware and internet connection, but should take around 3 minutes.

Run the following command to install VLab4Mic with the necessary libraries to support Jupyter notebooks:

```bash
pip install vlab4mic "vlab4micjupyter[local]"
```

On first use, VLab4Mic may download required PDB/CIF structure files. These
runtime files are stored in your user folder at `~/.vlab4mic/structures`, not in
the installed Python package directory. Set `VLAB4MIC_STRUCTURE_DIR` to use a
different cache location. Results are saved to `~/vlab4mic_outputs` by default;
set `VLAB4MIC_OUTPUT_DIR` to save them elsewhere.

### Step 3️⃣: Launch Jupyter Lab

Run the next command to launch Jupyter Lab.

```bash
jupyter lab
```
This will open Jupyter Lab in your web browser.

### Step 4️⃣: Download and Open Notebooks

Download the notebooks from our [repository here](https://github.com/HenriquesLab/VLab4Mic/tree/main/notebooks), or refer to the table above.  
Once downloaded, use the Jupyter Lab interface to find and open the notebook.

### Step 5️⃣: Start Experimenting!

Follow the instructions in each notebook.  
For questions, refer to our [documentation](https://github.com/HenriquesLab/VLab4Mic/wiki) or [create an issue](https://github.com/HenriquesLab/VLab4Mic/issues).


# VLab4Mic as Python Library (scripts) 

When using VLab4Mic as a Python library, you can parameterize your experiment or parameter sweep through its high-level functions. These functions are covered in detail in the Methods section.

Here's a summary of the steps to follow for using VLab4Mic as a Python library:

- Install VLab4Mic in your virtual environment
- Start using VLab4Mic!

> 💡 We recommend installing VLab4Mic in a dedicated virtual environment to avoid dependency conflicts. The examples below use Python's built-in `venv`; pyenv or Conda can also be used as alternatives.

### Step 1️⃣: Create and Activate a Virtual Environment

```bash
python3 -m venv .venv
source .venv/bin/activate
```

### Step 2️⃣: Install VLab4Mic

**For Python scripts only:**

```bash
pip install vlab4mic
```

**Including Jupyter notebook support:**

```bash
pip install vlab4mic "vlab4micjupyter[local]"
```

Structure YAML templates are included with the package. Downloaded PDB/CIF files
are cached at `~/.vlab4mic/structures` by default; set
`VLAB4MIC_STRUCTURE_DIR` if you need a shared or custom cache directory.

### Step 3️⃣: Start using VLab4Mic!


### 🖥️ Option 1: Run python scripts from the command line

You can run python scripts from the command line in your virtual environment.

For detailed usage examples, see our [example scripts](https://github.com/HenriquesLab/VLab4Mic/tree/main/examples).

Here, we exemplify the case of running a script named "vlab_script.py" located in the current directory.

```bash
python vlab_script.py
```



The contents of the script can be tailored for your needs. Here's a quick example of such a script that runs an imaging simulation with the function "image_vsample":

```python
# contents of vlab_script.py
from vlab4mic.experiments import image_vsample

image_outputs, image_noiseless_outputs, experiment = image_vsample()
```

### 🖥️ Option 2: Use VLab4Mic in an interactive python interpreter
Start a python interpreter by running "python" from the command line with your virtual environment.

Start using VLab4Mic through the interpreter, for instance:

```bash
>>> from vlab4mic.experiments import image_vsample
>>> image_outputs, image_noiseless_outputs, experiment = image_vsample()
```

Get a description of the available parameters of each method by using Python's built-in `help()`:

```python
help(image_vsample)
```

# VLab4Mic Methods 
This section of the tutorial describes VLab4Mic high-level functions to:
- 🧬 **Create and simulate imaging of a virtual sample**
- 🔬 **Set up and run parameter sweep**
- 🔁 **Run repeated realisations, score distinguishability and export positions**

The Table of Available Notebooks contains a notebook focused on each high-level method. The examples that follow describe VLab4Mic usage as a python package.

## 🧬 Create and image a virtual sample

VLab4Mic allows you to create a virtual sample and generate imaging simulations of it on one or many modalities through the method "image_vsample".

```python
from vlab4mic.experiments import image_vsample

image_outputs, image_noiseless_outputs, experiment = image_vsample()
```

The example above creates a default virtual sample and returns imaging simulations with and without noise.  
The `image_vsample` method also returns an experiment object containing all modules used to generate the simulations.

### ⚙️ Parameterize your virtual sample and imaging

The `image_vsample` method allows you to specify each step of the virtual sample, such as:
- Structure of interest
- Type of probe (e.g. Antibody, Linker, GFP, ...)
- Target site on the structure (epitope sequence or residues)
- Labelling efficiency of probe
- Distance of probe to epitope
- Number of labelled particles
- Sample dimensions
- ...and more

Example:

```python
from vlab4mic.experiments import image_vsample

modalities = ["Widefield", "Confocal", "AiryScan", "STED", "SMLM"]

images, noiseless, experiment = image_vsample(
    structure="7R5K",  # PDB ID code for a Nuclear Pore complex
    probe_template="Antibody",  # Probe template for an antibody
    probe_target_type="Sequence",  
    probe_target_value="ELAVGSL",  # epitope sequence
    number_of_particles=10,
    random_rotations=True,
    rotation_angles=None,
    multimodal=modalities,
    STED={"exp_time": 0.01},  # modality-specific parameters
    run_simulation=True,
    clear_experiment=True,
)
```

> 📖 Find a complete and detailed list of parameters in the documentation of the method, or refer to the Parameter Tables section.

We also provide probe templates tailored for specific structures, such as direct labelling of Nup96 protein of the Nuclear Pore Complex (NPC):

```python
from vlab4mic.experiments import image_vsample

npc_images, npc_noiseless, npc_experiment = image_vsample(
    structure="7R5K",  # PDB ID code for a Nuclear Pore complex
    probe_template="NPC_Nup96_Cterminal_direct",  # Pre-set probe for 7R5K
    run_simulation=True,
    clear_experiment=True,
)
```

A table of these and other templates can be found in the Templates section.

Run the following example to display the results of an imaging simulation:

```python
import matplotlib.pyplot as plt
nmods = len(modalities)
fig, axs = plt.subplots(1, nmods)
nframe = 0
for i, mod in enumerate(modalities):
    axs[i].imshow(images[mod]["ch0"][nframe], cmap="magma")
    axs[i].set_title(mod)
```


## 🔬 Run a parameter sweep analysis

VLab4Mic allows you to test parameter combinations for sample and image simulations.

The main method to run a parameter sweep is `run_parameter_sweep`. This is an example of its usage with default parameters:

```python
from vlab4mic.sweep_generator import run_parameter_sweep

sweep_gen = run_parameter_sweep(
    # output and analysis
    output_name="vlab_script",
    return_generator=True,
    save_sweep_images=True,
    save_analysis_results=True,
    run_analysis=True
)
```

This generates and saves a default parameter sweep. The `sweep_gen` object contains all parameters used to set and run the sweep.

##  Specify values for each parameter

You can parameterize the sweep by specifying the values or ranges to use for each parameter.  
You can parameterise by passing the values:
- as a list,
- as a tuple `(start, stop, step)`, which gives `start, start + step, ...` up to `stop` (included). This works for every parameter.

Example:

```python
from vlab4mic.sweep_generator import run_parameter_sweep

sweep_gen = run_parameter_sweep(
    structures=["7R5K",],
    probe_templates=["NPC_Nup96_Cterminal_direct",],  # Probe template tailored to 7R5K
    sweep_repetitions=20,
    # parameters for sweep
    labelling_efficiency=(0, 1, 0.25),  # 0, 0.25, 0.5, 0.75, 1
    structural_integrity=(0, 1, 0.25),  # 0, 0.25, 0.5, 0.75, 1
    structural_integrity_small_cluster=[300,],  # 1 single value 
    structural_integrity_large_cluster=[600,],  # 1 single value 
    exp_time=[0.001, 0.01,],  # 2 values
    # output and analysis
    output_name="vlab_script",
    return_generator=True,
    save_sweep_images=True,  # By default, the saving directory is set to the home path of the user
    save_analysis_results=True,
    run_analysis=True
)
```

> ⚠️ **Note:** When running a parameter sweep, all possible parameter combinations will be used.  
> For example, setting 10 values for labelling efficiencies and 10 values for particle structural_integrity will generate 100 combinations.

### 📝 Available parameters for sweeping

Each parameter in the following list is available for sweep (one or more values passed).  
If a parameter is `None`, it will not be swept and will use default values.

- probe_target_type
- probe_target_value
- probe_target_option
- probe_model
- probe_fluorophore
- probe_paratope
- probe_conjugation_target_info
- probe_secondary_epitope
- peptide_motif
- probe_distance_to_epitope
- probe_steric_hindrance
- probe_DoL
- probe_wobble_theta
- probe_tilt_theta
- labelling_efficiency
- structural_integrity
- structural_integrity_small_cluster
- structural_integrity_large_cluster
- sample_dimensions
- particle_orientations
- xy_orientations, xz_orientations, yz_orientations
- rotation_angles
- random_orientations, random_rotations
- orientation_tilt_max
- position_jitter_nm
- structure_normal_orientation
- minimal_distance
- pixelsize_nm
- lateral_resolution_nm
- axial_resolution_nm
- psf_voxel_nm
- depth_of_field_nm
- exp_time



## 🔁 Repeated realisations, distinguishability and export

Every run of a virtual sample draws its own labelling, orientation, placement and noise. `run_replicates` simulates N independent realisations at fixed parameters and returns, for each, the images and the emitter and localisation positions:

```python
from vlab4mic.experiments import run_replicates

results, experiment = run_replicates(
    n_replicates=50,
    structure="7R5K",
    probe_template="NPC_Nup96_Cterminal_direct",
    number_of_particles=1,
    multimodal=["SMLM"],
    random_seed=1,
)
results[0]["images"]["SMLM"]["ch0"]           # image of realisation 0
results[0]["positions"]["SMLM"]["ch0"]        # emitters and localisations
```

Structural distinguishability is how well two candidate structures can be told apart under stated parameters. Each image is reduced to features, a classifier is evaluated by cross-validation, and the score is the ROC AUC (0.5: indistinguishable, 1: always told apart), with a bootstrap interval, a permutation p-value (`n_permutations`) and a null control (`null_auc`: two random halves of structure A, expected near 0.5). Features: `"shape"` (default, brightness independent), `"whitened"` (size, elongation and orientation invariant), `"aspect_ratio"`, `"brightness"`, or your own function:

```python
from vlab4mic.analysis.distinguishability import distinguishability_from_replicates

score = distinguishability_from_replicates(results_a, results_b, modality="SMLM", n_permutations=200)
score["auc"], score["auc_interval"], score["p_value"], score["null_auc"]
```

To score a whole parameter sweep, compute the features of every image as sweep metrics (`feature_metrics`, passed as `custom_metrics` to `run_parameter_sweep`) and score the feature table with `distinguishability_from_features`; `distinguishability_sweep` runs both structures over a sweep in one call. The distinguishability notebook and `examples/article_figures/fig2_clathrin_distinguishability.py` show the full analysis.

Measurements on single particles (ring radius and width, apparent breaks, detected corners, resolved sites) are in `vlab4mic.analysis.particle_measures`, e.g. `ring_measures(localisations)` or `sites_resolved(localisations, 3)`.

The emitter and localisation positions of the last simulation can be exported as ThunderSTORM-style CSV tables (with a YAML file of all parameters), for raw-frame or STED simulators and localisation analysis software:

```python
experiment.export_positions("/path/to/output")
```

# 📋 Parameter tables

## 🏗️ Structure parameters

| Parameter name | Description | Notes |
| --- | --- | --- |
| **structure** | 4-letter ID for a structural model from PDB database, or path to a structure file |  |  

## 🧪 Probe parameters

| Parameter name | Description |
| --- | --- | 
| **probe_template** | Name of a pre-set probe configuration file (filename) |
| **probe_name** | Optional. Alternative name to identify this probe |
| **labelling_efficiency** | Efficiency of probe labelling (probability of probe to bind a given epitope). Float, default 1.0 |
| **probe_target_type** | Type of target: "Sequence", "Atom_residue", or "Primary" |
| **probe_target_value** | Specific value depending on the target type (e.g., sequence string, residue info, etc.) |
| **probe_target_option** | Additional option for the probe target, used for secondary epitopes |
| **probe_distance_to_epitope** | Distance from the probe paratope to the epitope, along the probe axis, in Å (structure units) |
| **probe_model** | 4-letter code for an atomic model on which to base this probe |
| **probe_fluorophore** | Fluorophore name for emitters (e.g., "AF647") |
| **probe_paratope** | If probe_model is defined, the paratope defines the anchor point of the probe |
| **probe_conjugation_target_info** | If probe_model is defined, this dictionary specifies the sites to use as probe emitters |
| **probe_DoL** | Degree of labelling: mean number of fluorophores per probe, drawn from a Poisson distribution for each probe. None uses every conjugation site; 0 gives probes without fluorophores |
| **probe_secondary_epitope** | If probe is secondary, this amino acid sequence defines the epitope on the primary antibody model |
| **probe_wobble_theta** | Maximum wobble angle in degrees: the probe axis is drawn uniformly within a cone of this half-angle around the (tilted) normal. Overrides the template value (`binding.wobble_range.theta`); 0 disables wobble |
| **probe_tilt_theta** | Mean tilt in degrees between the probe axis and the surface normal, with a random azimuth; the wobble is applied about the tilted axis. Overrides the template value (`binding.tilt`, default 0) |
| **probe_steric_hindrance** | Minimum distance between bound probes, in Å. Default ("estimate"): the largest dimension of the probe model. A probe is bound only if its epitope is at least this far from epitopes already carrying a probe; epitopes that fail the labelling-efficiency trial do not block others |
| **structure_global_normal_orientation** | How the outward direction (normal) at each epitope is computed for probe placement: `"scaling"` (default, from the centre of the structure, for convex shapes) or `"local_plane"` (from a plane fitted to neighbouring epitopes, for flat or gently curved surfaces). In sweeps: `structure_normal_orientation` |
| **peptide_motif** | Dictionary specifying motif extraction for probe target sequence |
| **as_primary** | Whether to treat the probe as a primary linker (bool) |

## 🧩 Structural Integrity parameters

| Parameter name | Description |
| --- | --- | 
| **structural_integrity** | Fraction of the epitopes kept (float, 0–1; 1 is the complete structure). The rest is removed as whole subunits, in a connected region |
| **structural_integrity_small_cluster** | Distance (Å) within which epitopes are grouped into one subunit. Must be smaller than the spacing between subunits |
| **structural_integrity_large_cluster** | Distance (Å) between subunits within which they are neighbours: the removed region grows through neighbours, and what remains stays connected |

## 🧱 Virtual sample parameters

| Parameter name | Description |
| --- | --- | 
| **virtual_sample_template** | Name of the configuration file for the virtual sample template |
| **sample_dimensions** | In nanometers, define the X, Y, and Z sizes of the field (list of float) |
| **number_of_particles** | Number of independent copies of a particle to create and distribute (int) |
| **particle_positions** | List of relative positions of particles in the field (list of np.array or list) |
| **random_orientations** | If True, each particle will be randomly assigned a new orientation (bool, default False) |
| **xy_orientations** | List of orientation directions on the xy plane to choose from |
| **xz_orientations** | List of orientation directions on the xz plane to choose from |
| **yz_orientations** | List of orientation directions on the yz plane to choose from |
| **axial_offset** | List of Z positions to choose from as offsets from the focus plane |
| **random_placing** | Define if position in field is random or the center of field (bool, default False) |
| **random_rotations** | If True, apply random rotations to particles (bool, default False) |
| **rotation_angles** | List of rotation angles to choose from |
| **minimal_distance** | Minimal allowed distance between particles (float) |
| **sample_inital_orientation** | Orientation [x, y, z] of the particle axis for every particle (also the base orientation for `orientation_tilt_max`) |
| **position_jitter_nm** | Maximum random offset (nm) of every particle, drawn anew for every virtual sample: one value for x and y, or three for x, y and z. Places particles at random positions relative to the pixels |
| **orientation_tilt_max** | Maximum tilt in degrees: each particle axis is drawn uniformly within this angle of `sample_inital_orientation` (default +z), e.g. a structure lying on the coverslip. Combine with `random_rotations` for a random in-plane rotation |
| **random_seed** | Seed for reproducible simulations; every rebuild of the virtual sample is a new, reproducible realisation |

## 🔬 Modalities parameters

| Parameter name | Description | 
| --- | --- | 
| **pixelsize_nm** | Pixel size of image in nanometers (float or int) |
| **lateral_resolution_nm** | Lateral resolution in nanometers (float or int) |
| **axial_resolution_nm** | Axial resolution in nanometers (float or int) |
| **psf_voxel_nm** | Voxel size used to render the PSF in nanometers (float or int, defaults to 10 nm) |
| **depth_of_field_nm** | Depth of field in nanometers (float or int) |
| **lateral_precision**, **axial_precision** | Localisation precision (standard deviation, nm) for localisation-based modalities (SMLM). Each localisation is displaced once by this precision |
| **nlocalisations** | Mean number of localisations per emitter (Poisson) |
| **rendering_kernel_nm** | Standard deviation (nm) of the Gaussian used to render localisations. `"precision"` (SMLM default) uses the lateral localisation precision; 0 renders a histogram. Localisations are not convolved with the modality PSF |
| **precision_model** | "fixed" (default: use lateral/axial_precision) or "photon_limited" (precision from photons per localisation, Mortensen et al. 2010; set detection_psf_sigma_nm, camera_pixelsize_nm, background_photons, excess_noise_factor, axial_precision_ratio) |
| **scanning** | Point-scanning modality: `exp_time` is the pixel dwell time and each emitter emits for the dwell time times its PSF footprint in pixels (default False) |

Detector noise is set per modality in its template: quantum efficiency (binomial), gain (deterministic, or gamma-distributed with `em_gain: true` for an EMCCD), baseline, Gaussian readout noise and analogue-to-digital conversion.

## 📸 Acquisition parameters

| Parameter name | Description | 
| --- | --- | 
| **exp_time** | Exposure time per frame in seconds (pixel dwell time for scanning modalities) (float). Photons per emitter and frame are Poisson with mean `photon_yield × exp_time` |
| **noise** | Whether to use noise at detection or not (bool) |
| **nframes** | Number of frames (int). With a fluorophore `photobleaching_rate` k (per frame), each emitter stops emitting after an exponentially distributed number of frames, so the signal decays as exp(-k·frame); set it in the fluorophore template or with `experiment.set_photobleaching_rate("AF647", k)` |

---

# 🗂️ Templates

## 🏗️ Structures

Any atomic structure in PDB/CIF format can be used in VLab4Mic.  
Below are example structures readily available for codeless notebooks and for which example probes exist.

| Structure id | Description | Database | Format used |
| --- | --- | --- | --- |
| 1XI5 | Clathrin D6 coat with auxilin J-domain | RCSB | CIF format |
| 7R5K | Human nuclear pore complex (constricted) | RCSB | CIF format |
| 3J3Y | Atomic-level structure of the entire HIV-1 capsid (186 hexamers + 12 pentamers) | RCSB | CIF format |
| 8GMO | Bacteriophage T4 capsid shell  | RCSB | CIF format |

## 🧪 Probes

Each probe is a configuration file whose parameterization models a particular type of labelling.  
For instance, NHS_ester models a direct label that targets lysine residues on any atomic model.  
Indirect probes include an atomic model for the probe itself, as is the case for GFP or an Antibody.

### Structure-independent probes

| Probe name | Description | Targets | Probe Model | Notes |
| --- | --- | --- | --- | --- |
| **NHS_ester** | Direct label for Lysine residues | Residues: LYS | NA | The location of each lysine is used as position for emitters |
| **Linker** | Indirect label modelled as a rigid spacer that binds to the epitope | NA | NA | Requires specification of target type and values |
| **Antibody** | Indirect label based on the crystallographic structure of IGG antibody against HIV-1 isolates | NA | 1HZH | Requires specification of target type and values |
| **Nanobody** | Indirect label based on the crystallographic structure of a synthetic nanobody | NA | 7MFV | Requires specification of target type and values |
| **GFP** | Indirect label based on the crystallographic structure of GFP | NA | 6YLQ | Requires specification of target type and values |
| **GFP_w_nanobody** | Indirect label based on the crystallographic structure of a nanobody in complex with eGFP | NA | 6XZF | Requires specification of target type and values |
| **mMaple** | Indirect label based on the crystallographic structure of the fluorescent protein mTFP1 | NA | 2HQK | Requires specification of target type and values |
| **SNAP-tag** | Indirect label based on the crystallographic structure of SNAP-tag with labelled with a fluorophore | NA | 6Y8P | Requires specification of target type and values |
| **Halo-tag** | Indirect label based on the crystallographic structure of HaloTag labelled with a fluorophore | NA | 5UXZ | Requires specification of target type and values |

Probe templates set the wobble (`binding.wobble_range.theta`, degrees; 10 for the antibody and nanobody probes) and the mean tilt (`binding.tilt`, degrees; 0 by default). Probe distances (`binding.distance`) are in Å.

### Structure-specific probes

| Probe name | Description | Targets | Probe Model | Notes |
| --- | --- | --- | --- | --- |
| **CCP_heavy_chain_Cterminal** | Direct probe for C terminal site of Heavy Chain of Clathrin Coated Pit | Sequence: EQATETQ | NA | Based on model 1XI5 |
| **NPC_Nup96_Cterminal_direct** | Direct probe C terminal site of Nup96 in Nuclear Pore Complex | Sequence: ELAVGSL | NA | Based on model 7R5K |
| **HIV_capsid_p24_direct** | Direct probe for HIV-1 Capsid monomer (p24) | Sequence: SPRTLNA | NA | Based on model 3J3Y |
| **anti-p24_primary_antibody_HIV** | Antibody for HIV-1 Capsid monomer (p24) | Sequence: SPRTLNA | 1HZH | Based on model 3J3Y |

## 🧱 Virtual sample

| Virtual sample name | Description | Notes |
| --- | --- | --- |
| **square1x1um_randomised** | Virtual sample of square dimensions and a single particle placed in the center |  |

## 🔬 Modalities

| Modality name | Description | PSF s.d. X,Y,Z (nm) | Image pixelsize (nm) | Notes |
| --- | --- | --- | --- | --- |
| **Widefield** | Widefield microscope | 130,130,400 | 100 | |
| **Confocal** | Confocal microscope | 100,100,300 | 70 | |
| **AiryScan** | AiryScan microscope | 60,60,230 | 40 | Narrower Gaussian, no pixel reassignment |
| **STED** | 2D STED microscope | 20,20,300 | 15 | Effective resolution; no depletion physics |
| **SMLM** | SMLM image model | 8,8,8 (emitters only) | 2 | Localisations (precision 5 nm, 5 per emitter) rendered as Gaussians of the precision, without PSF convolution |
| **Reference** | Idealised microscope | 5,5,5 | 5 | |
