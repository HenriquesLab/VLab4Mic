"""
Extended Data Fig. 8a-c: photobleaching and hand-off of VLab4Mic positions to pySTED and ThunderSTORM.

(Previously figS8_simulator_handoffs_vlab4mic.py.)

Runs four VLab4Mic experiments on one nuclear pore complex (7R5K), labelled
with a nanobody against the Nup96 C-terminus (Nanobody template, target
sequence LAVGS, distance to epitope 1 nm, 4 fluorophores per nanobody on
average) at 50% and 100% labelling efficiency, with random seed 24, in a
1000 x 1000 x 100 nm field:

- STED (ATTO647N): lateral PSF sigma 20 nm, axial 300 nm (5 nm PSF voxels),
  100 nm depth of field, 10 nm pixels, 0.05 s exposure, noise on,
  photobleaching rate 0.2 per frame. The photon yield is the ATTO647N default
  (150000 per second, configs/fluorophores/ATTO647N.yaml). 100% LE: 100
  frames; 50% LE: 1 frame.
- SMLM (AF647): 5 nm lateral and axial localisation precision, 5
  localisations per emitter on average, 2 nm pixels, 0.05 s exposure, 1
  frame, noise on.

Hand-offs:
- pySTED (panels a and b). The STED emitter positions are written as a
  ThunderSTORM-style CSV table, flattened onto a 1 um, 10 nm per pixel map
  where each pixel holds the number of emitters (csv_to_npy), and passed to
  pySTED (run_pysted_on_datamap): ATTO647N photophysics as in the pySTED
  publication (Supp. Table S2), 635 nm excitation at 50 uW, 750 nm STED at
  250 mW, 100 us pixel dwell time, 10 nm pixels, bleaching and Poisson noise
  on. As for VLab4Mic, the 100% LE map is acquired for 100 frames and the 50%
  LE map for 1 frame. This replaces the separate csv_to_npy.py and
  general_acq_vlab.py (an adaptation of pySTED's general_acq.py) named in the
  Methods; neither is in the repository.
- ThunderSTORM (panel c). The SMLM localisations are exported as
  ThunderSTORM-style CSV tables (export_positions) and flattened onto a 2 nm
  per pixel map for display. The ThunderSTORM rendering (normalised Gaussians
  of 5 nm, 2 nm pixels) is done by hand in ImageJ from the
  *_localisations.csv file; it is not run by this script.

Outputs, in the experiment output directory of VLab4Mic (<date> is the day
of the run, <LE> is 50 or 100):
- <date>_ed_fig8ab_NUP96_nb4DOL_<LE>pcLE_STED_ch0_photobleaching_simulation.tif:
  VLab4Mic STED stack (panel a top row, 100% LE, frames 1, 5 and 10 picked by
  hand; panel b middle).
- <date>_ed_fig8b_NUP96_nb4DOL_<LE>pcLE_ATTO647N_emitters.csv, and its map
  ..._emitters_2d.npy and .tif: emitter positions and the 10 nm emitter map
  (panel b left).
- <date>_ed_fig8ab_NUP96_nb4DOL_<LE>pcLE_ATTO647N_photobleaching_pySTED.tif:
  pySTED stack (panel a bottom row, 100% LE; panel b right).
- <date>_ed_fig8c_NUP96_nb4DOL_<LE>pcLE_SMLM_ch0_simulation.tif: VLab4Mic
  SMLM image (panel c middle).
- The files of export_positions, named <date>_ed_fig8c_NUP96_nb4DOL_<LE>pcLE_...
  (parameters, emitters and localisations CSV tables) and the 2 nm
  localisation map *_localisations_2d.tif (panel c left; the .npy is
  deleted). The localisations CSV is the input to ThunderSTORM (panel c
  right).
Which LE is shown in panels b and c is not set here.

Run (from examples/article_figures):
    python ed_fig8abc_photobleaching_and_simulator_handoffs.py

Requirements and runtime: needs pySTED (pip install pysted), which is not a
VLab4Mic dependency. The slowest step is the pySTED acquisition of 100 frames
with bleaching on the 100 x 100 pixel map of the 100% LE sample (not timed
here). Memory use is modest: one particle, 100 x 100 pixel STED frames and a
500 x 500 pixel SMLM image.

Parameters are hardcoded below; no YAML file is read.
"""

import os
from datetime import datetime
from pathlib import Path
import tifffile
import numpy as np
import pandas as pd
import scipy.constants
from pysted import base
from vlab4mic.experiments import image_vsample
from vlab4mic.utils.io.localisation_table import write_localisation_table


# ============================================================================
# HARDCODED PARAMETERS
# ============================================================================

# Shared: Structure and probe configuration
STRUCTURE_ID = "7R5K"
RANDOM_SEED = 24

# Probe configuration (base parameters - fluorophore is modality-specific)
PROBE_TEMPLATE = "Nanobody"
PROBE_TARGET_TYPE = "Sequence"
PROBE_TARGET_VALUE = "LAVGS"
PROBE_DOL = 4
DISTANCE_TO_EPITOPE = 40.0

# Virtual sample configuration (same for both)
NUMBER_OF_PARTICLES = 1
SAMPLE_DIMENSIONS = [1000, 1000, 100]  # nm
RANDOM_ORIENTATIONS = False
RANDOM_ROTATIONS = False

# Labelling efficiencies to test
LABELLING_EFFICIENCIES = [0.5, 1.0]  # 50% and 100%

# ============================================================================
# STED-SPECIFIC PARAMETERS
# ============================================================================

STED_PROBE_NAME = "Nanobody_nb4DOL"
STED_PROBE_FLUOROPHORE = "ATTO647N"

# STED PSF Parameters (voxelsize in nm, std_devs in voxels, depth in voxels)
STED_PSF_PARAMS = {
    "std_devs": [4.0, 4.0, 60.0],
    "voxelsize": [5, 5, 5],
    "depth": 20,
}

# STED Detector pixel size (in µm) → 10 nm
STED_DETECTOR_PIXELSIZE = 0.01

# STED Acquisition parameters
STED_ACQUISITION_PARAMS = {"exp_time": 0.05, "nframes": 100, "noise": True}

# STED post-processing pixel size for accumulation maps
STED_NPY_PIXELSIZE_NM = 10

# ============================================================================
# SMLM-SPECIFIC PARAMETERS
# ============================================================================

SMLM_PROBE_NAME = "Nanobody_nb4DOL"
SMLM_PROBE_FLUOROPHORE = "AF647"

# SMLM PSF Parameters (voxelsize in nm, std_devs in voxels, depth in voxels)
SMLM_PSF_PARAMS = {
    "std_devs": [4.0, 4.0, 4.0],
    "voxelsize": [2, 2, 2],
    "depth": 50,
}

# SMLM Detector pixel size (in µm) → 2 nm
SMLM_DETECTOR_PIXELSIZE = 0.002

# SMLM Acquisition parameters
SMLM_ACQUISITION_PARAMS = {"exp_time": 0.05, "nframes": 1, "noise": True}

# SMLM post-processing pixel size for accumulation maps
SMLM_NPY_PIXELSIZE_NM = 2

# ============================================================================
# POST-PROCESSING PARAMETERS
# ============================================================================

# Fixed field of view matching simulation FOV (no padding)
FOV_NM = 1000  # Matches SAMPLE_DIMENSIONS XY

# ============================================================================
# PYSTED MICROSCOPE PARAMETERS
# ============================================================================

PYSTED_PDT = 100e-6
PYSTED_P_EX = 50e-6
PYSTED_P_STED = 250e-3
PYSTED_PIXELSIZE = 10e-9
PYSTED_DPXSZ = 10e-9
PYSTED_FLUOROPHORE = "atto647"
PYSTED_NOISE = True
PYSTED_BACKGROUND = 0
PYSTED_DARKCOUNT = 0
PYSTED_PCEF = 0.1
PYSTED_PDEF = 0.5
PYSTED_BLEACH = True
PYSTED_NUM_FRAMES = 100


# ============================================================================
# POST-PROCESSING FUNCTIONS
# ============================================================================


def npy_to_tif(npy_path):
    """
    Convert .npy file to .tif format.

    Args:
        npy_path: Path to the .npy file

    Returns:
        Path to the saved .tif file
    """
    npy_path = Path(npy_path)
    data = np.load(npy_path)
    tif_path = npy_path.with_suffix('.tif')
    tifffile.imwrite(tif_path, data)
    print(f"Saved TIFF to {tif_path}")
    return tif_path


def csv_to_npy(csv_path, pixelsize_nm=10, fov_nm=1000, save_tiff=True):
    """
    Convert vlab4mic CSV to 2D accumulation map with fixed field of view.

    Flattens the x and y columns (nm) of a ThunderSTORM-style table onto a
    square map of fov_nm / pixelsize_nm pixels, where each pixel holds the
    number of positions rounded to it (z is ignored). The map is indexed
    [x, y] and positions outside 0 to fov_nm are dropped. Writes
    <csv stem>_2d.npy (and .tif) next to the CSV. This is the csv_to_npy.py
    step of the pySTED hand-off described in the Methods.

    Args:
        csv_path: Path to input CSV file
        pixelsize_nm: Pixel size in nanometers
        fov_nm: Field of view in nanometers (default: 1000nm, matching simulation)
        save_tiff: If True, also save as TIFF format (default: True)

    Returns:
        Dictionary with output paths: {'npy': npy_path, 'tif': tif_path (if save_tiff)}
    """
    csv_path = Path(csv_path)

    # Read CSV
    df = pd.read_csv(csv_path)

    # Calculate array size in pixels for fixed FOV
    array_size_px = int(np.round(fov_nm / pixelsize_nm))

    # Create output array
    accum_2d = np.zeros((array_size_px, array_size_px), dtype=np.uint32)

    # Convert nm coordinates to pixel coordinates
    # Assumes coordinates range 0-fov_nm
    x_px = df['x [nm]'].values / pixelsize_nm
    y_px = df['y [nm]'].values / pixelsize_nm

    # Round to nearest pixel
    x_px_int = np.round(x_px).astype(int)
    y_px_int = np.round(y_px).astype(int)

    # Only keep points within array bounds
    valid = (x_px_int >= 0) & (x_px_int < array_size_px) & (y_px_int >= 0) & (y_px_int < array_size_px)
    x_px_int = x_px_int[valid]
    y_px_int = y_px_int[valid]

    # Accumulate counts
    for i in range(len(x_px_int)):
        accum_2d[x_px_int[i], y_px_int[i]] += 1

    # Save 2D map
    output_2d_path = csv_path.parent / f"{csv_path.stem}_2d.npy"
    np.save(output_2d_path, accum_2d)
    print(f"Saved 2D accumulation map ({array_size_px}×{array_size_px}px, {fov_nm}×{fov_nm}nm) to {output_2d_path}")

    results = {'npy': output_2d_path}

    # Convert to TIFF if requested
    if save_tiff:
        tif_path = npy_to_tif(output_2d_path)
        results['tif'] = tif_path

    return results


def run_pysted_on_datamap(datamap_path, output_dir, output_stem):
    """
    Run pysted STED simulation on a 2D datamap (.npy file).

    The general_acq_vlab.py step of the Methods: an adaptation of pySTED's
    general_acq.py example. Builds a pySTED microscope with the PYSTED_*
    settings and ATTO647N photophysics, and acquires the emitter map with
    bleaching. A map whose path contains "50pcLE" is acquired for 1 frame,
    any other for PYSTED_NUM_FRAMES (100) frames; frame k uses seed
    RANDOM_SEED + k. Prints the FWHM of the effective STED PSF.

    Args:
        datamap_path: Path to the .npy datamap file
        output_dir: Output directory for results
        output_stem: Output file stem (without extension)

    Output:
        <output_dir>/<output_stem>.tif, float32, one frame or a stack, with
        a 10 nm pixel size in its resolution tags.
    """
    datamap_path = Path(datamap_path)
    output_dir = Path(output_dir)

    # Set random seed for reproducible photobleaching
    np.random.seed(RANDOM_SEED)

    # Determine if this is 50% or 100% LE from the filename
    is_50_le = "50pcLE" in str(datamap_path)

    # Vary parameters based on labelling efficiency
    if is_50_le:
        num_frames = 1
        bleach_enabled = True
        print(f"\n  Running pysted on {datamap_path.name} (50% LE: 1 frame with bleaching)...")
    else:
        num_frames = PYSTED_NUM_FRAMES
        bleach_enabled = PYSTED_BLEACH
        print(f"\n  Running pysted on {datamap_path.name} (100% LE: {num_frames} frames with bleaching)...")

    # Load datamap
    datamap_array = np.load(datamap_path)
    frame_shape = datamap_array.shape

    # Determine wavelengths based on fluorophore
    if PYSTED_FLUOROPHORE.lower() == "atto647":
        # ATTO 647N (635/750 STED)
        fluophore_params = {
            "lambda_": 665e-9,
            "qy": 0.65,
            "sigma_abs": {635: 1.0e-20, 750: 3.5e-25},
            "sigma_ste": {750: 4.8e-22},
            "sigma_tri": 1e-21,
            "tau": 3.5e-9,
            "tau_vib": 1.0e-12,
            "tau_tri": 25e-6,
            "phy_react": {635: 1e-8, 750: 1e-12},
            "k_isc": 1.45,
        }
        exc_wavelength = 635e-9
        sted_wavelength = 750e-9
    else:
        # EGFP (488/575 STED)
        fluophore_params = {
            "lambda_": 535e-9,
            "qy": 0.6,
            "sigma_abs": {488: 1.15e-20, 575: 6e-21},
            "sigma_ste": {560: 1.2e-20, 575: 6.0e-21, 580: 5.0e-21},
            "sigma_tri": 1e-21,
            "tau": 3e-09,
            "tau_vib": 1.0e-12,
            "tau_tri": 5e-6,
            "phy_react": {488: 1e-8, 575: 1e-12},
            "k_isc": 0.26e6,
        }
        exc_wavelength = 488e-9
        sted_wavelength = 575e-9

    # Acquisition parameters (broadcast to frame shape)
    p_ex = np.ones(frame_shape) * PYSTED_P_EX
    pdt = np.ones(frame_shape) * PYSTED_PDT
    roi = 'max'

    # Laser setup
    laser_ex = base.GaussianBeam(
        exc_wavelength,
        polarization=np.pi / 2,  # left-circular
        beta=np.pi / 4,
    )

    laser_sted = base.DonutBeam(
        sted_wavelength,
        polarization=np.pi / 2,  # left-circular
        beta=np.pi / 4,
        tau=400e-12,  # 400 ps pulse length
        rate=40e6,  # 40 MHz pulse rate
        zero_residual=0,  # donut minimum intensity ratio
        anti_stoke=True,
    )

    # Detector setup
    detector = base.Detector(
        nairy=0.7,
        noise=PYSTED_NOISE,
        background=PYSTED_BACKGROUND,
        darkcount=PYSTED_DARKCOUNT,
        pcef=PYSTED_PCEF,
        pdef=PYSTED_PDEF,
        det_delay=750e-12,
        det_time=8e-9,
    )

    # Objective
    transmission_dict = {
        488: 0.85, 535: 0.85, 575: 0.85, 635: 0.85, 665: 0.85, 750: 0.85,
    }
    objective = base.Objective(
        f=2e-3,  # focal length (2 mm)
        n=1.5,  # refractive index
        na=1.4,  # numerical aperture
        transmission=transmission_dict,
    )

    # Create microscope
    fluo = base.Fluorescence(**fluophore_params)
    datamap = base.Datamap(datamap_array, PYSTED_DPXSZ)
    microscope = base.Microscope(laser_ex, laser_sted, detector, objective, fluo)

    # Cache laser patterns
    i_ex, i_sted, psf_det = microscope.cache(PYSTED_PIXELSIZE)
    i_ex_dmap, i_sted_dmap, psf_det_dmap = microscope.cache(PYSTED_DPXSZ)

    # Compute effective STED PSF and calculate FWHM
    effective_sted = microscope.get_effective(PYSTED_DPXSZ, p_ex[0, 0], PYSTED_P_STED)

    # Calculate FWHM of STED PSF (lateral)
    center_sted = effective_sted[effective_sted.shape[0]//2, :]
    half_max_sted = np.max(center_sted) / 2
    fwhm_sted_pix = np.sum(center_sted > half_max_sted)
    fwhm_sted_nm = fwhm_sted_pix * PYSTED_DPXSZ * 1e9

    print(f"    PSF (lateral): {fwhm_sted_nm:.1f} nm FWHM ({fwhm_sted_pix} pixels)")

    # Set ROI
    datamap.set_roi(i_ex, roi)
    frozen_datamap = np.copy(datamap.whole_datamap[datamap.roi])

    # Calculate bleach rate
    phi_ex_sted = i_ex * p_ex[0, 0] / (scipy.constants.c * scipy.constants.h / exc_wavelength)
    phi_sted_sted = i_sted * PYSTED_P_STED / (scipy.constants.c * scipy.constants.h / sted_wavelength)

    sted_bleach_rate = fluo.get_k_bleach(
        lambda_ex=exc_wavelength,
        lambda_sted=sted_wavelength,
        phi_ex=phi_ex_sted,
        phi_sted=phi_sted_sted,
        tau_sted=laser_sted.tau,
        tau_rep=1 / laser_sted.rate,
        dwelltime=pdt[0, 0],
    )

    # Acquire STED stack
    sted_stack = []
    for frame_idx in range(num_frames):
        sted_intensity = np.zeros(frozen_datamap.shape).astype(float)
        # Use frame-specific seed for reproducible but varying photobleaching
        frame_seed = RANDOM_SEED + frame_idx
        sted_signal, sted_bleached, sted_acq_elts = microscope.get_signal_and_bleach(
            datamap,
            PYSTED_PIXELSIZE,
            pdt,
            p_ex,
            PYSTED_P_STED,
            acquired_intensity=sted_intensity,
            bleach=bleach_enabled,
            update=bleach_enabled,
            seed=frame_seed,
        )
        sted_stack.append(sted_signal)

    # Convert stack to array
    sted_stack = np.array(sted_stack)
    if num_frames == 1:
        sted_acq = sted_stack[0]
    else:
        sted_acq = sted_stack

    # Save results - only final 3D TIFF output
    sted_resolution = 1 / (PYSTED_PIXELSIZE * 1e6)
    tif_filename = f"{output_stem}.tif"
    tif_path = output_dir / tif_filename

    tifffile.imwrite(
        tif_path,
        sted_acq.astype(np.float32),
        resolution=(sted_resolution, sted_resolution),
        resolutionunit="MICROMETER",
    )

    print(f"    ✓ Saved pysted output to {tif_filename}")


# ============================================================================
# SIMULATION HELPER FUNCTIONS
# ============================================================================


def run_sted_simulation_with_le(labelling_efficiency):
    """
    Run STED simulation with specified labelling efficiency.

    Builds the nanobody-labelled NPC with ATTO647N, sets the STED PSF
    (STED_PSF_PARAMS), 10 nm pixels and photobleaching rate 0.2, and acquires
    100 frames at 100% LE or 1 frame at 50% LE. Writes the STED image as a
    TIFF and the emitter positions as a ThunderSTORM-style CSV per
    fluorophore in the experiment output directory.

    Returns:
        (experiment, images, noiseless, emitters_csv_paths), the last a
        dictionary of CSV paths by fluorophore.
    """

    le_percent = int(labelling_efficiency * 100)

    print("\n" + "=" * 70)
    print(f"STED VLAB4MIC SIMULATION - {le_percent}% LABELLING EFFICIENCY")
    print("=" * 70)
    print(f"Structure: {STRUCTURE_ID}")
    print(
        f"Probe: {STED_PROBE_NAME} targeting {PROBE_TARGET_VALUE} with {STED_PROBE_FLUOROPHORE}"
    )
    print(f"DoL: {PROBE_DOL}, Labelling efficiency: {labelling_efficiency * 100:.0f}%")
    print(f"Particles: {NUMBER_OF_PARTICLES}, Dimensions: {SAMPLE_DIMENSIONS} nm")
    print(f"Random seed: {RANDOM_SEED}")
    print("=" * 70 + "\n")

    # Create virtual sample with imaging experiment
    print("Creating virtual sample and imaging experiment...")
    images, noiseless, experiment = image_vsample(
        structure=STRUCTURE_ID,
        probe_template=PROBE_TEMPLATE,
        probe_name=STED_PROBE_NAME,
        probe_target_type=PROBE_TARGET_TYPE,
        probe_target_value=PROBE_TARGET_VALUE,
        probe_fluorophore=STED_PROBE_FLUOROPHORE,
        probe_DoL=PROBE_DOL,
        labelling_efficiency=labelling_efficiency,
        probe_distance_to_epitope=DISTANCE_TO_EPITOPE,
        number_of_particles=NUMBER_OF_PARTICLES,
        sample_dimensions=SAMPLE_DIMENSIONS,
        random_orientations=RANDOM_ORIENTATIONS,
        random_rotations=RANDOM_ROTATIONS,
        random_seed=RANDOM_SEED,
        multimodal=["STED"],
        run_simulation=False,
        clear_experiment=True,
    )

    # Update STED modality parameters
    print("\nUpdating STED parameters...")
    psf = STED_PSF_PARAMS
    voxel_size_nm = psf["voxelsize"][0]
    std_devs_nm = [s * voxel_size_nm for s in psf["std_devs"]]
    psf_voxel_nm = voxel_size_nm
    pixel_size_nm = STED_DETECTOR_PIXELSIZE * 1000
    depth_of_field_nm = psf["depth"] * voxel_size_nm

    print(
        f"  STED: lateral={std_devs_nm[0]:.1f}nm, "
        f"axial={std_devs_nm[2]:.1f}nm, pixel={pixel_size_nm:.1f}nm"
    )

    experiment.update_modality(
        modality_name="STED",
        lateral_resolution_nm=std_devs_nm[0],
        axial_resolution_nm=std_devs_nm[2],
        psf_voxel_nm=psf_voxel_nm,
        depth_of_field_nm=depth_of_field_nm,
        pixelsize_nm=pixel_size_nm,
    )

    # Set acquisition parameters - vary based on labelling efficiency
    if labelling_efficiency == 0.5:
        # 50% LE: single frame, with photobleaching
        nframes_sted = 1
        bleach_rate = 0.2
        print(f"  50% LE: Single frame with photobleaching")
    else:
        # 100% LE: full stack with photobleaching
        nframes_sted = STED_ACQUISITION_PARAMS["nframes"]
        bleach_rate = 0.2
        print(f"  100% LE: {nframes_sted} frames with photobleaching")

    experiment.set_modality_acq(
        modality_name="STED",
        exp_time=STED_ACQUISITION_PARAMS["exp_time"],
        nframes=nframes_sted,
        noise=STED_ACQUISITION_PARAMS["noise"],
    )

    # Set photobleaching rate (0.2 for both labelling efficiencies)
    experiment.set_photobleaching_rate(STED_PROBE_FLUOROPHORE, bleach_rate)
    print(f"  Noise: {STED_ACQUISITION_PARAMS['noise']}, Photobleaching rate: {bleach_rate}")

    # Run the simulation
    print("\nRunning simulation...")
    images, noiseless = experiment.run_simulation()

    # Get output directory from experiment
    output_dir = experiment.output_directory

    # Generate output filename
    timestamp = datetime.now().strftime("%Y%m%d")
    experiment_id = f"NUP96_nb4DOL_{le_percent}pcLE"

    # Save results
    print("\n" + "=" * 70)
    print("SAVING RESULTS")
    print("=" * 70)

    emitters_csv_paths = {}

    if "STED" in images:
        image_data = images["STED"]["ch0"]
        tif_filename = f"{timestamp}_ed_fig8ab_{experiment_id}_STED_ch0_photobleaching_simulation.tif"
        tif_path = os.path.join(output_dir, tif_filename)

        try:
            # Set resolution metadata: 10 nm/pixel = 100 pixels/µm
            sted_resolution = 1 / (pixel_size_nm * 1e-6)
            tifffile.imwrite(tif_path, image_data, resolution=(sted_resolution, sted_resolution), resolutionunit='MICROMETER')
            print(f"✓ STED: {tif_filename}")
            print(f"  Shape: {image_data.shape}, Range: [{image_data.min()}, {image_data.max()}]")
            print(f"  Total photons: {image_data.sum()}")
        except Exception as e:
            print(f"✗ STED: Failed to save TIFF - {e}")

    # Export emitters
    print("\nExporting emitter coordinates...")
    try:
        field_emitters = experiment.exported_coordinate_field["field_emitters"]
        for fluorophore, emitters in field_emitters.items():
            csv_filename = f"{timestamp}_ed_fig8b_{experiment_id}_{fluorophore}_emitters.csv"
            csv_path = os.path.join(output_dir, csv_filename)
            write_localisation_table(csv_path, emitters, photons=None)
            emitters_csv_paths[fluorophore] = csv_path
            print(f"✓ {csv_filename} ({len(emitters)} emitters)")
    except Exception as e:
        print(f"Note: Could not export emitters - {e}")

    print("\n" + "=" * 70)
    print("STED SIMULATION COMPLETE")
    print("=" * 70 + "\n")

    return experiment, images, noiseless, emitters_csv_paths


def run_smlm_simulation_with_le(labelling_efficiency):
    """
    Run SMLM simulation with specified labelling efficiency.

    Builds the nanobody-labelled NPC with AF647 and images it by SMLM (5 nm
    lateral and axial precision, 5 localisations per emitter, 2 nm pixels,
    1 frame). Writes the SMLM image as a TIFF and, with export_positions,
    the parameters and the emitter and localisation tables (CSV) in the
    experiment output directory.

    Returns:
        (experiment, images, noiseless, written_paths), the last the list of
        files written by export_positions.
    """

    le_percent = int(labelling_efficiency * 100)

    print("\n" + "=" * 70)
    print(f"SMLM VLAB4MIC SIMULATION - {le_percent}% LABELLING EFFICIENCY")
    print("=" * 70)
    print(f"Structure: {STRUCTURE_ID}")
    print(
        f"Probe: {SMLM_PROBE_NAME} targeting {PROBE_TARGET_VALUE} with {SMLM_PROBE_FLUOROPHORE}"
    )
    print(f"DoL: {PROBE_DOL}, Labelling efficiency: {labelling_efficiency * 100:.0f}%")
    print(f"Particles: {NUMBER_OF_PARTICLES}, Dimensions: {SAMPLE_DIMENSIONS} nm")
    print(f"Random seed: {RANDOM_SEED}")
    print("=" * 70 + "\n")

    # Create virtual sample with imaging experiment
    print("Creating virtual sample and imaging experiment...")
    images, noiseless, experiment = image_vsample(
        structure=STRUCTURE_ID,
        probe_template=PROBE_TEMPLATE,
        probe_name=SMLM_PROBE_NAME,
        probe_target_type=PROBE_TARGET_TYPE,
        probe_target_value=PROBE_TARGET_VALUE,
        probe_fluorophore=SMLM_PROBE_FLUOROPHORE,
        probe_DoL=PROBE_DOL,
        labelling_efficiency=labelling_efficiency,
        probe_distance_to_epitope=DISTANCE_TO_EPITOPE,
        number_of_particles=NUMBER_OF_PARTICLES,
        sample_dimensions=SAMPLE_DIMENSIONS,
        random_orientations=RANDOM_ORIENTATIONS,
        random_rotations=RANDOM_ROTATIONS,
        random_seed=RANDOM_SEED,
        multimodal=["SMLM"],
        run_simulation=False,
        clear_experiment=True,
    )

    # Update SMLM modality parameters
    print("\nUpdating SMLM parameters...")
    psf = SMLM_PSF_PARAMS
    voxel_size_nm = psf["voxelsize"][0]
    psf_voxel_nm = voxel_size_nm
    pixel_size_nm = SMLM_DETECTOR_PIXELSIZE * 1000
    depth_of_field_nm = psf["depth"] * voxel_size_nm

    print(
        f"  SMLM: lateral precision=5nm, "
        f"axial=5nm, pixel={pixel_size_nm:.1f}nm"
    )

    experiment.update_modality(
        modality_name="SMLM",
        psf_voxel_nm=psf_voxel_nm,
        depth_of_field_nm=depth_of_field_nm,
        pixelsize_nm=pixel_size_nm,
        lateral_precision=5,
        axial_precision=5,
        nlocalisations=5,
    )

    # Set acquisition parameters
    experiment.set_modality_acq(
        modality_name="SMLM",
        exp_time=SMLM_ACQUISITION_PARAMS["exp_time"],
        nframes=SMLM_ACQUISITION_PARAMS["nframes"],
        noise=SMLM_ACQUISITION_PARAMS["noise"],
    )

    print(f"  Noise: {SMLM_ACQUISITION_PARAMS['noise']}")

    # Run the simulation
    print("\nRunning simulation...")
    images, noiseless = experiment.run_simulation()

    # Get output directory from experiment
    output_dir = experiment.output_directory

    # Generate output filename
    timestamp = datetime.now().strftime("%Y%m%d")
    experiment_id = f"NUP96_nb4DOL_{le_percent}pcLE"

    # Save results
    print("\n" + "=" * 70)
    print("SAVING RESULTS")
    print("=" * 70)

    if "SMLM" in images:
        image_data = images["SMLM"]["ch0"]
        tif_filename = f"{timestamp}_ed_fig8c_{experiment_id}_SMLM_ch0_simulation.tif"
        tif_path = os.path.join(output_dir, tif_filename)

        try:
            # Set resolution metadata: 2 nm/pixel = 500 pixels/µm
            smlm_pixel_size_nm = SMLM_DETECTOR_PIXELSIZE * 1000
            smlm_resolution = 1 / (smlm_pixel_size_nm * 1e-6)
            tifffile.imwrite(tif_path, image_data, resolution=(smlm_resolution, smlm_resolution), resolutionunit='MICROMETER')
            print(f"✓ SMLM: {tif_filename}")
            print(f"  Shape: {image_data.shape}, Range: [{image_data.min()}, {image_data.max()}]")
            print(f"  Total photons: {image_data.sum()}")
        except Exception as e:
            print(f"✗ SMLM: Failed to save TIFF - {e}")

    # Export emitters and localisations using experiment.export_positions
    print("\nExporting ground-truth emitters and simulated localisations...")
    written_paths = []
    try:
        written = experiment.export_positions(output_directory=output_dir, name=f"ed_fig8c_{experiment_id}")
        written_paths = written if written else []
        print(f"✓ Exported emitters and localisations for {experiment_id}")
        if written_paths:
            for path in written_paths:
                print(f"  - {Path(path).name}")
    except Exception as e:
        print(f"Note: Could not export positions - {e}")

    print("\n" + "=" * 70)
    print("SMLM SIMULATION COMPLETE")
    print("=" * 70 + "\n")

    return experiment, images, noiseless, written_paths


# ============================================================================
# MAIN: RUN ALL FOUR EXPERIMENTS AND POST-PROCESS
# ============================================================================

if __name__ == "__main__":
    print("\n" + "=" * 70)
    print("COMBINED STED + SMLM COMPARATIVE STUDY")
    print("=" * 70)
    print(f"Running {len(LABELLING_EFFICIENCIES) * 2} experiments (STED + SMLM × 2 LE)")
    print(f"LE values: {[f'{le*100:.0f}%' for le in LABELLING_EFFICIENCIES]}")
    print("=" * 70)

    # ========================================================================
    # STED SIMULATIONS
    # ========================================================================
    print("\n" + "=" * 70)
    print("RUNNING STED SIMULATIONS")
    print("=" * 70)

    sted_results = {}
    for le in LABELLING_EFFICIENCIES:
        (
            experiment,
            images,
            noiseless,
            emitters_csv_paths,
        ) = run_sted_simulation_with_le(le)
        output_dir = experiment.output_directory
        le_percent = int(le * 100)

        sted_results[le_percent] = {
            "experiment": experiment,
            "images": images,
            "noiseless": noiseless,
            "emitters_csv_paths": emitters_csv_paths,
        }

        # Post-process STED emitters CSVs → 2D maps
        print("\nPost-processing STED emitters CSVs...")
        for fluorophore, csv_path in emitters_csv_paths.items():
            try:
                result = csv_to_npy(
                    csv_path,
                    pixelsize_nm=STED_NPY_PIXELSIZE_NM,
                    fov_nm=FOV_NM,
                    save_tiff=True,
                )
                print(
                    f"  ✓ {Path(csv_path).stem} → {Path(result['npy']).name}, {Path(result['tif']).name}"
                )

                # Run pysted simulation on the generated 2D emitter map
                npy_path = result['npy']
                # Extract base name (remove "_emitters_2d" suffix)
                npy_stem = Path(npy_path).stem
                if npy_stem.endswith('_emitters_2d'):
                    base_name = npy_stem[:-len('_emitters_2d')]
                else:
                    base_name = npy_stem

                # Construct pysted output stem with photobleaching suffix (all runs have bleaching);
                # the pySTED stack is in panels a and b (ed_fig8ab), the emitter map in b (ed_fig8b)
                pysted_stem = f"{base_name}_photobleaching_pySTED".replace("_ed_fig8b_", "_ed_fig8ab_", 1)

                run_pysted_on_datamap(npy_path, output_dir, pysted_stem)

            except Exception as e:
                print(f"  ✗ Failed to process {csv_path}: {e}")

    # ========================================================================
    # SMLM SIMULATIONS
    # ========================================================================
    print("\n" + "=" * 70)
    print("RUNNING SMLM SIMULATIONS")
    print("=" * 70)

    smlm_results = {}
    for le in LABELLING_EFFICIENCIES:
        (
            experiment,
            images,
            noiseless,
            written_paths,
        ) = run_smlm_simulation_with_le(le)
        output_dir = experiment.output_directory
        le_percent = int(le * 100)
        smlm_results[le_percent] = {
            "experiment": experiment,
            "images": images,
            "noiseless": noiseless,
            "written_paths": written_paths,
        }

        # Post-process SMLM localisations CSVs → 2D maps (keep TIFF only)
        print("\nPost-processing SMLM localisations CSVs...")
        for path in written_paths:
            if "localisations" in path and path.endswith(".csv"):
                try:
                    result = csv_to_npy(
                        path,
                        pixelsize_nm=SMLM_NPY_PIXELSIZE_NM,
                        fov_nm=FOV_NM,
                        save_tiff=True,
                    )
                    # Remove .npy file, keep only TIFF
                    npy_file = Path(result["npy"])
                    tif_file = result.get("tif")
                    if npy_file.exists():
                        npy_file.unlink()
                        print(
                            f"  ✓ {Path(path).stem} → {Path(tif_file).name} (removed .npy)"
                        )
                    else:
                        print(f"  ✓ {Path(path).stem} → {Path(tif_file).name}")
                except Exception as e:
                    print(f"  ✗ Failed to process {path}: {e}")

    # ========================================================================
    # SUMMARY COMPARISON
    # ========================================================================
    print("\n" + "=" * 70)
    print("SUMMARY: COMBINED STED + SMLM COMPARISON")
    print("=" * 70)

    for le_percent in sorted(LABELLING_EFFICIENCIES):
        le_percent_int = int(le_percent * 100)

        # STED results
        if le_percent_int in sted_results:
            sted = sted_results[le_percent_int]
            if "STED" in sted["images"]:
                img_data = sted["images"]["STED"]["ch0"]
                emitters = sted["experiment"].exported_coordinate_field["field_emitters"]
                total_emitters = sum(len(e) for e in emitters.values())

                print(f"\n{le_percent_int}% LE - STED:")
                print(f"  Max photons: {img_data.max()}")
                print(f"  Mean photons/pixel: {img_data.mean():.3f}")
                print(f"  Total photons: {img_data.sum()}")
                print(f"  Total emitters: {total_emitters}")

        # SMLM results
        if le_percent_int in smlm_results:
            smlm = smlm_results[le_percent_int]
            if "SMLM" in smlm["images"]:
                img_data = smlm["images"]["SMLM"]["ch0"]
                emitters = smlm["experiment"].exported_coordinate_field["field_emitters"]
                total_emitters = sum(len(e) for e in emitters.values())

                print(f"\n{le_percent_int}% LE - SMLM:")
                print(f"  Max intensity: {img_data.max()}")
                print(f"  Mean intensity/pixel: {img_data.mean():.3f}")
                print(f"  Total intensity: {img_data.sum()}")
                print(f"  Total emitters: {total_emitters}")

    print("\n" + "=" * 70)
    print("ALL SIMULATIONS AND POST-PROCESSING COMPLETE")
    print("=" * 70)
    print(f"Output directory: {output_dir}\n")
