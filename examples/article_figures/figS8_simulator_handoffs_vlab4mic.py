"""
Combined STED and SMLM VLab4Mic simulations: NUP96 with Nanobody probe, 4 DoL, variable LE.

Runs four experiments (STED 50%, STED 100%, SMLM 50%, SMLM 100%) and immediately
post-processes the resulting CSVs into 2D accumulation maps (.npy + .tif).

Hardcoded parameters - no YAML loading required.

Structure: 7R5K (Nuclear Pore Complex)
Probe: Nanobody targeting LAVGS with AF647
DoL: 4 (Degree of Labeling)
Labelling efficiency: 0.5 (50%) and 1.0 (100%)
"""

import os
from datetime import datetime
from pathlib import Path
import tifffile
import numpy as np
import pandas as pd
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
DISTANCE_TO_EPITOPE = 1.0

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
STED_ACQUISITION_PARAMS = {"exp_time": 0.005, "nframes": 1, "noise": True}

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
SMLM_ACQUISITION_PARAMS = {"exp_time": 0.005, "nframes": 1, "noise": True}

# SMLM post-processing pixel size for accumulation maps
SMLM_NPY_PIXELSIZE_NM = 2

# ============================================================================
# POST-PROCESSING PARAMETERS
# ============================================================================

# Fixed field of view matching simulation FOV (no padding)
FOV_NM = 1000  # Matches SAMPLE_DIMENSIONS XY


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


# ============================================================================
# SIMULATION HELPER FUNCTIONS
# ============================================================================


def run_sted_simulation_with_le(labelling_efficiency):
    """Run STED simulation with specified labelling efficiency."""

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

    # Set acquisition parameters
    experiment.set_modality_acq(
        modality_name="STED",
        exp_time=STED_ACQUISITION_PARAMS["exp_time"],
        nframes=STED_ACQUISITION_PARAMS["nframes"],
        noise=STED_ACQUISITION_PARAMS["noise"],
    )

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
        tif_filename = f"{timestamp}_{experiment_id}_STED_ch0_simulation.tif"
        tif_path = os.path.join(output_dir, tif_filename)

        try:
            tifffile.imwrite(tif_path, image_data)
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
            csv_filename = f"{timestamp}_{experiment_id}_{fluorophore}_emitters.csv"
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
    """Run SMLM simulation with specified labelling efficiency."""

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
        tif_filename = f"{timestamp}_{experiment_id}_SMLM_ch0_simulation.tif"
        tif_path = os.path.join(output_dir, tif_filename)

        try:
            tifffile.imwrite(tif_path, image_data)
            print(f"✓ SMLM: {tif_filename}")
            print(f"  Shape: {image_data.shape}, Range: [{image_data.min()}, {image_data.max()}]")
            print(f"  Total photons: {image_data.sum()}")
        except Exception as e:
            print(f"✗ SMLM: Failed to save TIFF - {e}")

    # Export emitters and localisations using experiment.export_positions
    print("\nExporting ground-truth emitters and simulated localisations...")
    written_paths = []
    try:
        written = experiment.export_positions(output_directory=output_dir, name=experiment_id)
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
