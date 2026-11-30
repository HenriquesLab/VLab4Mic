import numpy as np
from pysted import base
import os
import argparse
from pathlib import Path
from matplotlib import pyplot as plt
import tifffile
import scipy.constants

# add arg parser handling
parser = argparse.ArgumentParser(description="Static STED acquisition from .npy datamap")
parser.add_argument("--datamap_path", type=str, required=True, help="Path to .npy datamap file")
args = parser.parse_args()

# Derive output stem from input datamap filename
_stem = Path(args.datamap_path).stem
if _stem.endswith('_emitters_2d'):
    _stem = _stem[:-len('_emitters_2d')]
elif _stem.endswith('_2d'):
    _stem = _stem[:-len('_2d')]
output_stem = _stem + '_pySTED'

# Hardcoded parameters
save_path = "output/"
bleach = False
pdt = 100e-6
p_ex = 50e-6
p_sted = 250e-3
pixelsize = 10e-9
dpxsz = 10e-9
fluorophore = "atto647"
noise = True
background = 0
darkcount = 0
pcef = 0.1
pdef = 0.5

if save_path and not os.path.exists(save_path):
    os.makedirs(save_path)

print("Loading datamap...")
# Load static datamap from .npy file
datamap_array = np.load(args.datamap_path)

print(f"Hardcoded parameters:")
print(f"  save_path: {save_path}")
print(f"  pixelsize: {pixelsize*1e9:.1f} nm")
print(f"  dpxsz: {dpxsz*1e9:.1f} nm")
print(f"  pdt: {pdt*1e6:.1f} µs")
print(f"  p_ex: {p_ex*1e6:.1f} µW")
print(f"  p_sted: {p_sted*1e3:.1f} mW")
print(f"  fluorophore: {fluorophore}")
print(f"  noise: {noise}\n")
frame_shape = datamap_array.shape
print(f"Datamap shape: {datamap_array.shape}")

print("Setting up the microscope...")
# Microscope setup
egfp = {"lambda_": 535e-9,
        "qy": 0.6,
        "sigma_abs": {488: 1.15e-20,
                      575: 6e-21},
        "sigma_ste": {560: 1.2e-20,
                      575: 6.0e-21,
                      580: 5.0e-21},
        "sigma_tri": 1e-21,
        "tau": 3e-09,
        "tau_vib": 1.0e-12,
        "tau_tri": 5e-6,
        "phy_react": {488: 1e-8,     # 1e-4
                      575: 1e-12},   # 1e-8
        "k_isc": 0.26e6}

# ATTO 647N (635/750 STED) - from Nature Machine Intelligence paper
# References: [1] Oracz et al. (2017), [2] ATTO 647N datasheet
atto647 = {"lambda_": 665e-9,
           "qy": 0.65,
           "sigma_abs": {635: 1.0e-20,     # Excitation at 635nm
                         750: 3.5e-25},    # STED at 750nm
           "sigma_ste": {750: 4.8e-22},    # Stimulated emission at 750nm
           "sigma_tri": 1e-21,
           "tau": 3.5e-9,
           "tau_vib": 1.0e-12,
           "tau_tri": 25e-6,
           "phy_react": {635: 1e-8,
                         750: 1e-12},
           "k_isc": 1.45}

# Select fluorophore
if fluorophore.lower() == "atto647":
    fluophore_params = atto647
    exc_wavelength = 635e-9
    sted_wavelength = 750e-9
    print(f"Using ATTO 647N (635nm exc / 750nm STED)")
else:
    fluophore_params = egfp
    exc_wavelength = 488e-9
    sted_wavelength = 575e-9
    print(f"Using EGFP (488nm exc / 575nm STED)")

# Acquisition parameters
p_ex = np.ones(frame_shape) * p_ex
min_pdt = 1e-6
pdt = np.ones(frame_shape) * pdt
roi = 'max'

# Laser and detector setup (parameters from Nature Machine Intelligence paper)
# Supplementary Tab. 1-4: Beam, Detector, and Objective parameters
laser_ex = base.GaussianBeam(exc_wavelength,
                             polarization=np.pi/2,    # left-circular
                             beta=np.pi/4)             # beam incident angle

laser_sted = base.DonutBeam(sted_wavelength,
                            polarization=np.pi/2,    # left-circular
                            beta=np.pi/4,            # beam incident angle
                            tau=400e-12,             # 400 ps pulse length
                            rate=40e6,               # 40 MHz pulse rate
                            zero_residual=0,         # donut minimum intensity ratio
                            anti_stoke=True)         # anti-stokes excitation enabled

# Detector (APD parameters from Supplementary Tab. 3)
detector = base.Detector(nairy=0.7,                  # airy disk parameter
                        noise=noise,                 # Poisson noise
                        background=background,       # background photons (Hz)
                        darkcount=darkcount,         # dark counts (Hz)
                        pcef=pcef,                   # photon collection efficiency
                        pdef=pdef,                   # photon detection efficiency
                        det_delay=750e-12,          # gating delay (750 ps)
                        det_time=8e-9)              # gating time (8 ns)

print("Detector settings:")
print(f"  noise: {detector.noise}")
print(f"  background: {detector.background} Hz")
print(f"  darkcount: {detector.darkcount} Hz")
print(f"  pcef: {detector.pcef}")
print(f"  pdef: {detector.pdef}")

# Objective (from Supplementary Tab. 4)
# Transmission is wavelength-dependent; use 0.85 for all relevant wavelengths
transmission_dict = {
    488: 0.85,   # Excitation (EGFP)
    535: 0.85,   # Emission (EGFP)
    575: 0.85,   # STED (EGFP)
    635: 0.85,   # Excitation (ATTO 647N)
    665: 0.85,   # Emission (ATTO 647N)
    750: 0.85,   # STED (ATTO 647N)
}
objective = base.Objective(f=2e-3,                  # focal length (2 mm)
                          n=1.5,                    # refractive index
                          na=1.4,                   # numerical aperture
                          transmission=transmission_dict)  # transmission by wavelength
fluo = base.Fluorescence(**fluophore_params)

# Create datamap and microscope
datamap = base.Datamap(datamap_array, dpxsz)
microscope = base.Microscope(laser_ex, laser_sted, detector, objective, fluo)

# Cache laser patterns at output pixelsize
print("Caching laser patterns...")
i_ex, i_sted, psf_det = microscope.cache(pixelsize)

# Cache laser patterns at DATAMAP pixelsize (used for actual acquisition)
print("Caching laser patterns at datamap pixelsize...")
i_ex_dmap, i_sted_dmap, psf_det_dmap = microscope.cache(dpxsz)
print(f"Beam patterns at datamap resolution (dpxsz={dpxsz*1e9:.1f}nm):")
print(f"  Excitation beam shape: {i_ex_dmap.shape}")
print(f"  STED beam shape: {i_sted_dmap.shape}")
print(f"  Detection PSF shape: {psf_det_dmap.shape}")

# Compute effective STED PSF
print("\nEffective PSF (used for convolution):")
effective_sted = microscope.get_effective(dpxsz, p_ex[0, 0], p_sted)
print(f"  STED (p_sted={p_sted*1e3:.1f}mW): {effective_sted.shape}")
print(f"  Effective PSF center value: {effective_sted[effective_sted.shape[0]//2, effective_sted.shape[1]//2]:.3e}")

# Calculate FWHM of STED PSF
center_sted = effective_sted[effective_sted.shape[0]//2, :]
half_max_sted = np.max(center_sted) / 2
fwhm_sted_pix = np.sum(center_sted > half_max_sted)
fwhm_sted_nm = fwhm_sted_pix * dpxsz * 1e9
print(f"  FWHM (STED): {fwhm_sted_pix} pixels = {fwhm_sted_nm:.1f} nm")

# Print STED PSF kernel
print("\n" + "="*60)
print("EFFECTIVE STED PSF KERNEL")
print("="*60)
effective_sted_norm = effective_sted / np.max(effective_sted)
print(effective_sted_norm)
print(f"Min: {np.min(effective_sted_norm):.3e}, Max: {np.max(effective_sted_norm):.3e}, Mean: {np.mean(effective_sted_norm):.3e}")

# Save STED PSF kernel
if save_path:
    np.save(os.path.join(save_path, "effective_psf_sted"), effective_sted)
    print(f"\nSaved PSF kernel to {save_path}:")
    print(f"  effective_psf_sted.npy")

# Visualize STED PSF kernel
fig, ax = plt.subplots(1, 1, figsize=(6, 5))
im = ax.imshow(effective_sted_norm, cmap="hot")
ax.set_title("STED PSF (normalized)")
ax.set_xlabel("x (pixels)")
ax.set_ylabel("y (pixels)")
plt.colorbar(im, ax=ax)
plt.tight_layout()
psf_viz_path = os.path.join(save_path, "effective_psf_sted.png") if save_path else "effective_psf_sted.png"
plt.savefig(psf_viz_path, dpi=150)
print(f"Saved PSF visualization to: {psf_viz_path}")
plt.close()

print("="*60 + "\n")

# Set ROI
datamap.set_roi(i_ex, roi)
frozen_datamap = np.copy(datamap.whole_datamap[datamap.roi])
print(f"ROI shape: {frozen_datamap.shape}")

# Verify minimum pdt
min_pdt_selected = np.min(pdt)
if min_pdt_selected < min_pdt:
    print("Error: pdt values below minimum!")
    exit()

sted_intensity = np.zeros(frozen_datamap.shape).astype(float)

print("\n" + "="*60)
print("ACQUISITION PARAMETERS")
print("="*60)
print(f"Datamap shape: {datamap_array.shape}")
print(f"Datamap pixel size (dpxsz): {dpxsz*1e9:.1f} nm")
print(f"STED output pixel size: {pixelsize*1e9:.1f} nm")
print(f"Excitation power (p_ex): {p_ex[0, 0]*1e6:.2f} µW")
print(f"STED power (p_sted): {p_sted*1e3:.1f} mW")
print(f"Pixel dwell time (pdt): {pdt[0, 0]*1e6:.1f} µs")
print(f"Min dwell time: {min_pdt*1e6:.1f} µs")
print(f"Bleaching enabled: {bleach}")
print(f"ROI: {roi}")
print("="*60 + "\n")

# Calculate and print bleaching rates
print("BLEACHING RATE CALCULATION")
print("="*60)

print(f"STED (p_sted = {p_sted*1e3:.1f} mW):")

# Use full laser patterns from cache (don't subset to ROI - keep at acquisition resolution)
phi_ex_sted = i_ex * p_ex[0, 0] / (scipy.constants.c * scipy.constants.h / exc_wavelength)
phi_sted_sted = i_sted * p_sted / (scipy.constants.c * scipy.constants.h / sted_wavelength)

print(f"  Laser pattern shapes: i_ex={i_ex.shape}, i_sted={i_sted.shape}")
print(f"  Photon flux shapes: phi_ex={phi_ex_sted.shape}, phi_sted={phi_sted_sted.shape}")

sted_bleach_rate = fluo.get_k_bleach(
    lambda_ex=exc_wavelength,
    lambda_sted=sted_wavelength,
    phi_ex=phi_ex_sted,
    phi_sted=phi_sted_sted,
    tau_sted=laser_sted.tau,
    tau_rep=1 / laser_sted.rate,
    dwelltime=pdt[0, 0]
)
print("ex weavelength: ", exc_wavelength)
print(f"  Bleach rate shape: {sted_bleach_rate.shape}")
print(f"  Min: {np.min(sted_bleach_rate):.3e} s⁻¹")
print(f"  Max: {np.max(sted_bleach_rate):.3e} s⁻¹")
print(f"  Mean: {np.mean(sted_bleach_rate):.3e} s⁻¹")
print(f"  Median: {np.median(sted_bleach_rate):.3e} s⁻¹")

# Save bleaching rate array if save_path is provided
if save_path:
    np.save(os.path.join(save_path, "sted_bleach_rate"), sted_bleach_rate)
    print(f"\nSaved STED bleaching rate array to {save_path}/sted_bleach_rate.npy")

print("="*60 + "\n")

print("Acquiring STED...")
sted_intensity = np.zeros(frozen_datamap.shape).astype(float)
sted_signal, sted_bleached, sted_acq_elts = microscope.get_signal_and_bleach(
    datamap, pixelsize, pdt, p_ex, p_sted,
    acquired_intensity=sted_intensity,
    bleach=bleach, update=False, seed=None)
sted_intensity = sted_acq_elts["intensity"]

print(f"STED acquisition complete!")
print(f"  Signal shape: {sted_signal.shape}, min: {np.min(sted_signal):.2e}, max: {np.max(sted_signal):.2e}, mean: {np.mean(sted_signal):.2e}")
sted_acq = sted_signal

# Save results
if save_path:
    np.save(os.path.join(save_path, "datamap"), frozen_datamap)
    np.save(os.path.join(save_path, "sted"), sted_acq)

    # Calculate resolution in pixels per micrometer for TIF metadata
    sted_resolution = 1 / (pixelsize * 1e6)
    tif_filename = f"{output_stem}.tif"
    tifffile.imwrite(os.path.join(save_path, tif_filename), sted_acq.astype(np.float32),
                     resolution=(sted_resolution, sted_resolution), resolutionunit='MICROMETER')

    print(f"\nSaved to {save_path}:")
    print(f"  datamap.npy: {frozen_datamap.shape}")
    print(f"  sted.npy: {sted_acq.shape}")
    print(f"  {tif_filename}: {sted_acq.shape} ({pixelsize*1e9:.1f} nm/pixel)")

    # Generate STED figure
    print("Generating STED figure...")
    fig, axes = plt.subplots(1, 2, figsize=(10, 5))

    axes[0].imshow(frozen_datamap, cmap='hot')
    axes[0].set_title('Ground Truth (Datamap)')
    axes[0].axis('off')

    axes[1].imshow(sted_acq, cmap='hot')
    axes[1].set_title('STED')
    axes[1].axis('off')

    plt.tight_layout()
    plt.savefig(os.path.join(save_path, "sted_result.png"), dpi=150)
    print(f"Saved sted_result.png")

print("\nDone!")
