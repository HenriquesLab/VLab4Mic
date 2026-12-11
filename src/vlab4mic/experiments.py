"""
High-level interface to set up and run VLab4Mic simulations.

ExperimentParametrisation holds every module of a simulation (structure,
probes, virtual sample, imaging modalities and acquisition settings) and
builds them on request. The module-level functions generate_virtual_sample,
build_virtual_microscope, image_vsample and run_replicates wrap it for
common workflows.
"""
from dataclasses import dataclass, field, fields
from typing import List, Dict
import numpy as np
import vlab4mic
from .workflows import (
    load_structure,
    create_imaging_system,
    particle_from_structure,
    field_from_particle,
    generate_multi_imaging_modalities,
)
from .utils.transform.points_transforms import apply_euler_rotation
from .generate import coordinates_field
from .utils.data_format.structural_format import label_builder_format
from .utils.data_format import configuration_format
import os
from vlab4mic.utils.io.yaml_functions import load_yaml
import numpy as np
import os
import copy
import tifffile as tif
from vlab4mic.utils.io import yaml_functions
from IPython.utils import io
from pathlib import Path
import sys
from datetime import datetime

IN_COLAB = "google.colab" in sys.modules
if os.environ.get("VLAB4MIC_OUTPUT_DIR"):
    # set by the user, e.g. by generate_figures.py to collect the article figures
    output_path = Path(os.environ["VLAB4MIC_OUTPUT_DIR"]).expanduser()
elif IN_COLAB:
    output_path = "/content/vlab4mic_outputs"
else:
    output_path = Path.home() / "vlab4mic_outputs"


if not os.path.exists(output_path):
    os.makedirs(output_path)


@dataclass
class ExperimentParametrisation:
    """
    Parameters and generated objects of a VLab4Mic simulation.

    On creation, reads the local configuration files (structures, probes,
    fluorophores, modalities) and builds an example experiment (structure
    1XI5, NHS_ester probe and the example modalities).

    Parameters
    ----------
    :param experiment_id : str, optional
        Name used for the outputs of run_simulation.
    :param random_seed : int, optional
        Seed for the experiment. Each virtual sample build draws its own
        seed from it, so repeated builds are independent but the sequence
        is reproducible. None (default) uses fresh entropy.

    Other fields are filled by the methods and need not be given.
    """
    experiment_id: str = "vLab4mic_experiment"
    structure_id: str = "1XI5"
    structure_format: str = "CIF"
    configuration_path: str = ""
    structure_label: str = "NHS_ester"
    fluorophore_id: str = "AF647"
    coordinate_field_id: str = "square1x1um_randomised"
    selected_mods: Dict[str, int] = field(default_factory=dict)
    imaging_modalities: Dict[str, int] = field(default_factory=dict)
    probe_parameters: Dict[str, int] = field(default_factory=dict)
    structural_integrity_eps: Dict[str, int] = field(default_factory=dict)
    sweep_pars: Dict[str, int] = field(default_factory=dict)
    objects_created: Dict[str, int] = field(default_factory=dict)
    output_directory: str = None
    example_structures = ["3J3Y", "7R5K", "1XI5", "8GMO"]
    example_modalities = ["Widefield", "Confocal", "AiryScan", "STED", "SMLM"]
    random_seed: int = None

    def __post_init__(self):
        self.output_directory = str(output_path)
        self.replicates_directory = None
        pck_dir = os.path.dirname(os.path.abspath(vlab4mic.__file__))
        local_dir = os.path.join(pck_dir, "configs")
        self.configuration_path = local_dir
        self.structure_path = None
        # keep track of objects created
        self.objects_created = dict(
            structure=False,
            particle=False,
            exported_coordinate_field=False,
            coordinate_field=False,
            imager=False,
            output_reference=False,
        )
        self.virtualsample_params = dict()
        self.structural_integrity_eps["structural_integrity"] = None
        self.structural_integrity_eps["eps1"] = None
        self.structural_integrity_eps["eps2"] = None
        self.structural_integrity_eps["use_structural_integrity"] = False
        # read information of local modalities configuration
        modalities_dir = os.path.join(local_dir, "modalities")
        modalities_names_list = []
        modality_parameters = {}
        self.config_modalities = dict()
        for mods in os.listdir(modalities_dir):
            if (
                os.path.splitext(mods)[-1] == ".yaml"
                and "_template" not in mods
            ):
                modalities_names_list.append(os.path.splitext(mods)[0])
        for mod in modalities_names_list:
            mod_info, mod_configuration = (
                configuration_format.compile_modality_parameters(
                    mod, local_dir
                )
            )
            modality_parameters[mod] = mod_info
            self.config_modalities[mod] = mod_configuration
        self.local_modalities_names = modalities_names_list
        self.local_modalities_parameters = modality_parameters
        probes_dir = os.path.join(local_dir, "probes")
        structure_dir = os.path.join(local_dir, "structures")
        self.config_probe_params = {}
        self.config_probe_models_names = []
        self.config_global_probes_names = []
        self.config_probe_per_structure_names = {}
        for p_file in os.listdir(probes_dir):
            if (
                os.path.splitext(p_file)[-1] == ".yaml"
                and "_template" not in p_file
            ):
                label_config_path = os.path.join(probes_dir, p_file)
                label_parmeters = vlab4mic.load_yaml(label_config_path)
                # print(label_parmeters)
                lablname = os.path.splitext(p_file)[0]
                if "Mock" in label_parmeters["known_targets"]:
                    self.config_probe_models_names.append(lablname)
                    self.config_probe_params[lablname] = label_parmeters
                elif "Generic" in label_parmeters["known_targets"]:
                    self.config_global_probes_names.append(lablname)
                    self.config_probe_params[lablname] = label_parmeters
                else:
                    self.config_probe_params[lablname] = label_parmeters
                    for struct in label_parmeters["known_targets"]:
                        if (
                            struct
                            in self.config_probe_per_structure_names.keys()
                        ):
                            self.config_probe_per_structure_names[
                                struct
                            ].append(lablname)
                        else:
                            self.config_probe_per_structure_names[struct] = [
                                lablname,
                            ]
        self.demo_structures = []
        # get available structure IDs
        self.structures_info_list = dict()
        structure_dir = os.path.join(self.configuration_path, "structures")
        fluorophores_dir = os.path.join(
            self.configuration_path, "fluorophores"
        )
        self.fluorophore_parameters = dict()
        for file in os.listdir(fluorophores_dir):
            if (
                os.path.splitext(file)[-1] == ".yaml"
                and "_template" not in file
            ):
                fluorophore_id = os.path.splitext(file)[0]
                self.fluorophore_parameters[fluorophore_id] = load_yaml(
                    os.path.join(fluorophores_dir, file)
                )
        self.fluorophore_parameters_template = load_yaml(
            os.path.join(fluorophores_dir, "_template_.yaml")
        )
        probes_dir = os.path.join(self.configuration_path, "probes")
        modalities_dir = os.path.join(self.configuration_path, "modalities")
        for file in os.listdir(structure_dir):
            if (
                os.path.splitext(file)[-1] == ".yaml"
                and "_template" not in file
            ):
                structure_params = load_yaml(os.path.join(structure_dir, file))
                struct_id = structure_params["model"]["ID"]
                if struct_id in self.example_structures:
                    strict_title = structure_params["model"]["title"]
                    id_title = struct_id + ": " + strict_title
                    self.structures_info_list[id_title] = struct_id
                    self.demo_structures.append(id_title)
        self.config_directories = dict(
            structure=structure_dir,
            fluorophores=fluorophores_dir,
            probes=probes_dir,
            modalities=modalities_dir,
            base=self.configuration_path,
        )
        param_settings_file = os.path.join(
            self.config_directories["base"], "parameter_settings.yaml"
        )
        self.param_settings = yaml_functions.load_yaml(param_settings_file)
        self.results = dict()
        self.create_example_experiment()
        self.modality_noise_images = dict()
        if self.random_seed is not None:
            np.random.seed(self.random_seed)
        # generator of child seeds: every virtual sample built by this
        # experiment gets its own seed, so repeated builds are independent
        # realisations, and the whole sequence is reproducible from
        # random_seed
        self._seed_generator = None
        self.now = datetime.now()  # dd/mm/YY H:M:S
        self.date_as_string = self.now.strftime("%Y%m%d") + "_"

    def _next_field_seed(self):
        """
        Seed for the next virtual sample build.

        Returns
        -------
        int or None
            A new seed drawn from the experiment seed generator, or None if
            the experiment has no random_seed (fresh entropy is then used).
        """
        if self.random_seed is None:
            return None
        if getattr(self, "_seed_generator", None) is None:
            self._seed_generator = np.random.default_rng(self.random_seed)
        return int(self._seed_generator.integers(2**32))

    def select_structure(self, structure_id="1XI5", build=True, structure_path:str = None):
        """
        Select a molecular structure by its identifier and optionally build the structure module.

        Parameters
        ----------
        :param structure_id : str, optional
            The identifier of the structure to select. Default is "1XI5".
        :param build : bool, optional
            If True, triggers the build process for the structure module. Default is True.
        :param structure_path : str, optional
            Path to a PDB/CIF file to load instead of a local structure; its
            extension sets the structure format. Default is None.

        Returns
        -------
        None
        """
        if structure_path is not None:
            self.structure_path = structure_path
            self.structure_id = structure_id
            self.structure_format = structure_path.split(".")[-1].upper()
        else:
            self.structure_path = None
            self.structure_id = structure_id
        if build:
            self.build(modules=["structure"])

    def clear_structure(self):
        """
        Clear the current structure by resetting the structure ID and related parameters.
        This method sets the structure ID and path to None and resets the structure object if it exists.

        Returns
        -------
        None
        """
        self.structure_id = None
        self.structure_path = None
        if self.generators_status("structure"):
            self.structure = None
        self.objects_created["structure"] = False
        print("Structure cleared")

    def add_modality(self, modality_name, save=False, modality_template=None, **kwargs):
        """
        Add a new imaging modality to the experiment.

        If the specified modality name exists in the local modalities, it copies the parameters from the local template.
        Otherwise, it uses `modality_template` (or 'Widefield') as a template to create a new modality,
        which is then also registered as a local modality.
        Additional parameters for the modality can be specified via keyword arguments and will override the defaults.
        The acquisition parameters are set to their defaults (see set_modality_acq).

        Parameters
        ----------
        :param modality_name : str
            The name of the modality to add.
        :param save : bool, optional
            If True, saves the modality output. Default is False.
        :param modality_template : str, optional
            Local modality used as template for a new modality name. Default is None ("Widefield").
        :param **kwargs
            Arbitrary keyword arguments to override or set specific modality parameters.

        Returns
        -------
        None
        """
        if modality_name in self.local_modalities_names:
            self.imaging_modalities[modality_name] = copy.deepcopy(
                self.local_modalities_parameters[modality_name]
            )
            for param, value in kwargs.items():
                self.imaging_modalities[modality_name][param] = value
            self.set_modality_acq(modality_name, save=save)
        else:
            print(
                f"Modality {modality_name} not found in demo modalities. Using template to create new."
            )
            if modality_template is not None:
                template_modality = modality_template
            else:
                template_modality = "Widefield"
            print(f"Using {template_modality} as template.")
            self.imaging_modalities[modality_name] = copy.deepcopy(
                self.local_modalities_parameters[template_modality]
            )
            self.imaging_modalities[modality_name]["modality"] = modality_name
            for param, value in kwargs.items():
                self.imaging_modalities[modality_name][param] = value
            self.set_modality_acq(modality_name, save=save)
            self.local_modalities_names.append(modality_name)
            self.local_modalities_parameters[modality_name] = copy.deepcopy(
                self.imaging_modalities[modality_name]
            )
        keys = list(self.imaging_modalities[modality_name].keys())
        if "emitters" not in keys or  self.imaging_modalities[modality_name]["emitters"] is None:
            self.imaging_modalities[modality_name]["emitters"] = dict()
            self.imaging_modalities[modality_name]["emitters"]["lateral_precision"] = None
            self.imaging_modalities[modality_name]["emitters"]["axial_precision"] = None
            self.imaging_modalities[modality_name]["emitters"]["nlocalisations"] = None

    def update_modality(
        self,
        modality_name,
        pixelsize_nm: float = None,
        lateral_resolution_nm: float = None,
        axial_resolution_nm: float = None,
        psf_voxel_nm: float = None,
        depth_of_field_nm: float = None,
        remove=False,
        lateral_precision = None,
        axial_precision = None,
        nlocalisations = None,
        simulate_localistations = True,
        **kwargs,
    ):
        """
        Update or remove an imaging modality's parameters.

        This method allows updating specific parameters of an imaging modality, such as pixel size, lateral and axial resolution,
        PSF voxel size, depth of field, point scanning and localisation settings.
        If `remove` is True, the modality is removed from the internal dictionaries.

        Parameters
        ----------
        :param modality_name : str
            The name of the imaging modality to update or remove.
        :param pixelsize_nm : float, optional
            The new pixel size in nanometers. If provided, updates the detector pixel size.
            It does not need to be a multiple of the PSF voxel size.
        :param lateral_resolution_nm : float, optional
            Standard deviation of the PSF in x and y, in nanometers.
        :param axial_resolution_nm : float, optional
            Standard deviation of the PSF in z, in nanometers.
        :param psf_voxel_nm : float, optional
            The new PSF voxel size in nanometers. If provided, updates the PSF voxel size for all axes,
            keeping the physical PSF widths and depth of field.
        :param depth_of_field_nm : float, optional
            Depth of field in nanometers. Sets the PSF depth, in voxels of the current PSF voxel size.
        :param remove : bool, optional
            If True, removes the specified modality from the internal dictionaries. Default is False.
        :param lateral_precision : float, optional
            Lateral localisation precision (standard deviation) in nanometers, for localisation-based modalities.
        :param axial_precision : float, optional
            Axial localisation precision (standard deviation) in nanometers, for localisation-based modalities.
        :param nlocalisations : float, optional
            Mean number of localisations per emitter, for localisation-based modalities.
        :param simulate_localistations : bool, optional
            If False, emitters are imaged directly instead of as localisations: lateral_precision,
            axial_precision and nlocalisations are set to None and the localisation keyword
            arguments are ignored. Default is True.
        :param **kwargs
            scanning (bool): point-scanning modality, for which exp_time is
            the pixel dwell time (see Imager.get_photon_exposure).
            Localisation settings for localisation-based modalities:
            rendering_kernel_nm (standard deviation in nm of the Gaussian
            used to render localisations; "precision" uses the lateral
            localisation precision, the SMLM default; 0 renders a histogram),
            precision_model ("fixed" or "photon_limited"),
            detection_psf_sigma_nm, camera_pixelsize_nm, background_photons,
            excess_noise_factor and axial_precision_ratio.
            See Imager.get_localisation_precision.

        Notes
        -----
        After updating any parameters, the imaging modality is reconfigured in the imager,
        which must already exist. Other keyword arguments are ignored.
        """
        if remove:
            self.imaging_modalities.pop(modality_name, None)
            self.selected_mods.pop(modality_name, None)
        else:
            changes = False
            if psf_voxel_nm is not None:
                psf_params = self.imaging_modalities[modality_name]["psf_params"]
                old_voxel = psf_params["voxelsize"]
                # PSF widths and depth are stored in voxels: convert them so
                # the physical PSF and depth of field do not change
                psf_params["std_devs"] = [
                    sd * old / psf_voxel_nm
                    for sd, old in zip(psf_params["std_devs"], old_voxel)
                ]
                if psf_params.get("depth") is not None:
                    psf_params["depth"] = int(
                        round(psf_params["depth"] * old_voxel[2] / psf_voxel_nm)
                    )
                psf_params["voxelsize"] = [
                    psf_voxel_nm,
                    psf_voxel_nm,
                    psf_voxel_nm,
                ]
                changes = True
            if pixelsize_nm is not None:
                self.imaging_modalities[modality_name]["detector"][
                    "pixelsize"
                ] = (pixelsize_nm / 1000)
                changes = True
            if lateral_resolution_nm is not None:
                voxel_size = self.imaging_modalities[modality_name][
                    "psf_params"
                ]["voxelsize"][0]
                self.imaging_modalities[modality_name]["psf_params"][
                    "std_devs"
                ][0] = (lateral_resolution_nm / voxel_size)
                self.imaging_modalities[modality_name]["psf_params"][
                    "std_devs"
                ][1] = (lateral_resolution_nm / voxel_size)
                changes = True
            if axial_resolution_nm is not None:
                voxel_size = self.imaging_modalities[modality_name][
                    "psf_params"
                ]["voxelsize"][0]
                self.imaging_modalities[modality_name]["psf_params"][
                    "std_devs"
                ][2] = (axial_resolution_nm / voxel_size)
                changes = True
            if depth_of_field_nm is not None:
                depth_in_slices = None
                voxel_size = self.imaging_modalities[modality_name][
                    "psf_params"
                ]["voxelsize"][2]
                depth = int(depth_of_field_nm / voxel_size)
                self.imaging_modalities[modality_name]["psf_params"][
                    "depth"
                ] = depth
                changes = True
            if kwargs.get("scanning") is not None:
                # point-scanning: exp_time is the pixel dwell time
                self.imaging_modalities[modality_name]["detector"]["scanning"] = bool(
                    kwargs["scanning"]
                )
                changes = True
            if simulate_localistations:
                for key in (
                    "rendering_kernel_nm",
                    "precision_model",
                    "detection_psf_sigma_nm",
                    "camera_pixelsize_nm",
                    "background_photons",
                    "excess_noise_factor",
                    "axial_precision_ratio",
                ):
                    if kwargs.get(key) is not None:
                        self.imaging_modalities[modality_name]["emitters"][key] = kwargs[key]
                        changes = True
                if lateral_precision is not None:
                    self.imaging_modalities[modality_name]["emitters"]["lateral_precision"] = lateral_precision
                    changes = True
                if axial_precision is not None:
                    self.imaging_modalities[modality_name]["emitters"]["axial_precision"] = axial_precision
                    changes = True
                if nlocalisations is not None:
                    self.imaging_modalities[modality_name]["emitters"]["nlocalisations"] = nlocalisations
                    changes = True
            else:
                self.imaging_modalities[modality_name]["emitters"]["lateral_precision"] = None
                self.imaging_modalities[modality_name]["emitters"]["axial_precision"] = None
                self.imaging_modalities[modality_name]["emitters"]["nlocalisations"] = None
                changes = True
            if changes:
                self.imager.set_imaging_modality(
                    **self.imaging_modalities[modality_name]
                )

    def set_modality_acq(
        self,
        modality_name,
        exp_time=0.001,
        noise=True,
        save=False,
        nframes=1,
        channels=[
            "ch0",
        ],
        **kwargs,
    ):
        """
        Configure and set acquisition parameters for a specified imaging modality.

        Parameters
        ----------
        :param modality_name : str
            The name of the imaging modality to configure.
        :param exp_time : float, optional
            Exposure time per frame in seconds. Default is 0.001. For
            point-scanning modalities (detector scanning: true) it is the
            pixel dwell time.
        :param noise : bool, optional
            Whether to include noise in the acquisition. Default is True.
        :param save : bool, optional
            Whether to save the acquired data. Default is False.
        :param nframes : int, optional
            Number of frames to acquire. Default is 1.
        :param channels : list of str, optional
            List of channel names to use. Default is ["ch0"].
        :param **kwargs
            Ignored; accepted so that a dictionary of modality and acquisition
            parameters can be passed whole.

        Notes
        -----
        If the specified modality is not available in `self.imaging_modalities`, a message is printed and no action is taken.
        Acquisition parameters are formatted using `configuration_format.format_modality_acquisition_params` and stored in `self.selected_mods`.
        """
        if modality_name in self.imaging_modalities.keys():
            self.selected_mods[modality_name] = (
                configuration_format.format_modality_acquisition_params(
                    exp_time, noise, save, nframes, channels
                )
            )
        else:
            print("Modality not selected")

    def clear_modalities(self):
        """
        Clear all selected imaging modalities and their acquisition parameters.
        This method removes every modality from the `imaging_modalities` and `selected_mods` dictionaries
        and discards the imager.

        Returns
        -------
        None
        """
        modality_names = list(self.imaging_modalities.keys())
        for modality_name in modality_names:
            self.update_modality(modality_name, remove=True)
        if self.generators_status("imager"):
            self.imager = None
            self.objects_created["imager"] = False
        print("All modalities cleared")

    def reset_to_defaults(self, module="acquisitions", **kwargs):
        """
        Reset the acquisition parameters of every selected modality to their default values.

        Parameters
        ----------
        :param module : str, optional
            The module to reset. Only "acquisitions" is supported. Default is "acquisitions".
        :param **kwargs
            Acquisition parameters passed to set_modality_acq instead of the defaults.

        Returns
        -------
        None
        """
        if module == "acquisitions":
            for mod_name in self.selected_mods.keys():
                self.set_modality_acq(mod_name, **kwargs)

    def _build_structure(self, keep=True):
        """
        Build the structure object for the experiment and store it.

        Loads the structure from structure_path if set, otherwise from the
        local configuration of structure_id.

        Parameters
        ----------
        :param keep : bool, optional
            Unused; the structure is always stored. Default is True.

        Returns
        -------
        None
        """
        if self.structure_id and self.structure_path:
            struct, struct_param = load_structure(
                self.structure_id, self.configuration_path, self.structure_path, self.structure_format
            )
            self.structure = struct
            self.objects_created["structure"] = True
        elif self.structure_id:
            struct, struct_param = load_structure(
                self.structure_id, self.configuration_path
            )
            self.structure = struct
            self.objects_created["structure"] = True
        else:
            print("No structure ID")

    def _build_label(self, lab_eff=1, keep=False, **kwargs):
        """
        Return the configuration of every probe in the experiment.

        Parameters
        ----------
        :param lab_eff : float, optional
            Unused (each probe keeps its own labelling efficiency). Default is 1.
        :param keep : bool, optional
            Unused. Default is False.
        :param **kwargs
            Unused.

        Returns
        -------
        list
            Copies of the probe parameter dictionaries in probe_parameters.
        """
        labels_list = []
        for probe_name, probe_params in self.probe_parameters.items():
            labels_list.append(
                copy.deepcopy(self.probe_parameters[probe_name])
                #
            )
        return labels_list

    def _check_if_structural_integrity(self):
        """
        Check if structural_integrity parameters are set and update the use_structural_integrity flag.

        Returns
        -------
        None
        """
        if (
            self.structural_integrity_eps["structural_integrity"] is not None
            and self.structural_integrity_eps["eps1"]
            and self.structural_integrity_eps["eps2"]
        ):
            self.structural_integrity_eps["use_structural_integrity"] = True
        else:
            self.structural_integrity_eps["use_structural_integrity"] = False

    def _build_particle(self, lab_eff=1.0, structural_integrity_build=None, keep=False):
        """
        Build the labelled particle from the structure and probes, and set its structural integrity.

        Structural integrity from structural_integrity_eps is applied only if
        it is fully set (see set_structural_integrity); otherwise the
        particle is complete (integrity 1).

        Parameters
        ----------
        :param lab_eff : float, optional
            Unused (each probe keeps its own labelling efficiency). Default is 1.0.
        :param structural_integrity_build : float or None, optional
            Structural integrity to use instead of the stored value. Default is None.
        :param keep : bool, optional
            If True, store the particle in the experiment. Default is False.

        Returns
        -------
        particle or None
            The particle object if created, else None (no structure or no probes).
        """
        if self.generators_status("structure"):
            self._check_if_structural_integrity()
            labels_list = self._build_label(lab_eff=lab_eff)
            if len(labels_list) > 0:
                particle, label_params_list = particle_from_structure(
                    self.structure, labels_list, self.configuration_path
                )
                if self.structural_integrity_eps["use_structural_integrity"]:
                    if structural_integrity_build is not None:
                        structural_integrity = structural_integrity_build
                    else:
                        structural_integrity = self.structural_integrity_eps["structural_integrity"]
                    particle.add_structural_integrity(
                        eps1=self.structural_integrity_eps["eps1"],
                        xmer_neigh_distance=self.structural_integrity_eps["eps2"],
                        integrity=structural_integrity,
                    )
                else:
                    particle.add_structural_integrity(
                        integrity=1,
                    )
                if keep:
                    self.particle = particle
                    self.objects_created["particle"] = True
                return particle

    def _build_coordinate_field(
        self,
        use_self_particle=True,
        keep=False,
        coordinate_field_path=None,
        **kwargs,
    ):
        """
        Build the coordinate field (virtual sample), either from the current particle or as a minimal field.

        Uses virtualsample_params and a new seed from the experiment seed
        generator, so each call is an independent realisation. Resets
        exported_coordinate_field to None before building.

        Parameters
        ----------
        :param use_self_particle : bool, optional
            If True, use the current particle to build the field. Default is True.
        :param keep : bool, optional
            If True, store the field in the experiment. Default is False.
        :param coordinate_field_path : str or None, optional
            Unused. Default is None.
        :param **kwargs
            Additional keyword arguments for field creation.

        Returns
        -------
        exported_field or None
            The exported field if built from the particle; None for a minimal field.
        """
        self.exported_coordinate_field = None
        if use_self_particle and self.generators_status("particle"):
            print("creating field from existing particle")
            exported_field, fieldobject = field_from_particle(
                self.particle, **self.virtualsample_params, random_seed=self._next_field_seed(), **kwargs
            )
            self.virtualsample_params["minimal_distance"] = (
                fieldobject.molecules_params["minimal_distance"]
            )
            if keep:
                self.exported_coordinate_field = exported_field
                self.objects_created["exported_coordinate_field"] = True
                self.coordinate_field = fieldobject
                self.objects_created["coordinate_field"] = True
            return exported_field
        else:
            # create minimal field
            fieldobject = coordinates_field.create_min_field(
                **self.virtualsample_params, random_seed=self._next_field_seed(), **kwargs
            )
            exported_field = fieldobject.export_field()
            if keep:
                self.exported_coordinate_field = exported_field
                self.objects_created["exported_coordinate_field"] = True
                self.coordinate_field = fieldobject
                self.objects_created["coordinate_field"] = True

    def _build_imager(self, use_local_field=False, prints=True):
        """
        Build the imager object for the experiment using the selected imaging modalities.

        Acquisition parameters of every selected modality are reset to their
        defaults, using all channels of the imager.

        Parameters
        ----------
        :param use_local_field : bool, optional
            If True, use the local exported coordinate field. Default is False.
        :param prints : bool, optional
            If True, print status messages. Default is True.

        Returns
        -------
        None
        """
        if self.imaging_modalities:
            # print(f"Using selected mods: {self.imaging_modalities.keys()}")
            mods_list = list(self.imaging_modalities.keys())
            if use_local_field and self.generators_status(
                "exported_coordinate_field"
            ):
                self.imager, modality_parameters = create_imaging_system(
                    exported_field=self.exported_coordinate_field,
                    modalities_id_list=mods_list,
                    mod_params=self.imaging_modalities,
                    config_dir=self.configuration_path,
                    fluorophore_parameters=self.fluorophore_parameters,
                )
            else:
                if prints:
                    print(
                        "Local field missing or unused. Creating imager without particles"
                    )
                self.imager, modality_parameters = create_imaging_system(
                    modalities_id_list=mods_list,
                    mod_params=self.imaging_modalities,
                    config_dir=self.configuration_path,
                    fluorophore_parameters=self.fluorophore_parameters
                )
            # update the base acquisition parameters to consider all channels
            imager_channels = []
            anymod = list(self.imager.modalities.keys())[0]
            for chann in self.imager.modalities[anymod]["filters"].keys():
                imager_channels.append(chann)
            nchannels = len(imager_channels)
            self.reset_to_defaults(module="acquisitions", channels=imager_channels)
            self.objects_created["imager"] = True
        else:
            self.imager = None
            print("No modalities")

    def _gen_modality_noise_images(self):
        """Store a noise-only image (exposure time 0) per modality in modality_noise_images."""
        for modality_name in self.imager.modalities.keys():
            self.modality_noise_images[modality_name], _beads, _im_noiseless, _b_noiseless = self.imager.generate_imaging(
                modality=modality_name,
                noise=True, exp_time=0)

    def generators_status(self, generator_name):
        """
        Return whether the specified object has been built.

        Parameters
        ----------
        :param generator_name : str
            Key of objects_created, e.g. "structure", "particle", "coordinate_field" or "imager".

        Returns
        -------
        bool
            The flag stored in objects_created for generator_name.

        Raises
        ------
        KeyError
            If the specified generator_name does not exist in objects_created.
        """
        return self.objects_created[generator_name]

    def build(
        self,
        use_locals=True,
        modules: list = [
            "all",
        ],
        **kwargs,
    ):
        """
        Build various simulation objects based on the specified modules.

        Parameters
        ----------
        :param use_locals : bool, optional
            If True, store the particle and virtual sample in the experiment, build the virtual sample
            from the stored particle and the imager from the stored virtual sample. Default is True.
        :param modules : list, optional
            List of module names to build. If "all" is included, builds all available modules: "structure", "particle", "coordinate_field", and "imager". Default is ["all"].
        :param **kwargs
            Unused.

        Notes
        -----
        The order of building is: structure, particle, coordinate_field, imager.
        """
        print("Building objects")
        if "all" in modules:
            build_list = [
                "structure",
                "particle",
                "coordinate_field",
                "imager",
            ]
        else:
            build_list = modules
        if "structure" in build_list:
            self._build_structure()
        if "particle" in build_list:
            self._build_particle(keep=use_locals)
        if "coordinate_field" in build_list:
            self._build_coordinate_field(
                use_self_particle=use_locals, keep=use_locals
            )
        if "imager" in build_list:
            self._build_imager(use_local_field=use_locals)

    def _gen_reference(
        self, write=False, keep=False, ref_acq_pars=None, modality_wise=False
    ):
        """
        Calculate a reference image of the virtual sample by using the ideal parameters for each of the parameters to sweep.

        Requires sweep_pars with an "ideal" value per parameter, including "labelling_efficiency". If modality_wise is True, a reference is calculated for each modality with that modality's parameters. Otherwise (default), it will use the Reference modality configuration to generate an idealised image as reference for each modality.

        Parameters
        ----------
        :param write : bool, optional
            Whether to write the reference image to disk. Default is False.
        :param keep : bool, optional
            If True, store the reference in the experiment. Default is False.
        :param ref_acq_pars : dict or None, optional
            Acquisition parameters for the reference. Default is None.
        :param modality_wise : bool, optional
            If True, calculate reference for each modality. Default is False.

        Returns
        -------
        tuple
            (_reference, _reference_parameters)
        """
        reference_pars = dict()
        output_name = "REFERENCE_"
        # get ideal parameters for virtual sample
        for param_name, param_settings in self.sweep_pars.items():
            reference_pars[param_name] = param_settings["ideal"]
        print(reference_pars)
        # generate particle
        tmp_particle = self._build_particle(
            lab_eff=reference_pars["labelling_efficiency"], keep=True
        )
        # use particle to create new field
        tmp_exported_field = self._build_coordinate_field()
        # create ideal image modality
        if modality_wise:
            self.imager.import_field(**tmp_exported_field)
            _reference = generate_multi_imaging_modalities(
                image_generator=self.imager,
                experiment_name=output_name,
                savingdir=self.output_directory,
                write=write,
            )
        else:
            reference_imager, ref_modality_parameters = create_imaging_system(
                modalities_id_list=["Reference"],
                config_dir=self.configuration_path,
                fluorophore_parameters=self.fluorophore_parameters
            )
            reference_imager.import_field(**tmp_exported_field)
            # make a copy
            _reference = dict()
            _reference_parameters = dict()
            for mod_name in list(self.imager.modalities.keys()):
                _reference_iteration = generate_multi_imaging_modalities(
                    image_generator=reference_imager,
                    experiment_name=output_name,
                    acquisition_param=ref_acq_pars,
                    savingdir=self.output_directory,
                    write=write,
                )
                _reference[mod_name] = _reference_iteration["Reference"]
                imager_scale = reference_imager.roi_params["scale"]
                scalefactor = np.ceil(
                    imager_scale / 1e-9
                )  # resulting pixel size in nanometers
                _reference_parameters[mod_name] = dict(
                    ref_pixelsize=reference_imager.modalities["Reference"][
                        "detector"
                    ]["pixelsize"]
                    * scalefactor
                )
        if keep:
            self.experiment_reference = _reference
            self.objects_created["output_reference"] = True
        return _reference, _reference_parameters

    def clear_labelled_structure(self):
        """Remove all probes and the labelled particle (see remove_probes)."""
        self.remove_probes()

    def clear_virtual_sample(self):
        """Discard the exported virtual sample, if a virtual sample has been built."""
        if self.generators_status("coordinate_field"):
            self.exported_coordinate_field = None
            self.objects_created["exported_coordinate_field"] = False
        print("Virtual sample cleared")

    def create_example_experiment(self):
        """
        Set up and build the default experiment: structure 1XI5, the
        NHS_ester probe, the current virtual sample parameters and the
        example modalities.
        """
        with io.capture_output() as captured:
            self.select_structure("1XI5", build=False)
            self.add_probe()
            self.set_virtualsample_params()
            for modality_name in self.example_modalities:
                self.add_modality(modality_name)
            self.build()
        print("Experiment created with default parameters")

    def clear_experiment(self):
        """
        Clear the structure, probes, virtual sample, modalities and results of the experiment.
        """
        self.clear_structure()
        self.clear_labelled_structure()
        self.clear_virtual_sample()
        self.clear_modalities()
        self.results = dict()

    def run_replicates(
        self,
        n_replicates: int,
        modality: str = "All",
        export_directory: str = None,
        name: str = None,
        stack_images: bool = True,
    ):
        """
        Simulate independent realisations of the virtual sample at fixed parameters.

        Each realisation rebuilds the virtual sample from the current
        particle and parameters, so it has its own random labelling
        (labelling efficiency, steric exclusion, degree of labelling, wobble
        and tilt), structural integrity, particle placement and orientation,
        and its own photon and detector noise. With a random_seed, the
        sequence of realisations is reproducible. Requires a built particle
        and imager; the last realisation is kept as the experiment's
        virtual sample.

        When export_directory is given, a new directory
        <export_directory>/<name>_replicates (with a counter if it exists)
        is created, and the parameters and the emitter and localisation
        tables of every realisation are written there (see
        export_positions), with names starting with rep000, rep001, ...,
        and so are the images (see stack_images). The directory used is
        kept in replicates_directory (None if nothing was written).

        Parameters
        ----------
        :param n_replicates : int
            Number of realisations.
        :param modality : str, optional
            Modality to image, or "All" (default) for every selected modality.
        :param export_directory : str, optional
            Parent directory for the outputs (see above). None (default)
            writes nothing.
        :param name : str, optional
            Name used for the image files and the replicates directory.
            Default: experiment_id.
        :param stack_images : bool, optional
            If True (default), write one TIFF per modality and channel with
            the realisations one after the other
            (<name>_<modality>_<channel>.tiff); if the realisations differ in
            image size, one file per realisation is written instead. If
            False, always write one file per realisation
            (<name>_<modality>_<channel>_rep000.tiff, ...).

        Returns
        -------
        list of dict
            One dictionary per realisation with keys "replicate" (index),
            "images" and "images_noiseless" ({modality: {channel: array}}),
            "positions" (emitters and localisations, see
            Imager.get_positions) and "field_emitters" (emitter coordinates
            of the virtual sample per fluorophore).
        """
        if name is None:
            name = self.experiment_id
        if export_directory is not None:
            export_directory = self._replicates_directory(export_directory, name)
        self.replicates_directory = export_directory
        results = []
        for replicate in range(int(n_replicates)):
            self.build(modules=["coordinate_field"], use_locals=True)
            self.imager.import_field(**self.exported_coordinate_field)
            images, images_noiseless = self.run_simulation(modality=modality)
            results.append(
                dict(
                    replicate=replicate,
                    images=images,
                    images_noiseless=images_noiseless,
                    positions=copy.deepcopy(self.imager.get_positions()),
                    field_emitters=copy.deepcopy(
                        self.exported_coordinate_field["field_emitters"]
                    ),
                )
            )
            if export_directory is not None:
                self.export_positions(
                    export_directory, name=f"rep{replicate:03d}"
                )
        if export_directory is not None and results:
            self._save_replicate_images(
                results, export_directory, name, stack_images=stack_images
            )
        return results

    def _replicates_directory(self, parent_directory: str, name: str):
        """
        Create a new directory for the outputs of run_replicates.

        The directory is <parent_directory>/<name>_replicates, with a counter
        (_1, _2, ...) if it exists, so earlier results are kept.

        Returns
        -------
        str
            Path of the directory created.
        """
        base = os.path.join(parent_directory, f"{name}_replicates")
        out_dir = base
        count = 1
        while os.path.exists(out_dir):
            out_dir = f"{base}_{count}"
            count += 1
        os.makedirs(out_dir)
        return out_dir

    def _save_replicate_images(
        self, results, output_directory: str, name: str, stack_images: bool = True
    ):
        """
        Write the images of run_replicates results as TIFF files.

        Parameters
        ----------
        :param results : list of dict
            Output of run_replicates.
        :param output_directory : str
            Directory to write to.
        :param name : str
            Text the file names start with.
        :param stack_images : bool, optional
            If True (default), one stack per modality and channel with the
            realisations one after the other, as in SweepGenerator.save_images;
            one file per realisation if they differ in image size. If False,
            always one file per realisation.

        Returns
        -------
        list of str
            Paths of the files written.
        """
        written = []
        for modality, channels in results[0]["images"].items():
            for channel in channels:
                replicates = [
                    np.asarray(r["images"][modality][channel]) for r in results
                ]
                base = f"{name}_{modality}_{channel}"
                shapes = {np.shape(replicate)[1:] for replicate in replicates}
                if stack_images and len(shapes) == 1:
                    path = os.path.join(output_directory, base + ".tiff")
                    tif.imwrite(path, np.concatenate(replicates))
                    written.append(path)
                else:
                    for i, replicate in enumerate(replicates):
                        path = os.path.join(output_directory, f"{base}_rep{i:03d}.tiff")
                        tif.imwrite(path, replicate)
                        written.append(path)
        return written

    def export_positions(self, output_directory: str = None, modality: str = None, name: str = ""):
        """
        Write emitter and localisation tables of the last simulation.

        For every modality, channel and fluorophore of the last
        run_simulation, writes the true emitter positions and, for
        localisation-based modalities (e.g. SMLM), the simulated
        localisations, as ThunderSTORM-style CSV files (columns id, frame,
        x [nm], y [nm], z [nm], intensity [photon], uncertainty [nm]).
        Coordinates are in nm from the origin of the imaged field. These
        tables are the hand-off to raw-frame or STED simulators and to
        localisation analysis software. The experiment parameters are
        also written (see save_parameters).

        Parameters
        ----------
        :param output_directory : str, optional
            Directory to write to. Default: the experiment output directory.
        :param modality : str, optional
            Modality to export. Default: all modalities imaged.
        :param name : str, optional
            Text added to the file names.

        Returns
        -------
        list of str
            Paths of the files written, starting with the parameters file.
        """
        if output_directory is None:
            output_directory = self.output_directory
        os.makedirs(output_directory, exist_ok=True)
        written = [self.save_parameters(output_directory, name=name)]
        previous_dir = getattr(self.imager, "writing_dir", None)
        self.imager.set_writing_directory(os.path.join(output_directory, ""))
        try:
            positions = self.imager.get_positions()
            modalities = [modality] if modality is not None else list(positions.keys())
            for mod in modalities:
                for ch, per_fluo in positions.get(mod, {}).items():
                    for fluo, record in per_fluo.items():
                        notes = "_".join(x for x in [name, str(mod), str(ch), str(fluo)] if x)
                        written.extend(self.imager.write_positions(record, notes))
        finally:
            if previous_dir is not None:
                self.imager.set_writing_directory(previous_dir)
        return written

    def run_simulation(
        self,
        name="vlab4mic_experiment",
        acq_params=None,
        save=False,
        modality="All",
        **kwargs,
    ):
        """
        Run a simulation for the specified imaging modality or all modalities.

        Builds the imager first if needed.

        Parameters
        ----------
        :param name : str, optional
            Name used for output files. Default is "vlab4mic_experiment". With modality "All",
            experiment_id is used instead when set.
        :param acq_params : dict or None, optional
            Acquisition parameters per modality, used only with modality "All". If None, uses self.selected_mods.
            A single modality always uses its entry in self.selected_mods.
        :param save : bool, optional
            Whether to write the images and the experiment parameters (see save_parameters)
            to the experiment output directory. Default is False.
        :param modality : str, optional
            The imaging modality to simulate. If "All", simulates every modality in the acquisition
            parameters. Default is "All".
        :param **kwargs
            Unused.

        Returns
        -------
        tuple of dict, or None
            (images, images_noiseless), each {modality: {channel: array}}. With modality "All",
            images is also stored in self.results. None if the imager could not be created.
        """
        if not self.generators_status("imager"):
            self.build(modules="imager")
            if self.imager is None:
                print("Imager not created. Cannot run simulation.")
                return None
        if modality == "All":
            print("Simulating all modalities")
            if acq_params is None:
                acq_params = self.selected_mods
            if self.experiment_id:
                name = self.experiment_id
            simulation_output, simulation_output_noiseless = generate_multi_imaging_modalities(
                image_generator=self.imager,
                experiment_name=name,
                savingdir=self.output_directory,
                write=save,
                acquisition_param=acq_params,
            )
            self.results = simulation_output
            if save:
                self.save_parameters(self.output_directory, name=name)
            return simulation_output, simulation_output_noiseless
        else:
            print(f"Simulating: {modality}")
            acq_p = dict(self.selected_mods[modality])
            if save:
                # honour save for a single modality as for "All"
                acq_p["save"] = True
                self.imager.set_writing_directory(
                    os.path.join(self.output_directory, "")
                )
            timeseries_noise, beads_noise, timeseries_noiseless, beads_noiseless = self.imager.generate_imaging(
                modality=modality, **acq_p
            )
            if save:
                # after imaging, so the values actually used are written
                self.save_parameters(self.output_directory, name=name)
            simulation_output = {}
            simulation_output_noiseless = {}
            simulation_output[modality] = timeseries_noise
            simulation_output_noiseless[modality] = timeseries_noiseless
            return simulation_output, simulation_output_noiseless

    def remove_probes(self):
        """
        Remove all probe-related parameters and update the internal state accordingly.

        This method clears the probe parameters, updates the probes, and resets the
        particle and structure objects if their respective generators are active.
        It also clears any labels associated with the structure.

        Returns
        -------
        None
        """
        self.probe_parameters = dict()
        self._update_probes()
        if self.generators_status("particle"):
            self.particle = None
            self.objects_created["particle"] = False
            print("Labelled structure cleared")
        if self.generators_status("structure"):
            self.structure._clear_labels()
        print("Probes removed from experiment")

    def add_probe(
        self,
        probe_template: str = "NHS_ester",
        probe_name: str = None,
        probe_target_type: str = None,
        probe_target_value: str = None,
        probe_target_option: str = None,
        probe_distance_to_epitope: float = None,
        probe_model: str = None,
        probe_fluorophore: str = "AF647",
        probe_steric_hindrance=None,
        probe_paratope: str = None,
        probe_conjugation_target_info=None,
        probe_DoL: float = None,
        probe_secondary_epitope=None,
        probe_wobble_theta: float = None,
        probe_tilt_theta: float = None,
        labelling_efficiency: float = 1.0,
        as_primary=False,
        peptide_motif: dict = None,
        fluorophore_parameters = None,
        **kwargs,
    ):
        """
        Add a probe configuration to the experiment.

        This method copies a local probe configuration (template), updates its parameters based on the provided arguments,
        and stores it in the experiment's probe parameters. It supports customisation of probe properties such as target type,
        fluorophore, model, conjugation details, and more. Without target information in the arguments or the template,
        a C-terminal sequence of the structure is used as target.

        Parameters
        ----------
        :param probe_template : str, optional
            Name of the local probe configuration to start from. Default is "NHS_ester".
        :param probe_name : str, optional
            Name of the probe. Default is None (the template name).
        :param probe_target_type : str, optional
            Type of the probe target: "Sequence", "Atom_residue" or "Primary".
        :param probe_target_value : str or dict, optional
            Value of the probe target (a sequence, a dictionary with "Atom" and "Residue", or the name of
            the primary probe).
        :param probe_target_option : str, optional
            For target type "Primary": epitope on the primary probe that this probe binds.
        :param probe_distance_to_epitope : float, optional
            Distance from the probe to the epitope.
        :param probe_model : str, optional
            Model identifier (PDB/CIF ID) for the probe.
        :param probe_fluorophore : str, optional
            Identifier for the fluorophore. Default is "AF647".
        :param probe_steric_hindrance : float, optional
            Minimum distance between targets bound by the probe (steric hindrance).
        :param probe_paratope : str, optional
            Paratope identifier or information.
        :param probe_conjugation_target_info : dict, optional
            Conjugation target, with keys "type" and "value".
        :param probe_DoL : float, optional
            Degree of labelling: mean number of fluorophores per probe.
        :param probe_secondary_epitope : Any, optional
            Information about a secondary epitope target.
        :param probe_wobble_theta : float, optional
            Maximum wobble angle in degrees: the probe axis is drawn
            uniformly within a cone of this half-angle around the (tilted)
            normal. Overrides the template value (binding.wobble_range.theta);
            0 disables wobble.
        :param probe_tilt_theta : float, optional
            Mean tilt in degrees between the probe axis and the surface
            normal, with a random azimuth. Overrides the template value
            (binding.tilt); 0 (default) places probes along the normal.
        :param labelling_efficiency : float, optional
            Efficiency of probe labelling. Default is 1.0.
        :param as_primary : bool, optional
            Whether to treat the probe as a primary linker (its DoL is set to None). Default is False.
        :param peptide_motif : dict, optional
            Arguments for structure.get_peptide_motif; if a sequence is found, it becomes the target
            (type "Sequence").
        :param fluorophore_parameters : dict, optional
            Parameters for probe_fluorophore, passed to add_fluorophore_parameters.
        :param **kwargs
            Ignored.

        Raises
        ------
        KeyError
            If probe_template is not a local probe, or required keys are missing in the configuration.

        Notes
        -----
        Updates the ``probe_parameters`` attribute with the new or modified probe configuration and calls the :meth:`_update_probes` method to refresh internal probe state.
        """
        probe_configuration = copy.deepcopy(
            self.config_probe_params[probe_template]
        )
        if probe_name is None:
            probe_name = probe_template
        else:
            probe_configuration["label_name"] = probe_name
        if peptide_motif is not None:
            protein_name, _1, site, sequence = (
                self.structure.get_peptide_motif(**peptide_motif)
            )
            if len(sequence) > 0:
                probe_target_type = "Sequence"
                probe_target_value = sequence
        if probe_target_type and probe_target_value:
            probe_configuration["target"] = dict(
                type=probe_target_type, value=probe_target_value
            )
            if probe_target_type == "Primary" and probe_target_option:
                if probe_target_value in self.probe_parameters.keys():
                    print(
                        f"Using {probe_target_option} as epitope on {probe_target_value}"
                    )
                    # epitope on the primary that this secondary binds
                    self.probe_parameters[probe_target_value][
                        "epitope_target_info"
                    ] = probe_target_option
        elif (
            probe_configuration["target"]["type"] is None
            or probe_configuration["target"]["value"] is None
        ):
            print(
                "No target info provided for the probe. Retrieving random sequence."
            )
            # probe has no target info
            # a random target will be used
            protein_name, _1, site, sequence = (
                self.structure.get_peptide_motif(position="cterminal")
            )
            probe_configuration["target"] = dict(
                type="Sequence", value=sequence
            )
            # probe_configuration["target"]["type"] = "Sequence"
            # probe_configuration["target"]["value"] = sequence
        if probe_distance_to_epitope is not None:
            probe_configuration["distance_to_epitope"] = (
                probe_distance_to_epitope
            )
        if probe_fluorophore is not None:
            probe_configuration["fluorophore_id"] = probe_fluorophore
        if fluorophore_parameters is not None:
                self.add_fluorophore_parameters(fluorophoe_id=probe_fluorophore, **fluorophore_parameters)
        if labelling_efficiency is not None:
            probe_configuration["labelling_efficiency"] = labelling_efficiency
        if probe_model is not None:
            #probe_configuration["model_ID"] = probe_model
            probe_configuration["model"]["ID"] = probe_model
        if probe_paratope is not None:
            probe_configuration["paratope"] = probe_paratope
            probe_configuration["binding"]["paratope"] = probe_paratope
        if probe_conjugation_target_info is not None:
            probe_configuration["conjugation_target_info"] = (
                probe_conjugation_target_info
            )
            probe_configuration["conjugation_sites"]["target"]["type"] = (
                probe_conjugation_target_info["type"]
            )
            probe_configuration["conjugation_sites"]["target"]["value"] = (
                probe_conjugation_target_info["value"]
            )
        if probe_DoL is not None:
            print(f"Setting probe DoL to: {probe_DoL}")
            probe_configuration["conjugation_sites"]["DoL"] = (
                probe_DoL
            )
        else:
            print("Add_probe: Using default probe DoL from template")
        if probe_secondary_epitope is not None:
            probe_configuration["epitope_target_info"] = probe_secondary_epitope
        if probe_wobble_theta is not None:
            probe_configuration["enable_wobble"] = True
            probe_configuration["wobble_theta"] = probe_wobble_theta
        if probe_tilt_theta is not None:
            probe_configuration["tilt_theta"] = probe_tilt_theta
        if as_primary:
            print("Adding probe as primary linker")
            probe_configuration["as_linker"] = True
            probe_configuration["conjugation_sites"]["DoL"] = None
        else:
            probe_configuration["as_linker"] = False
        if probe_steric_hindrance is not None:
            probe_configuration["distance_between_epitope"] = (
                probe_steric_hindrance
            )
            probe_configuration["binding"]["distance"][
                "between_targets"
            ] = probe_steric_hindrance
        self.probe_parameters[probe_name] = probe_configuration
        self._update_probes()

    def _update_probes(self):
        """
        Update the structure_label attribute based on the current probe_parameters.

        Returns
        -------
        None
        """
        if len(self.probe_parameters.keys()) == 0:
            self.structure_label = None
        else:
            self.structure_label = list(self.probe_parameters.keys())

    def add_fluorophore_parameters(self,
                                fluorophoe_id: str = None,
                                emission = None,
                                blinking_rates = None,
                                **kwargs):
        """
        Add or update the parameters of a fluorophore.

        A new fluorophore gets constant emission with a photon yield of
        100000 photons/s, no photobleaching and default blinking rates.

        Parameters
        ----------
        :param fluorophoe_id : str
            Fluorophore name.
        :param emission : dict, optional
            Emission parameters: type ("constant"), photon_yield (photons/s)
            and photobleaching_rate (per frame).
        :param blinking_rates : dict, optional
            Blinking kinetics (kon, koff, kbleach, initial_state,
            photons_per_blink); photons_per_blink sets bead brightness.
        :param **kwargs
            Ignored.

        Returns
        -------
        None
        """
        if fluorophoe_id not in self.fluorophore_parameters.keys():
            self.fluorophore_parameters[fluorophoe_id] = dict()
            self.fluorophore_parameters[fluorophoe_id]["emission"] = dict()
            self.fluorophore_parameters[fluorophoe_id]["emission"]["type"] = "constant"
            self.fluorophore_parameters[fluorophoe_id]["emission"]["photon_yield"] = 100000
            self.fluorophore_parameters[fluorophoe_id]["emission"]["photobleaching_rate"] = 0.0
            self.fluorophore_parameters[fluorophoe_id]["blinking_rates"] = dict()
            self.fluorophore_parameters[fluorophoe_id]["blinking_rates"]["kon"] = 0.01
            self.fluorophore_parameters[fluorophoe_id]["blinking_rates"]["koff"] = 0.99
            self.fluorophore_parameters[fluorophoe_id]["blinking_rates"]["kbleach"] = 0.0
            self.fluorophore_parameters[fluorophoe_id]["blinking_rates"]["initial_state"] = 1
            self.fluorophore_parameters[fluorophoe_id]["blinking_rates"]["photons_per_blink"] = 1000
        if emission is not None:
            self.fluorophore_parameters[fluorophoe_id]["emission"] = copy.deepcopy(emission)
        if blinking_rates is not None:
            self.fluorophore_parameters[fluorophoe_id]["blinking_rates"] = blinking_rates

    def set_photobleaching_rate(self, fluorophore_id: str, rate: float):
        """
        Set the photobleaching rate of a fluorophore.

        Each emitter of the fluorophore stops emitting after an
        exponentially distributed number of frames (mean 1/rate), so the
        expected signal of a frame series decays as exp(-rate * frame), for
        every imaging method.

        Parameters
        ----------
        :param fluorophore_id : str
            Fluorophore name (e.g. "AF647").
        :param rate : float
            Photobleaching rate per frame; 0 disables photobleaching.

        Returns
        -------
        None
        """
        if fluorophore_id not in self.fluorophore_parameters:
            self.add_fluorophore_parameters(fluorophore_id)
        self.fluorophore_parameters[fluorophore_id]["emission"][
            "photobleaching_rate"
        ] = float(rate)
        imager = getattr(self, "imager", None)
        if imager is not None and fluorophore_id in imager.fluorophore_params:
            imager.set_fluorophore_photobleaching_rate(fluorophore_id, rate)

    def set_virtualsample_params(
        self,
        virtualsample_template="square1x1um_randomised",
        sample_dimensions: list[int, int, int] = None,
        number_of_particles: int = None,
        particle_positions: list = None,
        sample_inital_orientation: list = None,
        random_orientations: bool = None,
        random_placing: bool = None,
        minimal_distance: float = None,
        update_mode: bool = True,
        random_rotations=None,
        rotation_angles=None,
        xy_orientations = None,
        xz_orientations = None,
        yz_orientations = None,
        axial_offset=None,
        rotation_per_particle=None,
        orientation_per_particle=None,
        orientation_tilt_max: float = None,
        position_jitter_nm=None,
        **kwargs,
    ):
        """
        Set parameters for the virtual sample, overriding the given values.

        By default (update_mode True) the current parameters are updated;
        with update_mode False they are first replaced by a template
        configuration. Arguments left as None keep the current value, except
        minimal_distance (see below). Takes effect at the next build of the
        virtual sample.

        Parameters
        ----------
        :param virtualsample_template : str, optional
            Name of the virtual sample template YAML file (without extension), loaded only if
            update_mode is False. Default is "square1x1um_randomised".
        :param update_mode : bool, optional
            If True (default), update the current parameters instead of loading the template.
        :param sample_dimensions : list of float, optional
            X, Y and Z sizes of the sample in nanometers.
        :param number_of_particles : int, optional
            Number of particles to override the template value.
        :param particle_positions : list, optional
            List of particle positions to override the template value.
        :param random_orientations : bool, optional
            Whether to randomise particle orientations.
        :param random_placing : bool, optional
            Whether to randomise particle placement.
        :param sample_inital_orientation : list of 3 floats, optional
            Orientation (direction of the particle axis) for every particle.
            With orientation_tilt_max, the orientation about which particles
            are tilted. Ignored unless it has 3 values.
        :param orientation_per_particle : list, optional
            Orientation of each particle, one per particle (used if
            random_orientations is False).
        :param rotation_per_particle : list, optional
            Rotation of each particle about its axis, one per particle (used
            if random_rotations is False).
        :param orientation_tilt_max : float, optional
            Maximum tilt in degrees. Each particle axis is drawn uniformly
            over the spherical cap within this angle of
            sample_inital_orientation (default [0, 0, 1]), e.g. a structure
            lying on the coverslip with a small random tilt. Combine with
            random_rotations for a random in-plane rotation.
        :param position_jitter_nm : float or list of 3 floats, optional
            Maximum random offset (nm) of every particle, drawn anew for
            every virtual sample: one value for x and y, or three for x, y
            and z. Places particles at random positions relative to the
            detector pixels. Default None (no offset).
        :param minimal_distance : float, optional
            Minimum distance between particles. If None, the value of the
            current virtual sample is used (None if no virtual sample exists).
        :param random_rotations : bool, optional
            Rotate each particle about its axis by a random angle (or one
            drawn from rotation_angles).
        :param rotation_angles : list of float, optional
            Angles in degrees to draw in-plane rotations from.
        :param xy_orientations, xz_orientations, yz_orientations : list of float, optional
            Angles in degrees to draw plane-wise orientations from (used
            with random_orientations).
        :param axial_offset : list of float, optional
            Axial positions to draw each particle's z from.
        :param **kwargs
            Unused.

        Returns
        -------
        None
        """
        # load default configuration for virtual sample
        try:
            particle_minimal_distance = self.coordinate_field.molecules_params[
                "minimal_distance"
            ]
        except:
            particle_minimal_distance = None
        if update_mode:
            pass
        else:
            virtual_sample_template = os.path.join(
                self.configuration_path,
                "virtualsample",
                virtualsample_template + ".yaml",
            )
            self.virtualsample_params = load_yaml(virtual_sample_template)
        if sample_dimensions is not None:
            self.virtualsample_params["sample_dimensions"] = sample_dimensions
        if number_of_particles is not None:
            self.virtualsample_params["number_of_particles"] = number_of_particles
        if particle_positions is not None:
            self.virtualsample_params["relative_positions"] = particle_positions
        if random_orientations is not None:
            self.virtualsample_params["random_orientations"] = random_orientations
        if random_placing is not None:
            self.virtualsample_params["random_placing"] = random_placing
        if minimal_distance is not None:
            self.virtualsample_params["minimal_distance"] = minimal_distance
        else:
            self.virtualsample_params["minimal_distance"] = (
                particle_minimal_distance
            )
        if random_rotations is not None:
            self.virtualsample_params["random_rotations"] = random_rotations
        if rotation_angles is not None:
            self.virtualsample_params["rotation_angles"] = rotation_angles
        if xy_orientations is not None:
            self.virtualsample_params["xy_orientations"] = xy_orientations
        if xz_orientations is not None:
            self.virtualsample_params["xz_orientations"] = xz_orientations
        if yz_orientations is not None:
            self.virtualsample_params["yz_orientations"] = yz_orientations
        if axial_offset is not None:
            self.virtualsample_params["axial_offset"] = axial_offset
        if orientation_per_particle is not None:
            self.virtualsample_params["orientation_per_particle"] = orientation_per_particle
        if rotation_per_particle is not None:
            self.virtualsample_params["rotation_per_particle"] = rotation_per_particle
        if sample_inital_orientation is not None:
            if len(sample_inital_orientation) == 3:
                self.virtualsample_params["sample_inital_orientation"] = sample_inital_orientation
        if orientation_tilt_max is not None:
            self.virtualsample_params["orientation_tilt_max"] = orientation_tilt_max
        if position_jitter_nm is not None:
            self.virtualsample_params["position_jitter_nm"] = position_jitter_nm


    def use_image_for_positioning(
        self,
        img,
        mode="localmaxima",
        positions_are_epitopes=False,
        sigma=None,
        background=None,
        threshold=None,
        pixelsize=None,
        min_distance=None,
        elevation_img=None,
        normalise_elevation=True,
        max_elevation_nm=100,
        **kwargs,
    ):
        """
        Generate and set relative positions for a virtual sample based on features detected in an input image.

        This method processes the provided image to extract feature coordinates using the specified detection mode
        and parameters. The resulting positions are stored in `self.virtualsample_params["relative_positions"]`
        (one particle per position, without random orientation or placement), and the sample's physical
        dimensions are updated accordingly. If positions_are_epitopes is True, the positions instead become
        the targets of the first probe in a single particle spanning the image. The method then triggers
        the build process for the 'coordinate_field' and 'imager' modules.

        Parameters
        ----------
        :param img : array-like
            The input image (as a NumPy array or compatible format) to be analysed for feature detection.
        :param mode : str, optional
            The feature detection mode to use: "localmaxima" (default) or "mask" (random pixels of a mask).
        :param positions_are_epitopes : bool, optional
            If True, use the positions as epitopes of the first probe (normals along z) instead of
            particle positions; the structure is cleared. Default is False.
        :param sigma : float or None, optional
            Standard deviation for Gaussian smoothing. If None, no smoothing is applied.
        :param background : float or None, optional
            Background intensity to subtract from the image. If None, no subtraction.
        :param threshold : float or None, optional
            Minimum intensity threshold for feature detection. If None, uses default.
        :param pixelsize : float
            Pixel size of the input image in nanometers. Required.
        :param min_distance : float or None, optional
            Minimum distance between detected features, in the units of pixelsize. If None, 1 pixel.
            Also used as the minimal distance between particles.
        :param elevation_img : array-like, optional
            Image whose values set the relative z position of each feature.
        :param normalise_elevation : bool, optional
            If True (default), normalise elevation_img before use.
        :param max_elevation_nm : float, optional
            Z size of the sample in nanometers. Default is 100.
        :param **kwargs
            Additional keyword arguments passed to the feature detection function.

        Returns
        -------
        None

        Notes
        -----
        Updates `self.virtualsample_params` with new relative positions and sample dimensions. Calls `self.build()` for the specified modules.
        """
        xyz_relative, image_physical_size = (
            coordinates_field.gen_positions_from_image(
                img=img,
                mode=mode,
                sigma=sigma,
                background=background,
                threshold=threshold,
                pixelsize=pixelsize,
                min_distance=min_distance,
                elevation_img=elevation_img,
                normalise_elevation = normalise_elevation,
                **kwargs,
            )
        )
        if positions_are_epitopes:
            self.clear_structure()
            xyz_abs = np.array(xyz_relative)
            xyz_abs[:,0]*= image_physical_size[0]
            xyz_abs[:,1]*= image_physical_size[1]
            xyz_abs[:,2]*= max_elevation_nm
            print(xyz_abs.shape)
            normals = np.zeros(shape=xyz_abs.shape)
            normals[:,2] = 1
            probe_name = list(self.probe_parameters.keys())[0]
            particle_generator_data = dict(
                targets={
                    probe_name:dict(
                        coordinates = xyz_abs,
                        normals=normals
                    )
                },
                scale=1e-9,
                reference_point = np.array([image_physical_size[0]*0.5, image_physical_size[1]*0.5, 0]),
                axis=dict(pivot=np.array([0.0, 0.0, 0.0]), direction=np.array([0.0, 0.0, 1.0]))
            )
            self.particle.source = dict()
            # Input custom epitopes
            self.particle.load_source(**copy.deepcopy(particle_generator_data))
            self.particle.generate_instance()
            self.set_virtualsample_params(
                sample_dimensions=[
                    image_physical_size[0],
                    image_physical_size[1],
                    max_elevation_nm,
                ]
            )
            self.particle.generate_instance() # relabels particle based on current attributes
            # of build method is used it will insetead take info from available structure
            self.build(modules=["coordinate_field", "imager"])
        else:
            self.set_virtualsample_params(
                sample_dimensions=[
                    image_physical_size[0],
                    image_physical_size[1],
                    max_elevation_nm,
                ],
                particle_positions=xyz_relative,
                number_of_particles=len(xyz_relative),
                random_orientations=False,
                random_placing=False,
                minimal_distance=min_distance,
            )
            self.build(modules=["coordinate_field", "imager"])

    def get_parameters(self):
        """
        All parameters of the experiment, as plain Python types.

        Includes the VLab4Mic version, random seed, structure (with the
        normals construction), probes, structural integrity, virtual
        sample, fluorophores, imaging modalities and acquisition settings,
        so that every output can be traced to the parameters that produced
        it. After a simulation, "simulation" holds, per modality, channel
        and fluorophore, the values actually used (e.g. the localisation
        precision), the config keys that took a default, and skipped steps
        (see yaml_functions.simulation_report).

        Returns
        -------
        dict
        """
        def plain(value):
            if isinstance(value, dict):
                return {str(k): plain(v) for k, v in value.items()}
            if isinstance(value, (list, tuple)):
                return [plain(v) for v in value]
            if isinstance(value, np.ndarray):
                return value.tolist() if value.size <= 10000 else f"array{value.shape}"
            if isinstance(value, np.generic):
                return value.item()
            if value is None or isinstance(value, (str, int, float, bool)):
                return value
            return str(value)

        structure = getattr(self, "structure", None)
        normals = getattr(structure, "normals_params", None) if structure is not None else None
        modalities = {}
        for name, params in getattr(self, "imaging_modalities", {}).items():
            modalities[name] = {
                k: v for k, v in params.items() if k not in ("psf_stack",)
            }
        imager = getattr(self, "imager", None)
        simulation = (
            yaml_functions.simulation_report(imager.get_positions())
            if imager is not None
            else None
        )
        return plain(
            dict(
                vlab4mic_version=vlab4mic.__version__,
                random_seed=self.random_seed,
                structure_id=getattr(self, "structure_id", None),
                normals=normals,
                probes=getattr(self, "probe_parameters", None),
                structural_integrity=getattr(self, "structural_integrity_eps", None),
                virtual_sample=getattr(self, "virtualsample_params", None),
                fluorophores=getattr(self, "fluorophore_parameters", None),
                imaging_modalities=modalities,
                acquisition=getattr(self, "selected_mods", None),
                simulation=simulation,
            )
        )

    def save_parameters(self, output_directory: str = None, name: str = ""):
        """
        Write all parameters of the experiment to a YAML file.

        Parameters
        ----------
        :param output_directory : str, optional
            Directory to write to. Default: the experiment output directory.
        :param name : str, optional
            Text added to the file name (<date>_<name>_parameters.yml).

        Returns
        -------
        str
            Path written.
        """
        if output_directory is None:
            output_directory = self.output_directory
        os.makedirs(output_directory, exist_ok=True)
        file_name = "_".join(
            x for x in [datetime.now().strftime("%Y%m%d"), name, "parameters"] if x
        )
        yaml_functions.save_yaml(
            data=self.get_parameters(), name=file_name, output_directory=output_directory
        )
        return os.path.join(output_directory, file_name + ".yml")

    def current_settings(
        self, as_string=True, newline="<br>", modalities_acq_params=False
    ):
        """
        Summarise the current settings of the experiment: structure, normals mode, probes, virtual sample and imaging modalities.

        Parameters
        ----------
        :param as_string : bool, optional
            If True (default), return the summary; otherwise print it.
        :param newline : str, optional
            Line separator. Default is "<br>".
        :param modalities_acq_params : bool, optional
            If True, include the acquisition parameters of each modality. Default is False.

        Returns
        -------
        str or None
            The summary if as_string is True, else None.
        """
        string = "Current settings of the experiment:" + newline
        string += f"Structure ID: {self.structure_id}" + newline
        structure = getattr(self, "structure", None)
        if structure is not None and getattr(structure, "normals_params", None):
            string += f"Normals: {structure.normals_params.get('mode')}" + newline
        string += f"Probes: {list(self.probe_parameters.keys())}" + newline
        string += f"Virtual sample: {self.coordinate_field_id}" + newline
        string += "Imaging Modalities: "
        for modality_name, acqparams in self.selected_mods.items():
            string += f"  {modality_name}"
            if modalities_acq_params:
                string += f": {acqparams}" + newline
            else:
                string += "; "
        string += newline
        if not as_string:
            print(string)
        else:
            return string

    def expand_virtual_sample(self, factor=1):
        """
        Expand the virtual sample isotropically and rebuild the imager.

        :param factor : float, optional
            Expansion factor; values of 1 or less do nothing. Default is 1.
        """
        if factor > 1:
            self.coordinate_field.expand_isotropically(factor=factor)
            self.build(modules=["imager",])

    def set_structure_axis_euler(self, phi = 0, psi=0, theta=0, order="zyx"):
        """
        Set the structure axis to the x unit vector rotated by Euler angles.

        Parameters
        ----------
        :param phi, psi, theta : float, optional
            Euler angles (see apply_euler_rotation). Default is 0.
        :param order : str, optional
            Rotation order. Currently ignored: "zyx" is always used.

        Returns
        -------
        None
        """
        reference_vector = np.array([1,0,0]) # unitary vector in X
        reference_rotated = apply_euler_rotation(
            reference_vector, 
            phi = phi, 
            psi=psi, 
            theta=theta, 
            order="zyx")
        new_orientation_point = self.structure.axis["pivot"] + reference_rotated
        self.structure.set_axis_from_point(new_orientation_point)
    
    def set_structure_normal_params(self, mode = "scaling", normal_vector = None, n_neighbours = 10):
        """
        Set how normals are assigned to the targets of the structure.

        Normals give the direction along which probes are placed on each
        target site. They are computed when the particle is built, for
        probes placed at a distance from their target, so set these
        parameters before building the particle.

        Parameters
        ----------
        :param mode : str, optional
            "scaling" (default): direction from the centroid of the target
            sites; suited to convex shapes.
            "local_plane": normal of a plane fitted to the nearest target
            sites; suited to any surface, including flat ones.
            "global": normal_vector for every site.
            "structure_axis": the structure axis for every site.
            See MolecularReplicates.assign_normals2targets.
        :param normal_vector : numpy.ndarray, optional
            Vector used in "global" mode. In "local_plane" mode, the side
            normals point to on flat surfaces (the structure axis if None).
        :param n_neighbours : int, optional
            Number of nearest target sites used to fit each plane in
            "local_plane" mode. Default is 10.

        Returns
        -------
        None
        """
        self.structure.normals_params["mode"] = mode
        self.structure.normals_params["normal_vector"] = normal_vector
        self.structure.normals_params["n_neighbours"] = n_neighbours
    
    def set_structural_integrity(
            self,
            structural_integrity: float = None,
            structural_integrity_small_cluster: float = None,
            structural_integrity_large_cluster: float = None,
            reset_parameters=False,
    ):
        """
        Set the structural integrity parameters used when building the particle.

        Structural integrity is applied only when all three values are set.

        Parameters
        ----------
        :param structural_integrity : float, optional
            Fraction of the structure to keep (1 is intact).
        :param structural_integrity_small_cluster : float, optional
            In Å, distance used to group epitopes into multimers (eps1).
        :param structural_integrity_large_cluster : float, optional
            In Å, distance within which multimers are neighbours (eps2).
        :param reset_parameters : bool, optional
            If True, clear all three values (disabling structural integrity)
            and ignore the others. Default is False.

        Returns
        -------
        None
        """
        if reset_parameters:
            self.structural_integrity_eps["structural_integrity"] = None
            self.structural_integrity_eps["eps1"] =  None
            self.structural_integrity_eps["eps2"] =  None
        else:
            if structural_integrity is not None:
                self.structural_integrity_eps["structural_integrity"] = structural_integrity
            if structural_integrity_small_cluster is not None:
                self.structural_integrity_eps["eps1"] = structural_integrity_small_cluster
            if structural_integrity_large_cluster is not None:
                self.structural_integrity_eps["eps2"] = structural_integrity_large_cluster
        if self.structural_integrity_eps["structural_integrity"] is not None and self.structural_integrity_eps["eps1"] and self.structural_integrity_eps["eps2"]:
            self.structural_integrity_eps["use_structural_integrity"] = True
        else:
            self.structural_integrity_eps["use_structural_integrity"] = False


def generate_virtual_sample(
    structure: str = "1XI5",
    structure_is_path = False,
    structure_axis_euler:list = [0,0,0],
    structure_global_normal_orientation = None,
    probe_template: str = "NHS_ester",
    probe_name: str = None,
    probe_target_type: str = None,
    probe_target_value: str = None,
    probe_distance_to_epitope: float = None,
    probe_steric_hindrance: float = None,
    probe_model: list[str] = None,
    probe_fluorophore: str = "AF647",
    probe_paratope: str = None,
    probe_conjugation_target_info=None,
    probe_DoL: float = None,
    probe_secondary_epitope=None,
    probe_wobble_theta=None,
    probe_tilt_theta=None,
    labelling_efficiency: float = 1.0,
    structural_integrity_small_cluster: float = None,
    structural_integrity_large_cluster: float = None,
    structural_integrity: float = None,
    virtual_sample_template: str = "square1x1um_randomised",
    sample_dimensions: list[float] = None,
    sample_inital_orientation = None,
    number_of_particles: int = None,
    particle_positions: list[np.array] = None,
    orientation_per_particle = None,
    random_orientations = False,
    xy_orientations = None,
    xz_orientations = None,
    yz_orientations = None,
    axial_offset = None,
    random_placing=False,
    rotation_per_particle = None,
    random_rotations=False,
    rotation_angles = None,
    orientation_tilt_max: float = None,
    position_jitter_nm=None,
    expansion_factor=1,
    clear_probes=False,
    clear_experiment=False,
    # secondary
    primary_probe=None,
    secondary_probe=None,
    probe_list=None,
    random_seed: int = None,
    **kwargs,
):
    """
    Create a virtual sample from a structure model.

    The virtual sample parameters are read from virtual_sample_template and
    overridden by the arguments; random_orientations, random_placing,
    sample_inital_orientation, rotation_angles, xy/xz/yz_orientations and
    axial_offset always override the template, with their defaults if not
    given.

    Parameters
    ----------
    :param structure : str, optional
        4-letter ID of PDB/CIF model. Default is "1XI5".
    :param structure_is_path : bool, optional
        Use structure value as absolute path for the PDB/CIF file. Default is False.
    :param structure_axis_euler: list
        Specify euler angles for structure central axis orientation with order zyx. For perspective angles the order is [Azimuthal, Elevation, Roll]
    :param structure_global_normal_orientation : str or numpy.ndarray, optional
        How target normals are assigned: a mode name (see set_structure_normal_params), or a vector
        used for every site ("global" mode).
    :param probe_template : str, optional
        Name of the probe configuration file (filename). Default is "NHS_ester".
    :param probe_name : str, optional
        Name for the probe. Default is the template name.
    :param probe_target_type : str, optional
        Options: "Sequence", "Atom_residue", or "Primary".
    :param probe_target_value : str or dict, optional
        For target type "Sequence" or "Primary", a string. For "Atom_residue", a dictionary with keys "Atom" and "Residue".
    :param probe_distance_to_epitope : float, optional
        Minimal distance set from epitope and probe paratope.
    :param probe_steric_hindrance : float, optional
        Minimum distance between targets bound by the probe.
    :param probe_model : list of str, optional
        4-letter ID(s) of PDB/CIF model(s).
    :param probe_fluorophore : str, optional
        Fluorophore name (e.g., "AF647"). Default is "AF647".
    :param probe_paratope : str, optional
        Sequence of the paratope site for when probe includes a model.
    :param probe_conjugation_target_info : Any, optional
        Information about the probe conjugation target.
    :param probe_DoL : float, optional
        Degree of labelling: mean number of fluorophores per probe.
    :param probe_secondary_epitope : str, optional
        Sequence within probe model to be used as epitope for a secondary.
    :param probe_wobble_theta : float, optional
        Maximum probe wobble angle in degrees (see add_probe).
    :param probe_tilt_theta : float, optional
        Mean probe tilt from the surface normal in degrees (see add_probe).
    :param labelling_efficiency : float, optional
        Labelling efficiency of probe. Default is 1.0.
    :param structural_integrity_small_cluster : float, optional
        In Å, distance used to group epitopes into multimers.
    :param structural_integrity_large_cluster : float, optional
        In Å, distance within which multimers are neighbours.
    :param structural_integrity : float, optional
        Fraction of the structure kept, between 0 and 1. Applied only if
        both cluster distances are also given.
    :param virtual_sample_template : str, optional
        Name of the configuration file for template. Default is "square1x1um_randomised".
    :param sample_dimensions : list of float, optional
        In nanometers, define the X, Y, and Z sizes of the field.
    :param number_of_particles : int, optional
        Number of independent copies of a particle to create and distribute.
    :param particle_positions : list of np.array, optional
        Relative positions of particles in the field.
    :param random_orientations : bool, optional
        If True, each particle will be randomly assigned a new orientation. Default is False.
    :param random_placing : bool, optional
        Define if position in field is random or the center of field. Default is False.
    :param sample_inital_orientation : list of 3 floats, optional
        Orientation of every particle axis (see set_virtualsample_params).
    :param orientation_per_particle : list, optional
        Orientation of each particle (used if random_orientations is False).
    :param xy_orientations, xz_orientations, yz_orientations : list of float, optional
        Angles in degrees to draw plane-wise orientations from (with random_orientations).
    :param axial_offset : list of float, optional
        Axial positions to draw each particle's z from.
    :param rotation_per_particle : list, optional
        Rotation of each particle about its axis (used if random_rotations is False).
    :param random_rotations : bool, optional
        Rotate each particle about its axis by a random angle. Default is False.
    :param rotation_angles : list of float, optional
        Angles in degrees to draw rotations from.
    :param orientation_tilt_max : float, optional
        Maximum random tilt in degrees of each particle axis about
        sample_inital_orientation (see set_virtualsample_params).
    :param position_jitter_nm : float or list of 3 floats, optional
        Maximum random offset (nm) of every particle (see set_virtualsample_params).
    :param expansion_factor : float, optional
        Isotropic expansion of the virtual sample; values of 1 or less do nothing. Default is 1.
    :param clear_probes : bool, optional
        If True, no probe is added from the single-probe arguments. Default is False.
    :param clear_experiment : bool, optional
        If True, clear the default experiment before setting it up. Default is False.
    :param primary_probe, secondary_probe : dict, optional
        add_probe arguments for a primary and a secondary probe; used instead of the
        single-probe arguments when both are given.
    :param probe_list : list of dict, optional
        add_probe arguments for each probe (each must include "probe_name"); used instead
        of the single-probe arguments when primary_probe and secondary_probe are not given.
    :param random_seed : int, optional
        Seed of the experiment, for a reproducible virtual sample.
    :param **kwargs
        Ignored.

    Returns
    -------
    tuple
        - dict: The virtual sample as exported format. This can be used as input for the `image_vsample` method.
        - ExperimentParametrisation: The experiment containing all modules that were generated to build the virtual sample, and the virtual sample module itself. This experiment can be further used and tweaked for subsequent analysis or branching workflows.
    """
    myexperiment = ExperimentParametrisation(random_seed=random_seed)
    if clear_experiment:
        myexperiment.clear_experiment()
    # select structure
    if structure_is_path:
        print(f"Selecting structure from path: {structure}")
        myexperiment.select_structure(
            structure_id=structure.split(".")[0], 
            structure_path=structure,
            build=True
        )
    else:
        print("Selecting structure from ID:", structure)
        myexperiment.select_structure(
            structure_id=structure, 
            structure_path=None,
            build=True
        )
    if structure_axis_euler[0] or structure_axis_euler[1] or structure_axis_euler[2]:
        myexperiment.set_structure_axis_euler(*structure_axis_euler)
    if structure_global_normal_orientation is not None:
        if type(structure_global_normal_orientation) is str:
            myexperiment.set_structure_normal_params(
                mode=structure_global_normal_orientation)
        elif isinstance(structure_global_normal_orientation, np.ndarray):
            myexperiment.set_structure_normal_params(
                mode="global",
                normal_vector=structure_global_normal_orientation)
        else:
            print("set_structure_normal_params type error")
            print(isinstance(structure_global_normal_orientation, np.ndarray))
            
    # load default configuration for probe
    if (primary_probe is not None) and (secondary_probe is not None):
        print("Adding primary and secondary probes")
        myexperiment.add_probe(as_primary=True, **primary_probe)
        myexperiment.add_probe(as_primary=False, **secondary_probe)
    elif probe_list is not None:
        for probe in probe_list:
            print(f"Adding probe: {probe['probe_name']}")
            myexperiment.add_probe(**probe)
    else:
        if not clear_probes:
            print(probe_template)
            probe_configuration_file = os.path.join(
                myexperiment.configuration_path, "probes", probe_template + ".yaml"
            )
            probe_configuration = load_yaml(probe_configuration_file)
            probe_configuration["probe_template"] = probe_template
            if probe_name is None:
                probe_name = probe_template
            else:
                probe_configuration["label_name"] = probe_name
                probe_configuration["probe_name"] = probe_name
            if probe_target_type and probe_target_value:
                print(probe_target_type, probe_target_value)
                probe_configuration["probe_target_type"] = probe_target_type
                probe_configuration["probe_target_value"] = probe_target_value
            if probe_distance_to_epitope is not None:
                probe_configuration["probe_distance_to_epitope"] = (
                    probe_distance_to_epitope
                )
            if probe_steric_hindrance is not None:
                probe_configuration["probe_steric_hindrance"] = probe_steric_hindrance
            if probe_fluorophore is not None:
                probe_configuration["probe_fluorophore"] = probe_fluorophore
            if labelling_efficiency is not None:
                probe_configuration["labelling_efficiency"] = labelling_efficiency
            if probe_model is not None:
                probe_configuration["probe_model"] = probe_model
            if probe_paratope is not None:
                probe_configuration["probe_paratope"] = probe_paratope
            if probe_conjugation_target_info is not None:
                probe_configuration["probe_conjugation_target_info"] = (
                    probe_conjugation_target_info
                )
            if probe_DoL is not None:
                probe_configuration["probe_DoL"] = (
                    probe_DoL
                )
            if probe_secondary_epitope is not None:
                probe_configuration["probe_secondary_epitope"] = probe_secondary_epitope
            if probe_wobble_theta is not None:
                probe_configuration["probe_wobble_theta"] = probe_wobble_theta
            if probe_tilt_theta is not None:
                probe_configuration["probe_tilt_theta"] = probe_tilt_theta
            myexperiment.add_probe(**probe_configuration)
    # load default configuration for virtual sample
    virtual_sample_template = os.path.join(
        myexperiment.configuration_path,
        "virtualsample",
        virtual_sample_template + ".yaml",
    )
    vsample_configuration = load_yaml(virtual_sample_template)
    #myexperiment.configuration_path
    myexperiment.set_structural_integrity(
        structural_integrity=structural_integrity,
        structural_integrity_small_cluster=structural_integrity_small_cluster,
        structural_integrity_large_cluster=structural_integrity_large_cluster
    )
    if sample_dimensions is not None:
        vsample_configuration["sample_dimensions"] = sample_dimensions
    if sample_inital_orientation is not None:
        vsample_configuration["sample_inital_orientation"] = sample_inital_orientation
    else:
        vsample_configuration["sample_inital_orientation"] = None
    if number_of_particles is not None:
        vsample_configuration["number_of_particles"] = number_of_particles
    if particle_positions is not None:
        vsample_configuration["relative_positions"] = particle_positions
    if random_orientations is not None:
        vsample_configuration["random_orientations"] = random_orientations
    if random_placing is not None:
        vsample_configuration["random_placing"] = random_placing
    if random_rotations:
        vsample_configuration["random_rotations"] = random_rotations
    if orientation_per_particle is not None:
        vsample_configuration["orientation_per_particle"] = orientation_per_particle
    if rotation_per_particle is not None:
        vsample_configuration["rotation_per_particle"] = rotation_per_particle
    vsample_configuration["rotation_angles"] = rotation_angles
    if orientation_tilt_max is not None:
        vsample_configuration["orientation_tilt_max"] = orientation_tilt_max
    if position_jitter_nm is not None:
        vsample_configuration["position_jitter_nm"] = position_jitter_nm
    vsample_configuration["xy_orientations"] = xy_orientations
    vsample_configuration["xz_orientations"] = xz_orientations
    vsample_configuration["yz_orientations"] = yz_orientations
    vsample_configuration["axial_offset"] = axial_offset
    myexperiment.virtualsample_params = vsample_configuration
    myexperiment.build(modules=[
                "particle",
                "coordinate_field",
                "imager"], use_locals=True)
    if expansion_factor > 1:
        myexperiment.expand_virtual_sample(factor=expansion_factor)
    # myexperiment.coordinate_field_id = virtual_sample
    return myexperiment.exported_coordinate_field, myexperiment


def build_virtual_microscope(
    modality="STED", multimodal: list[str] = None, experiment=None, random_seed=None, **kwargs
):
    """
    Initialise a virtual microscope for single or multimodal imaging.

    Parameters
    ----------
    :param modality : str, optional
        Modality name. Default is "STED".
    :param multimodal : list of str, optional
        List of modality names. Overrides the `modality` parameter if provided.
    :param experiment : ExperimentParametrisation, optional
        An Experiment object. If None, a new one is created.
    :param random_seed : int, optional
        Seed of the new experiment (ignored if experiment is given).
    :param **kwargs
        Additional arguments passed to `add_modality`. use_local_field (bool) is also passed
        to the imager build: if True, the imager uses the experiment's virtual sample.

    Returns
    -------
    tuple
        - Imager: The virtual microscope with the specified modality models (and the example modalities
          of a new experiment).
        - ExperimentParametrisation: The experiment containing the virtual microscope, with the modules of the
          default example experiment. This experiment can be further used and tweaked for subsequent analysis or branching workflows.
    """
    if experiment is None:
        experiment = ExperimentParametrisation(random_seed=random_seed)
    if multimodal is not None:
        for mod in multimodal:
            print(mod)
            experiment.add_modality(mod, **kwargs)
    else:
        experiment.add_modality(modality, **kwargs)
    if "use_local_field" in kwargs.keys():
        experiment._build_imager(use_local_field=kwargs["use_local_field"])
    else:
        experiment._build_imager()
    return experiment.imager, experiment


def run_replicates(
    n_replicates: int = 10,
    modality: str = "All",
    export_directory: str = None,
    name: str = None,
    stack_images: bool = True,
    **kwargs,
):
    """
    Simulate independent realisations of one configuration.

    Sets up the experiment as image_vsample does (same keyword arguments:
    structure, probes, virtual sample, modalities, random_seed...) and
    runs ExperimentParametrisation.run_replicates.

    Parameters
    ----------
    :param n_replicates : int, optional
        Number of realisations. Default is 10.
    :param modality : str, optional
        Modality to image, or "All" (default).
    :param export_directory : str, optional
        Parent directory for the outputs: the parameters, emitter and
        localisation tables and images of every realisation are written to
        a new directory <export_directory>/<name>_replicates. None (default)
        writes nothing.
    :param name : str, optional
        Name used for the image files and the replicates directory.
        Default: the experiment_id.
    :param stack_images : bool, optional
        If True (default), one TIFF stack per modality and channel; if False,
        one file per realisation.
    :param **kwargs
        Passed to image_vsample.

    Returns
    -------
    results : list of dict
        One dictionary per realisation (see
        ExperimentParametrisation.run_replicates).
    experiment : ExperimentParametrisation
        The experiment, for further runs.
    """
    kwargs["run_simulation"] = False
    _, _, experiment = image_vsample(**kwargs)
    results = experiment.run_replicates(
        n_replicates,
        modality=modality,
        export_directory=export_directory,
        name=name,
        stack_images=stack_images,
    )
    return results, experiment


def image_vsample(
    vsample=None,
    modality: str = "STED",
    multimodal: list[str] = None,
    run_simulation: bool = True,
    structure: str = "1XI5",
    structure_is_path: bool = False,
    structure_axis_euler:list = [0,0,0],
    structure_global_normal_orientation = None,
    probe_template: str = "NHS_ester",
    probe_name: str = None,
    probe_target_type: str = None,
    probe_target_value: str = None,
    probe_distance_to_epitope: float = None,
    probe_steric_hindrance: float = None,
    probe_model: list = None,
    probe_fluorophore: str = "AF647",
    probe_paratope: str = None,
    probe_conjugation_target_info = None,
    probe_DoL: float = None,
    probe_secondary_epitope = None,
    probe_wobble_theta = None,
    probe_tilt_theta = None,
    labelling_efficiency: float = 1.0,
    structural_integrity_small_cluster: float = None,
    structural_integrity_large_cluster: float = None,
    structural_integrity: float = None,
    virtual_sample_template: str = "square1x1um_randomised",
    sample_dimensions: list = None,
    sample_inital_orientation = None,
    number_of_particles: int = None,
    particle_positions: list = None,
    orientation_per_particle = None,
    random_orientations = False,
    xy_orientations: list[int] = None,
    xz_orientations: list[int] = None,
    yz_orientations: list[int] = None,
    axial_offset: list[int] = None,
    random_placing = False,
    rotation_per_particle = None,
    random_rotations = False,
    rotation_angles = None,
    orientation_tilt_max: float = None,
    position_jitter_nm=None,
    expansion_factor = 1,
    clear_probes = False,
    clear_experiment = False,
    primary_probe = None,
    secondary_probe = None,
    probe_list = None,
    save: bool = False,
    random_seed: int = None,
    **kwargs,
):
    """
    Generate imaging simulations of the specified virtual sample and imaging modalities.

    This function can either:
    1. Take an existing virtual sample (as a dictionary) and wrap it in a new experiment, adding the specified imaging modalities.
    2. Or, generate a new virtual sample and experiment from scratch using the provided parameters (matching those of `generate_virtual_sample`).

    Parameters
    ----------
    :param vsample : dict, optional
        Dictionary specifying sample parameters. Corresponds to Experiment attribute "exported_coordinate_field". If None, a new sample is generated.
    :param modality : str, optional
        Modality name to use for imaging. Default is "STED".
    :param multimodal : list of str, optional
        List of modality names. If provided, overrides the `modality` parameter and adds all listed modalities.
    :param run_simulation : bool, optional
        If True, generates image simulation for each modality set. Default is True.
    :param save : bool, optional
        If True, write the images and parameters to the experiment output directory. Default is False.
    :param random_seed : int, optional
        Seed of the experiment, for reproducible simulations (used only when vsample is None).
    :param **kwargs
        Per-modality settings: {modality_name: dict}, passed to update_modality and
        set_modality_acq (e.g. dict(exp_time=0.01, nframes=10, lateral_precision=10)).
        With multimodal, a "modality_template" key sets the template of a new modality name.

    ### Parameters for virtual sample generation (see `generate_virtual_sample` for details):
    
    :param structure : str, optional
        4-letter ID of PDB/CIF model. Default is "1XI5".
    :param structure_is_path : bool, optional
        Use structure value as absolute path for the PDB/CIF file.
    :param structure_axis_euler: list
        Specify euler angles for structure central axis orientation with order zyx. For perspective angles the order is [Azimuthal, Elevation, Roll]
    :param structure_global_normal_orientation : str or numpy.ndarray, optional
        How target normals are assigned (see generate_virtual_sample).
    :param probe_template : str, optional
        Name of probe configuration file (filename). Default is "NHS_ester".
    :param probe_name : str, optional
        Name for the probe configuration.
    :param probe_target_type : str, optional
        Options: "Sequence", "Atom_residue", or "Primary".
    :param probe_target_value : str or dict, optional
        For target type "Sequence" or "Primary", a string. For "Atom_residue", a dictionary with keys "Atom" and "Residue".
    :param probe_distance_to_epitope : float, optional
        Minimal distance set from epitope and probe paratope.
    :param probe_steric_hindrance : float, optional
        Minimum distance between targets bound by the probe.
    :param probe_model : list, optional
        4-letter ID(s) of PDB/CIF model(s).
    :param probe_fluorophore : str, optional
        Fluorophore name (e.g., "AF647"). Default is "AF647".
    :param probe_paratope : str, optional
        Sequence of the paratope site for when probe includes a model.
    :param probe_conjugation_target_info : any, optional
        Information about the probe conjugation target.
    :param probe_DoL : float, optional
        Degree of labelling: mean number of fluorophores per probe.
    :param probe_secondary_epitope : str, optional
        Sequence within probe model to be used as epitope for a secondary.
    :param probe_wobble_theta : float, optional
        Maximum probe wobble angle in degrees (see add_probe).
    :param probe_tilt_theta : float, optional
        Mean probe tilt from the surface normal in degrees (see add_probe).
    :param labelling_efficiency : float, optional
        Labelling efficiency of probe. Default is 1.0.
    :param structural_integrity_small_cluster : float, optional
        In Å, distance used to group epitopes into multimers.
    :param structural_integrity_large_cluster : float, optional
        In Å, distance within which multimers are neighbours.
    :param structural_integrity : float, optional
        Fraction of the structure kept, between 0 and 1. Applied only if
        both cluster distances are also given.
    :param virtual_sample_template : str, optional
        Name of the configuration file for template. Default is "square1x1um_randomised".
    :param sample_dimensions : list, optional
        In nanometers, define the X, Y, and Z sizes of the field.
    :param number_of_particles : int, optional
        Number of independent copies of a particle to create and distribute.
    :param particle_positions : list, optional
        Relative positions of particles in the field.
    :param sample_inital_orientation : list of 3 floats, optional
        Orientation of every particle axis (see set_virtualsample_params).
    :param orientation_per_particle : list, optional
        Orientation of each particle (used if random_orientations is False).
    :param random_orientations : bool, optional
        If True, each particle will be randomly assigned a new orientation. Default is False.
    :param xy_orientations, xz_orientations, yz_orientations : list of float, optional
        Angles in degrees to draw plane-wise orientations from (with random_orientations).
    :param axial_offset : list of float, optional
        Axial positions to draw each particle's z from.
    :param random_placing : bool, optional
        Define if position in field is random or the center of field. Default is False.
    :param rotation_per_particle : list, optional
        Rotation of each particle about its axis (used if random_rotations is False).
    :param random_rotations : bool, optional
        If True, apply random rotations to particles. Default is False.
    :param rotation_angles : list of float, optional
        Angles in degrees to draw rotations from.
    :param orientation_tilt_max : float, optional
        Maximum tilt in degrees: each particle axis is drawn uniformly over
        the spherical cap within this angle of sample_inital_orientation
        (default [0, 0, 1]), e.g. a structure lying on the coverslip with a
        small random tilt. Use with random_orientations=False, and with
        random_rotations for a random in-plane rotation.
    :param position_jitter_nm : float or list of 3 floats, optional
        Maximum random offset (nm) of every particle, drawn anew for every
        virtual sample: one value for x and y, or three for x, y and z.
        Default None (no offset).
    :param expansion_factor : float, optional
        Isotropic expansion of the virtual sample. Default is 1 (none).
    :param clear_probes : bool, optional
        If True, no probe is added from the single-probe arguments. Default is False.
    :param clear_experiment : bool, optional
        If True, clear the experiment before generating a new sample. Default is False.
    :param primary_probe, secondary_probe : dict, optional
        add_probe arguments for primary and secondary probes.
    :param probe_list : list of dict, optional
        add_probe arguments for each probe (see generate_virtual_sample).

    Returns
    -------
    tuple
        - dict: Image simulations ({modality: {channel: array}}); empty if run_simulation is False.
        - dict: Noiseless image simulations, in the same format.
        - ExperimentParametrisation: The experiment object containing all modules and configuration.
    """
    if vsample is None:
        vsample, sample_experiment = generate_virtual_sample(
            structure=structure,
            structure_is_path=structure_is_path,
            structure_axis_euler=structure_axis_euler,
            structure_global_normal_orientation=structure_global_normal_orientation,
            probe_template=probe_template,
            probe_name=probe_name,
            probe_target_type=probe_target_type,
            probe_target_value=probe_target_value,
            probe_distance_to_epitope=probe_distance_to_epitope,
            probe_steric_hindrance=probe_steric_hindrance,
            probe_model=probe_model,
            probe_fluorophore=probe_fluorophore,
            probe_paratope=probe_paratope,
            probe_conjugation_target_info=probe_conjugation_target_info,
            probe_DoL=probe_DoL,
            probe_secondary_epitope=probe_secondary_epitope,
            probe_wobble_theta=probe_wobble_theta,
            probe_tilt_theta=probe_tilt_theta,
            labelling_efficiency=labelling_efficiency,
            structural_integrity_small_cluster=structural_integrity_small_cluster,
            structural_integrity_large_cluster=structural_integrity_large_cluster,
            structural_integrity=structural_integrity,
            virtual_sample_template=virtual_sample_template,
            sample_dimensions=sample_dimensions,
            sample_inital_orientation=sample_inital_orientation,
            number_of_particles=number_of_particles,
            particle_positions=particle_positions,
            orientation_per_particle=orientation_per_particle,
            random_orientations=random_orientations,
            xy_orientations=xy_orientations,
            xz_orientations=xz_orientations,
            yz_orientations=yz_orientations,
            axial_offset=axial_offset,
            random_placing=random_placing,
            rotation_per_particle=rotation_per_particle,
            random_rotations=random_rotations,
            rotation_angles=rotation_angles,
            orientation_tilt_max=orientation_tilt_max,
            position_jitter_nm=position_jitter_nm,
            clear_probes=clear_probes,
            clear_experiment=clear_experiment,
            primary_probe=primary_probe,
            secondary_probe=secondary_probe,
            probe_list=probe_list,
            expansion_factor=expansion_factor,
            random_seed=random_seed,
        )
        sample_experiment.clear_modalities()
        if multimodal is not None:
            for mod in multimodal:
                try:
                    mod_template = kwargs[mod]["modality_template"]
                    print(f"Adding modality: {mod}, {mod_template}")
                    sample_experiment.add_modality(mod, modality_template=mod_template)
                except:
                    sample_experiment.add_modality(mod)
        else:
            sample_experiment.add_modality(modality)
        sample_experiment.build(
            modules=[
                "imager",
            ]
        )
        for modality_name in sample_experiment.imaging_modalities.keys():
            if modality_name in kwargs.keys():
                sample_experiment.update_modality(
                    modality_name, **kwargs[modality_name]
                )
                sample_experiment.set_modality_acq(
                    modality_name, **kwargs[modality_name]
                )
    else:
        # need to create an experiment for it
        if multimodal is not None:
            vmicroscope, sample_experiment = build_virtual_microscope(
                multimodal=multimodal, use_local_field=True
            )
        else:
            vmicroscope, sample_experiment = build_virtual_microscope(
                modality=modality, use_local_field=True
            )
        for modality_name in sample_experiment.imaging_modalities.keys():
            if modality_name in kwargs.keys():
                sample_experiment.update_modality(
                    modality_name, **kwargs[modality_name]
                )
                sample_experiment.set_modality_acq(
                    modality_name, **kwargs[modality_name]
                )
        sample_experiment.imager.import_field(**vsample)
    imaging_output = dict()
    imaging_output_noiseless = dict()
    if run_simulation:
        imaging_output, imaging_output_noiseless = sample_experiment.run_simulation(save=save)
    return imaging_output, imaging_output_noiseless, sample_experiment
