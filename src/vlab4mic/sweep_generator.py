from .experiments import ExperimentParametrisation
from .analysis import sweep
import matplotlib.pyplot as plt
from IPython.utils import io
import os
from pathlib import Path
from .utils.io.yaml_functions import load_yaml, save_yaml
from .analysis import _plots
import numpy as np
from datetime import datetime
import seaborn as sns
from matplotlib.ticker import FormatStrFormatter
import copy
import tifffile as tiff
from pandas.api.types import is_numeric_dtype
from .analysis.metrics import structural_similarity, pearson_correlation

# output_dir = Path.home() / "vlab4mic_outputs"


class sweep_generator:
    """
    Parameter sweep: virtual samples, image simulations and their analysis.

    Simulates every combination of the swept parameter values
    (set_sweep_parameters) for the selected structures, probes and
    modalities, sweep_repetitions times each, and measures every image with
    the selected metrics (default metrics against a reference image, and
    custom metrics). Results are in self.analysis["dataframes"]. See
    run_parameter_sweep for the usual entry point.

    Parameters
    ----------
    :param random_seed: int, optional
        Seed of the experiment, for reproducible sweeps.
    """

    # sweep parameters
    experiment = None
    structures = [
        "1XI5",
    ]
    probes = [
        "NHS_ester",
    ]
    modalities = ["Widefield", "Confocal", "STED", "SMLM"]
    sweep_repetitions = 3
    probe_parameters = None
    structural_integrity_parameters = None
    vsample_parameters = None
    modality_parameters = None
    acquisition_parameters = None

    # reference parameters
    reference_structure = "1XI5"
    reference_probe = "NHS_ester"
    reference_probe_parameters = {"labelling_efficiency": 1.0}
    ####  outputs
    output_directory = None
    reference_virtual_sample = None
    reference_virtual_sample_params = None
    reference_image = None
    reference_image_mask = None
    virtual_samples = None
    virtual_samples_parameters = None
    acquisition_outputs = None
    acquisition_outputs_masks = None
    acquisition_outputs_parameters = None
    # analysis: initialised per-instance in __init__ (see below) so results
    # are not shared across sweep_generator instances.
    # saving
    # output_directory: str = None

    def __init__(self, random_seed: int = None):
        # parameter dictionary
        if random_seed is not None:
            self.experiment = ExperimentParametrisation(
                random_seed=random_seed
            )
        else:
            self.experiment = ExperimentParametrisation()
        self.analysis = {}
        self.analysis["unsorted"] = {}
        self.analysis["dataframes"] = None
        self.analysis["plots"] = {}
        self.params_by_group = {}
        self.params_by_group["probe"] = {}
        self.params_by_group["virtual_sample"] = {}
        self.params_by_group["particle_structural_integrity"] = {}
        self.params_by_group["modality"] = {}
        self.params_by_group["acquisition"] = {}
        self.output_directory = self.experiment.output_directory
        self.configuration_directory = self.experiment.configuration_path
        param_settings_file = os.path.join(
            self.configuration_directory, "parameter_settings.yaml"
        )
        self.parameter_settings = load_yaml(param_settings_file)
        self.analysis_parameters = {}
        self.analysis_parameters["zoom_in"] = 0
        self.plot_parameters = {}
        self.plot_parameters["ssim"] = {}
        self.plot_parameters["ssim"]["heatmaps"] = {}
        self.plot_parameters["ssim"]["lineplots"] = {}
        self.plot_parameters["pearson"] = {}
        self.plot_parameters["pearson"]["heatmaps"] = {}
        self.plot_parameters["pearson"]["lineplots"] = {}
        self.plot_parameters["heatmaps"] = {}
        self.plot_parameters["heatmaps"]["category"] = "modality_name"
        self.plot_parameters["heatmaps"]["param1"] = None
        self.plot_parameters["heatmaps"]["param2"] = None
        self.plot_parameters["heatmaps"]["annotations"] = False
        self.plot_parameters["heatmaps"]["linewidth"] = 2
        self.plot_parameters["heatmaps"]["palette"] = None
        self.parameters_with_set_values = []
        self.plot_parameters["lineplots"] = {}
        self.plot_parameters["lineplots"]["x_param"] = None
        self.plot_parameters["lineplots"]["hue"] = "modality_name"
        self.plot_parameters["lineplots"]["style"] = None
        self.plot_parameters["lineplots"]["estimator"] = "mean"
        self.plot_parameters["lineplots"]["errorbar"] = "ci"
        self.plot_parameters["general"] = {}
        self.plot_parameters["general"]["na_as_zero"] = True
        self.structures_info_list = self.experiment.structures_info_list
        # Use the directly loaded parameter_settings instead of experiment.param_settings
        # to ensure all parameter groups (including particle_structural_integrity) are available
        self.param_settings = self.parameter_settings
        self.use_experiment_structure = False
        # set to True when structures are given as file paths
        self.structure_is_path = False
        self.reference_structure_is_path = False
        # set to True when plane-wise orientations are swept
        self.enable_random_orientations = False
        # how probe normals are computed on every swept structure (see
        # set_structure_normal_params); None keeps the structure default
        self.structure_normal_params = None
        self.reference_parameters_unsorted = dict()
        # set to False to analyse simulations without a reference image
        self.use_reference = True
        self.default_metrics = {
            "ssim": structural_similarity,
            "pearson": pearson_correlation,
        }
        self.metrics = {}

        print("vLab4mic sweep generator initialised")

    def set_structure_normal_params(self, mode="scaling", normal_vector=None, n_neighbours=10):
        """
        Set how probe normals are computed on every structure of the sweep.

        Applied to each structure after it is built, before its particle
        is labelled (see ExperimentParametrisation.set_structure_normal_params).
        For example, "local_plane" gives correct normals on flat surfaces.

        Parameters
        ----------
        :param mode: str
            Normals mode, e.g. "scaling" (default of a structure),
            "local_plane" or "global".
        :param normal_vector: array-like, optional
            Normal vector for mode "global".
        :param n_neighbours: int, optional
            Neighbours used by "local_plane". Default 10.

        Returns
        -------
        None
        """
        self.structure_normal_params = dict(
            mode=mode, normal_vector=normal_vector, n_neighbours=n_neighbours
        )

    def set_number_of_repetitions(self, repeats: int = 3):
        """
        Sets the number of repetitions for each parameter configuration in a sweep.

        Parameters
        ----------
        :param repeats: int, optional
            Number of times to repeat each parameter combination. Defaults to 3.

        Returns
        -------
        None
        """
        self.sweep_repetitions = repeats

    def select_structures(
        self, structures: list = None, structure_is_path: bool = False, **kwargs
    ):
        """
        Select structures to use in the sweep.

        Parameters
        ----------
        :param structures: list of str, optional
            List of 4-letter PDB/CIF IDs or paths to structure files. If
            None (or not a list), the current selection is kept (default
            ["1XI5"]).
        :param structure_is_path: bool, optional
            If True, structures are paths to structure files (CIF/PDB).
            Default is False.
        :param **kwargs: Additional keyword arguments.

        Returns
        -------
        None
        """
        if structures is not None and type(structures) == list:
            self.structures = structures
            self.structure_is_path = structure_is_path
            self.use_experiment_structure = False
            print(f"structures: {self.structures}, {len(self.structures)}")
            print(f"structure_is_path: {self.structure_is_path}")

    def select_probe_templates(self, probe_templates: list = None, **kwargs):
        """
        Select probe templates to use in the sweep.

        Parameters
        ----------
        :param probe_templates: list of str, optional
            List of probe configuration filenames. If None (or not a list),
            the current selection is kept (default ["NHS_ester"]).
        :param **kwargs: Additional keyword arguments.

        Returns
        -------
        None
        """
        if probe_templates is not None and type(probe_templates) == list:
            self.probes = probe_templates

    def select_modalities(self, modalities: list = None, **kwargs):
        """
        Select imaging modalities to use in the sweep.

        Parameters
        ----------
        :param modalities: list of str, optional
            List of modality names. If None (or not a list), the current
            selection is kept (default Widefield, Confocal, STED, SMLM).
        :param **kwargs: Additional keyword arguments.

        Returns
        -------
        None
        """
        if modalities is not None and type(modalities) == list:
            self.modalities = modalities

    def set_output_directory(self, output_directory: str = None):
        """
        Set the output directory for saving results.

        Parameters
        ----------
        :param output_directory: str, optional
            Path to the desired output directory. If None, uses the default output directory.

        Returns
        -------
        None
        """
        if output_directory is not None:
            self.output_directory = output_directory

    # generators
    def generate_virtual_samples(self):
        """
        Generate virtual samples from the specified parameter combinations.

        Returns
        -------
        None
        """
        self.create_parameters_iterables()
        print("Generating virtual samples.... this might take some minutes")
        if self.use_experiment_structure:
            (
                self.experiment,
                self.virtual_samples,
                self.virtual_samples_parameters,
            ) = sweep.sweep_vasmples(
                experiment=self.experiment,
                structures=self.structures,
                probes=self.probes,
                probe_parameters=self.probe_parameters,
                particle_structural_integrity=self.structural_integrity_parameters,
                virtual_samples=self.vsample_parameters,
                repetitions=self.sweep_repetitions,
                structure_normal_params=self.structure_normal_params,
                use_experiment_structure=True,
            )
        else:
            (
                self.experiment,
                self.virtual_samples,
                self.virtual_samples_parameters,
            ) = sweep.sweep_vasmples(
                experiment=self.experiment,
                structures=self.structures,
                probes=self.probes,
                probe_parameters=self.probe_parameters,
                particle_structural_integrity=self.structural_integrity_parameters,
                virtual_samples=self.vsample_parameters,
                repetitions=self.sweep_repetitions,
                structure_normal_params=self.structure_normal_params,
                structure_is_path=self.structure_is_path,
            )

    def generate_acquisitions(self, capture_outputs=True):
        """
        Generate image simulation acquisition for all virtual samples generated with generate_virtual_samples.

        Virtual samples are generated first if they do not exist yet.

        Parameters
        ----------
        :param capture_outputs: bool, optional
            Hide the printed output of virtual sample generation. Defaults to True.

        Returns
        -------
        None
        """
        # generate virtual samples
        if self.virtual_samples is None:
                if capture_outputs:
                    with io.capture_output() as captured:
                        self.generate_virtual_samples()
                else:
                    self.generate_virtual_samples()
        # acquisition of virtual samples
        (
            self.experiment,
            self.acquisition_outputs,
            self.acquisition_outputs_parameters,
            mod_pixelsizes,
            self.acquisition_outputs_masks,
        ) = sweep.sweep_modalities_updatemod(
            experiment=self.experiment,
            vsample_outputs=self.virtual_samples,
            vsampl_pars=self.virtual_samples_parameters,
            modalities=self.modalities,
            modality_params=self.modality_parameters,
            modality_acq_prams=self.acquisition_parameters,
        )

    def set_reference_parameters(
        self,
        reference_structure: str = None,
        reference_probe: str = None,
        reference_probe_parameters: dict = None,
        reference_structure_is_path: bool = None,
        **kwargs,
    ):
        """
        Specify parameters to use for both reference sample and reference image used at analysis.

        Parameters
        ----------
        :param reference_structure: str, optional
            4-letter ID of PDB/CIF model, or path to a structure file. If
            None, uses the first structure of the sweep.
        :param reference_structure_is_path: bool, optional
            If True, reference_structure is a path to a structure file. If
            None, follows the sweep structures (see select_structures).
        :param reference_probe: str, optional
            Name ID of probe configuration file (filename).
        :param reference_probe_parameters: dict, optional
            Probe parameters to use.
        :param **kwargs:
            Virtual sample parameters of the reference sample
            (relative_positions is stored as particle_positions).

        Returns
        -------
        None
        """
        if reference_structure is None:
            self.reference_structure = self.structures[0]
        else:
            self.reference_structure = reference_structure
        if reference_structure_is_path is None:
            self.reference_structure_is_path = self.structure_is_path
        else:
            self.reference_structure_is_path = reference_structure_is_path
        if reference_probe is not None:
            self.reference_probe = reference_probe
        if reference_probe_parameters is not None:
            self.reference_probe_parameters = reference_probe_parameters
        if "relative_positions" in kwargs.keys():
            self.reference_parameters_unsorted["particle_positions"] = (
                kwargs.pop("relative_positions")
            )
        for key, value in kwargs.items():
            self.reference_parameters_unsorted[key] = value

    def generate_reference_sample(
        self, use_experiment_probe=True, use_experiment_vsample=True
    ):
        """
        Generate the reference virtual sample and its parameters.

        Parameters
        ----------
        :param use_experiment_probe: bool, optional
            Use the first probe of the sweep as reference probe (replacing
            the one set with set_reference_parameters). Defaults to True.
        :param use_experiment_vsample: bool, optional
            Use the virtual sample parameters of the experiment for the
            reference sample. Defaults to True.

        Returns
        -------
        None
        """
        if self.use_experiment_structure:
            structure_is_path = True
        else:
            structure_is_path = self.reference_structure_is_path
        if use_experiment_probe:
            reference_probe = list(self.probes)[0]
        else:
            reference_probe = None
        reference_sample_params = {}
        if use_experiment_vsample:
            reference_sample_params = copy.copy(
                self.experiment.virtualsample_params
            )
        self.set_reference_parameters(
            reference_structure=self.reference_structure,
            reference_probe=reference_probe,
            reference_structure_is_path=self.reference_structure_is_path,
            **reference_sample_params,
        )
        self.reference_virtual_sample, self.reference_virtual_sample_params = (
            sweep.generate_global_reference_sample(
                structure=self.reference_structure,
                probe=self.reference_probe,
                probe_parameters=self.reference_probe_parameters,
                structure_is_path=structure_is_path,
                **self.reference_parameters_unsorted,
            )
        )

    def generate_reference_image(self, override=False):
        """
        Generate the reference image using the reference virtual sample.

        Parameters
        ----------
        :param override: bool, optional
            If True, regenerate the reference virtual sample even if a
            reference image exists. The reference image itself is always
            simulated anew. Defaults to False.

        Returns
        -------
        None
        """
        if self.reference_image is None or override:
            if self.use_experiment_structure:
                self.reference_structure = copy.copy(self.structure_path)
                self.generate_reference_sample()
            else:
                self.generate_reference_sample()
        (
            self.reference_image,
            self.reference_image_parameters,
            self.reference_image_mask,
        ) = sweep.generate_global_reference_modality(
            reference_vsample=self.reference_virtual_sample,
            reference_vsample_params=self.reference_virtual_sample_params,
        )

    def load_reference_image(
        self, ref_image_path=None, ref_pixelsize=None, ref_image_mask_path = None, override=True, reference_image=None, reference_image_mask=None, **kwargs
    ):
        """
        Load a reference image, from an array or a TIFF file.

        The reference image is what each simulated image is compared to in
        run_analysis. An array takes precedence over a path.

        Parameters
        ----------
        :param ref_image_path: str, optional
            Path to a TIFF file with the reference image.
        :param ref_pixelsize: float, optional
            Pixel size of the reference image, in nm.
        :param ref_image_mask_path: str, optional
            Path to a TIFF file with a mask of the pixels to analyse
            (positive pixels are used).
        :param override: bool, optional
            Replace the current reference image. Defaults to True. Nothing
            is replaced if no image or path is given.
        :param reference_image: numpy.ndarray, optional
            Reference image (a copy is stored).
        :param reference_image_mask: numpy.ndarray, optional
            Boolean mask of the pixels to analyse. If no mask is given, all
            pixels are used.
        :param **kwargs:
            Not used.

        Returns
        -------
        None
        """
        reference_parameters = {}
        reference_parameters["Vector"] = None
        ref_pixelsize
        reference_parameters["ref_pixelsize"] = ref_pixelsize
        if reference_image is not None:
            ref_image = reference_image.copy()
        elif ref_image_path is not None:
            ref_image = tiff.imread(ref_image_path)
        else:
            override = False
            ref_image = None
        if reference_image_mask is not None:
            ref_image_mask = reference_image_mask
        elif ref_image_mask_path is not None:
            image_mask = tiff.imread(ref_image_mask_path)
            ref_image_mask = image_mask > 0
        elif ref_image is None:
            # nothing to load
            ref_image_mask = None
        else:
            if len(ref_image.shape) == 3:
                image_mask = np.ones(shape=ref_image[0].shape)
            else:
                image_mask = np.ones(shape=ref_image.shape)
            ref_image_mask = image_mask > 0
        if override:
            self.reference_image = ref_image
            self.reference_image_parameters = reference_parameters
            self.reference_image_mask = ref_image_mask

    # previews
    def preview_image_output_by_ID(
        self,
        probe_template=0,
        probe_parameters=0,
        structural_integrity_parameters=0,
        virtual_sample_parameters=0,
        modality_template=0,
        modality_parameters=0,
        acquisition_parameters=0,
        replica_number=0,
        frame=0,
        return_image=False,
        cmap="Grays_r",
    ):
        """
        Preview or return a simulated image, chosen by parameter indices.

        Parameters
        ----------
        :param probe_template, probe_parameters, structural_integrity_parameters, virtual_sample_parameters, modality_template, modality_parameters, acquisition_parameters: int, optional
            Indices of the parameter combination (they form its ID).
            Default 0.
        :param replica_number: int, optional
            Repetition to show. Defaults to 0.
        :param frame: int, optional
            Frame of an image stack. Defaults to 0.
        :param return_image: bool, optional
            If True, return the image array instead of displaying it. Defaults to False.
        :param cmap: str, optional
            Colour map. Defaults to "Grays_r".

        Returns
        -------
        tuple or None
            (image, parameters of the combination) if `return_image` is
            True, otherwise None. None if the combination does not exist.
        """
        parameter_id = (
            str(probe_template)
            + "_"
            + str(probe_parameters)
            + "_"
            + str(structural_integrity_parameters)
            + "_"
            + str(virtual_sample_parameters)
            + "_"
            + str(modality_template)
            + "_"
            + str(modality_parameters)
            + "_"
            + str(acquisition_parameters)
        )
        if (
            parameter_id is None
            or parameter_id not in self.acquisition_outputs_parameters.keys()
        ):
            # parameter_id = list(self.acquisition_outputs_parameters.keys())[0]
            return None
        if (
            len(self.acquisition_outputs[parameter_id][replica_number].shape)
            == 3
        ):
            image = self.acquisition_outputs[parameter_id][replica_number][
                frame
            ]
        else:
            image = self.acquisition_outputs[parameter_id][replica_number]
        if return_image:
            return image, self.acquisition_outputs_parameters[parameter_id]
        else:
            plt.imshow(image, cmap=cmap)
            print(self.acquisition_outputs_parameters[parameter_id])

    def preview_image_output_by_parameter_values(self, **kwargs):
        """Not implemented: does nothing."""
        pass

    def preview_reference_image(self, return_image=False, cmap="Grays_r"):
        """
        Preview or return the reference image.

        Parameters
        ----------
        :param return_image: bool, optional
            If True, return the image array instead of displaying it
            (the first frame of a stack is displayed). Defaults to False.
        :param cmap: str, optional
            Colour map. Defaults to "Grays_r".

        Returns
        -------
        numpy.ndarray or None
            The image array if `return_image` is True, otherwise None.
        """
        if return_image:
            return self.reference_image
        else:
            if len(self.reference_image.shape) > 2:
                plt.imshow(self.reference_image[0], cmap=cmap)
            else:
                plt.imshow(self.reference_image, cmap=cmap)
            print(self.reference_image_parameters)

    # set and change parameters
    def set_parameter_values(self, param_group, param_name, values=None):
        """
        Specify list or range of values to use per parameter.

        Parameters
        ----------
        :param param_group: str
            Group of parameter: 'probe', 'virtual_sample',
            'particle_structural_integrity', 'modality' or 'acquisition'.
        :param param_name: str
            Name of parameter to use for sweep.
        :param values: None, tuple, or list, optional
            Parameter values to use. If list, used directly. If tuple,
            interpreted as (start, stop, step) and expanded with
            values_from_range: start, start + step, ... up to stop
            (included). If None, the parameter is not set.

        Returns
        -------
        None
        """
        if param_group in list(self.params_by_group.keys()):
            if values is None:
                # create defaults or ignore this parameter for it to not be used
                pass
            elif type(values) == list:
                # set list directly as the params to use
                self.params_by_group[param_group][param_name] = values
            elif type(values) == tuple:
                # (start, stop, step): values from start to stop inclusive
                self.params_by_group[param_group][param_name] = (
                    values_from_range(*values)
                )
            self.parameters_with_set_values.append(param_name)
        else:
            print(f"{param_group} is not a valid parameter group")

    def set_sweep_parameters(
        self,
        # probe
        probe_target_type=None,
        probe_target_value=None,
        probe_target_option=None,
        probe_model=None,
        probe_fluorophore=None,
        probe_paratope=None,
        probe_conjugation_target_info=None,
        probe_secondary_epitope=None,
        peptide_motif: dict = None,
        probe_distance_to_epitope=None,
        probe_steric_hindrance=None,
        probe_DoL=None,
        probe_wobble_theta=None,
        probe_tilt_theta=None,
        labelling_efficiency=None,
        # structural_integrity
        structural_integrity=None,
        structural_integrity_small_cluster=None,
        structural_integrity_large_cluster=None,
        # vsample
        sample_dimensions=None,
        particle_positions=None,
        particle_orientations=None,
        xy_orientations = None,
        xz_orientations = None,
        yz_orientations = None,
        rotation_angles=None,
        random_orientations=None,
        random_rotations=None,
        orientation_tilt_max=None,
        position_jitter_nm=None,
        minimal_distance=None,
        # modality params
        pixelsize_nm=None,
        lateral_resolution_nm=None,
        axial_resolution_nm=None,
        psf_voxel_nm=None,
        depth_of_field_nm=None,
        # imaging
        exp_time=None,
        **kwargs,
    ):
        """
        Set the values of the parameters to sweep.

        Each argument sets the values of one parameter in its group (probe,
        particle_structural_integrity, virtual_sample, modality or
        acquisition) through set_parameter_values. Prints the parameters set
        for the sweep, and a warning for the ones that were provided but are
        not applied (peptide_motif, minimal_distance and any extra keyword
        argument).

        For each of these parameters, pass a list of values to sweep over, or a
        tuple (start, stop, step), which gives start, start + step, ... up to
        stop (included; see values_from_range). This applies to every
        parameter, numeric or integer, except random_orientations,
        random_rotations, orientation_tilt_max and position_jitter_nm: for
        these a tuple is a list of values, and a single value is accepted.
        For a single value, pass a list with one element.
        If a parameter is None, it is not swept and its default value is used.

        Parameters
        ----------
        :param probe_target_type, probe_target_value, probe_target_option: optional
            Target of the probe (e.g. "Sequence" and the sequence).
        :param probe_model, probe_fluorophore, probe_paratope, probe_conjugation_target_info, probe_secondary_epitope: optional
            Probe structure, fluorophore and binding sites.
        :param peptide_motif: dict, optional
            Peptide motif to target. Not applied in sweeps yet (a warning
            is printed).
        :param probe_distance_to_epitope: optional
            Distance between the probe and its epitope.
        :param probe_steric_hindrance: optional
            Minimum distance between bound probes (steric hindrance).
        :param probe_DoL: optional
            Mean degree of labelling (fluorophores per probe).
        :param probe_wobble_theta: optional
            Maximum angle of probe wobble around the (tilted) normal, in degrees.
        :param probe_tilt_theta: optional
            Mean tilt of the probe axis from the surface normal, in degrees.
        :param labelling_efficiency: optional
            Probability that a probe binds each epitope, between 0 and 1.
        :param structural_integrity, structural_integrity_small_cluster, structural_integrity_large_cluster: optional
            Fraction of the structure kept, and the two cluster distances of
            the structural integrity model.
        :param sample_dimensions: optional
            Size of the virtual sample, [x, y, z] in nm.
        :param particle_positions: optional
            Particle positions in the virtual sample.
        :param particle_orientations: optional
            Particle orientations in the virtual sample.
        :param xy_orientations, xz_orientations, yz_orientations: optional
            Rotation angles, in degrees, from which each particle draws its
            rotation in the xy, xz and yz planes. Setting any of them
            enables random orientations for the sweep.
        :param rotation_angles: optional
            Rotation angles of particles around their axis, in degrees.
        :param random_orientations: optional
            Randomise particle orientations (list of booleans).
        :param random_rotations: optional
            Random in-plane rotation of each particle (list of booleans).
        :param orientation_tilt_max: optional
            Maximum random tilt, in degrees, of each particle about its
            initial orientation (e.g. lying flat on the coverslip).
        :param position_jitter_nm: optional
            Maximum random offset (nm) of every particle, in x and y, drawn
            anew for every repetition. For per-axis offsets, each value is
            [x, y, z], e.g. [[50, 50, 10]].
        :param minimal_distance: optional
            Not applied in sweeps yet (a warning is printed).
        :param pixelsize_nm: optional
            Pixel size of the image, in nm.
        :param lateral_resolution_nm, axial_resolution_nm: optional
            Lateral and axial standard deviations of the PSF, in nm.
        :param psf_voxel_nm: optional
            Voxel size of the PSF, in nm.
        :param depth_of_field_nm: optional
            Depth of field, in nm.
        :param exp_time: optional
            Exposure time per frame, in seconds.
        :param **kwargs:
            Not applied (a warning is printed).

        Returns
        -------
        None
        """
        # Snapshot the parameters the user actually provided so we can report
        # back which ones will be swept and which were accepted but ignored.
        _provided = {
            name: value
            for name, value in locals().items()
            if name not in ("self", "kwargs") and value is not None
        }
        _provided.update(
            {name: value for name, value in kwargs.items() if value is not None}
        )
        if probe_distance_to_epitope is not None:
            self.set_parameter_values(
                "probe",
                "probe_distance_to_epitope",
                values=probe_distance_to_epitope,
            )
        if probe_steric_hindrance is not None:
            self.set_parameter_values(
                "probe",
                "probe_steric_hindrance",
                values=probe_steric_hindrance,
            )
        if probe_DoL is not None:
            self.set_parameter_values("probe", "probe_DoL", values=probe_DoL)
        if probe_wobble_theta is not None:
            self.set_parameter_values(
                "probe", "probe_wobble_theta", values=probe_wobble_theta
            )
        if probe_tilt_theta is not None:
            self.set_parameter_values(
                "probe", "probe_tilt_theta", values=probe_tilt_theta
            )
        if labelling_efficiency is not None:
            self.set_parameter_values(
                "probe", "labelling_efficiency", values=labelling_efficiency
            )
        if probe_target_type is not None:
            self.set_parameter_values(
                "probe", "probe_target_type", values=probe_target_type
            )
        if probe_target_value is not None:
            self.set_parameter_values(
                "probe", "probe_target_value", values=probe_target_value
            )
        if probe_target_option is not None:
            self.set_parameter_values(
                "probe", "probe_target_option", values=probe_target_option
            )
        if probe_model is not None:
            self.set_parameter_values(
                "probe", "probe_model", values=probe_model
            )
        if probe_fluorophore is not None:
            self.set_parameter_values(
                "probe", "probe_fluorophore", values=probe_fluorophore
            )
        if probe_paratope is not None:
            self.set_parameter_values(
                "probe", "probe_paratope", values=probe_paratope
            )
        if probe_conjugation_target_info is not None:
            self.set_parameter_values(
                "probe",
                "probe_conjugation_target_info",
                values=probe_conjugation_target_info,
            )
        if probe_secondary_epitope is not None:
            self.set_parameter_values(
                "probe",
                "probe_secondary_epitope",
                values=probe_secondary_epitope,
            )

        if structural_integrity is not None:
            self.set_parameter_values(
                "particle_structural_integrity",
                "structural_integrity",
                values=structural_integrity,
            )
        if structural_integrity_small_cluster is not None:
            self.set_parameter_values(
                "particle_structural_integrity",
                "structural_integrity_small_cluster",
                values=structural_integrity_small_cluster,
            )
        if structural_integrity_large_cluster is not None:
            self.set_parameter_values(
                "particle_structural_integrity",
                "structural_integrity_large_cluster",
                values=structural_integrity_large_cluster,
            )
        if sample_dimensions is not None:
            self.set_parameter_values(
                "virtual_sample", "sample_dimensions", values=sample_dimensions
            )
        if particle_positions is not None:
            self.set_parameter_values(
                "virtual_sample",
                "particle_positions",
                values=particle_positions,
            )
        if particle_orientations is not None:
            self.set_parameter_values(
                "virtual_sample",
                "particle_orientations",
                values=particle_orientations,
            )
        plane_orientations = self.enable_random_orientations
        if xy_orientations is not None:
            self.set_parameter_values(
                "virtual_sample",
                "xy_orientations",
                values=xy_orientations,
            )
            plane_orientations = True
        if xz_orientations is not None:
            self.set_parameter_values(
                "virtual_sample",
                "xz_orientations",
                values=xz_orientations,
            )
            plane_orientations = True
        if yz_orientations is not None:
            self.set_parameter_values(
                "virtual_sample",
                "yz_orientations",
                values=yz_orientations,
            )
            plane_orientations = True
        self.enable_random_orientations = plane_orientations
        if rotation_angles is not None:
            self.set_parameter_values(
                "virtual_sample", "rotation_angles", values=rotation_angles
            )
        for name, values in (
            ("random_orientations", random_orientations),
            ("random_rotations", random_rotations),
            ("orientation_tilt_max", orientation_tilt_max),
            ("position_jitter_nm", position_jitter_nm),
        ):
            if values is not None:
                if not isinstance(values, (list, tuple)):
                    values = [values]
                self.set_parameter_values("virtual_sample", name, values=list(values))
        if exp_time is not None:
            self.set_parameter_values(
                "acquisition", "exp_time", values=exp_time
            )
        if pixelsize_nm is not None:
            self.set_parameter_values(
                "modality", "pixelsize_nm", values=pixelsize_nm
            )
        if lateral_resolution_nm is not None:
            self.set_parameter_values(
                "modality",
                "lateral_resolution_nm",
                values=lateral_resolution_nm,
            )
        if axial_resolution_nm is not None:
            self.set_parameter_values(
                "modality", "axial_resolution_nm", values=axial_resolution_nm
            )
        if psf_voxel_nm is not None:
            self.set_parameter_values(
                "modality", "psf_voxel_nm", values=psf_voxel_nm
            )
        if depth_of_field_nm is not None:
            self.set_parameter_values(
                "modality", "depth_of_field_nm", values=depth_of_field_nm
            )
        # Parameters accepted by the signature (or via kwargs) that are not yet
        # wired into the sweep. They are silently discarded otherwise, so warn.
        _not_applied = {"peptide_motif", "minimal_distance"} | set(kwargs)
        applied = sorted(name for name in _provided if name not in _not_applied)
        ignored = sorted(name for name in _provided if name in _not_applied)
        if applied:
            print(f"Parameters set for sweep: {', '.join(applied)}")
        if ignored:
            print(
                "WARNING: the following parameters were provided but are not "
                f"applied during the sweep and will be ignored: {', '.join(ignored)}"
            )

    def clear_sweep_parameters(self):
        """
        Clear all parameters set for the sweep, resetting to default values.

        Returns
        -------
        None
        """
        for group_name in self.params_by_group.keys():
            self.params_by_group[group_name] = {}
        self.parameters_with_set_values = []

    def create_parameters_iterables(self):
        """
        Create iterables for all parameter groups based on set values.

        Builds the combinations of values to sweep for each parameter group
        (probe, particle_structural_integrity, virtual_sample, acquisition
        and modality) and stores them in probe_parameters,
        structural_integrity_parameters, vsample_parameters,
        acquisition_parameters and modality_parameters. If no parameter
        has been set in any group, labelling_efficiency is swept over
        [0.5, 1].

        If plane-wise orientations (xy, xz or yz) have been set,
        random_orientations is set to [True] so that they are applied.
        Otherwise random_orientations is left as set by the user or the
        experiment.

        Returns
        -------
        None
        """
        param_groups = list(self.params_by_group.keys())
        no_params_set = True
        for group_name in param_groups:
            if len(self.params_by_group[group_name]) > 0:
                no_params_set = False
        if no_params_set:
            # set default with minimal options to iterate
            self.set_parameter_values(
                "probe", "labelling_efficiency", values=[0.5, 1]
            )

        self.probe_parameters = sweep.create_param_combinations(
            **self.params_by_group["probe"]
        )
        self.structural_integrity_parameters = sweep.create_param_combinations(
            **self.params_by_group["particle_structural_integrity"]
        )
        if self.enable_random_orientations:
            # plane-wise orientations only apply when orientations are randomised
            self.params_by_group["virtual_sample"]["random_orientations"] = [True,]
        self.vsample_parameters = sweep.create_param_combinations(
            **self.params_by_group["virtual_sample"]
        )
        self.acquisition_parameters = sweep.create_param_combinations(
            **self.params_by_group["acquisition"]
        )
        self.modality_parameters = sweep.create_param_combinations(
            **self.params_by_group["modality"]
        )

    def set_analysis_parameters(
        self, metrics_list: list[str] = None, zoom_in: float = None, **kwargs
    ):
        """
        Set analysis parameters for the simulation.

        Parameters
        ----------
        :param metrics_list: list of str, optional
            Not used (select metrics with use_default_metrics and
            add_custom_analysis_metrics).
        :param zoom_in: float, optional
            Stored in analysis_parameters["zoom_in"]; not used by the
            current analysis.
        :param **kwargs: Not used.

        Returns
        -------
        None
        """
        # if metrics_list is not None and type(metrics_list) == list:
        #    self.analysis_parameters["metrics_list"] = metrics_list
        if zoom_in is not None:
            self.analysis_parameters["zoom_in"] = zoom_in

    def set_plot_parameters(self, plot_type, **kwargs):
        """
        Set plotting parameters for a given plot type.

        Parameters
        ----------
        :param plot_type: str
            The type of plot to configure: "heatmaps", "lineplots",
            "general", or a metric name (its own heatmap and line plot
            settings). Other names are ignored.
        :param **kwargs: Plot-specific keyword arguments.

        Returns
        -------
        None
        """
        if plot_type in self.plot_parameters.keys():
            for key, val in kwargs.items():
                self.plot_parameters[plot_type][key] = val

    def set_na_as_zero_in_plots(self, na_as_zero: bool = True):
        """
        Set whether to treat NaN values as zero in plots.

        Parameters
        ----------
        :param na_as_zero: bool, optional
            If True, NaN values will be treated as zero in plots. Defaults to True.
            This does not affect the underlying data, only the visualisation.

        Returns
        -------
        None
        """
        self.plot_parameters["general"]["na_as_zero"] = na_as_zero

    def use_default_metrics(self, metrics=["ssim", "pearson"]):
        """
        Select default metrics to compute in run_analysis.

        Parameters
        ----------
        :param metrics: list of str, optional
            Names of default metrics: "ssim" (structural similarity) and
            "pearson" (Pearson correlation). Defaults to both. If None, no
            default metric is added.

        Returns
        -------
        None
        """
        if metrics is not None:
            for metric_name in metrics:
                self.metrics[metric_name] = self.default_metrics[metric_name]

    def run_analysis(
        self,
        save=True,
        output_name=None,
        output_directory=None,
        plots=False,
        save_images=True,
        capture_outputs=True,
        **kwargs,
    ):
        """
        Analyse image simulations against the specified image reference.

        This method generates a dataframe containing the calculated metrics
        per image (self.analysis["dataframes"]). Virtual samples,
        acquisitions and the reference image are generated first if they
        do not exist yet. If no metric has been selected, the default
        metrics are used.

        Parameters
        ----------
        :param save: bool, optional
            Specify if output analysis will be saved in output_directory. Defaults to True.
        :param output_name: str, optional
            Name to identify analysis output files.
        :param output_directory: str, optional
            Path for writing outputs.
        :param plots: bool, optional
            Generate heatmaps and lineplots from the results dataframe. Defaults to False.
        :param save_images: bool, optional
            Not used (see save_images). Defaults to True.
        :param capture_outputs: bool, optional
            Hide the printed output of virtual sample generation, if the
            acquisitions have not been generated yet. Defaults to True.
        :param **kwargs: Not used.

        Returns
        -------
        None

        Notes
        -----
        If self.use_reference is False, no reference image is generated or
        loaded, and metrics are called with reference_image=None. Only
        metrics that do not need a reference (custom metrics) can be used;
        a ValueError is raised if default metrics are selected.
        """
        if self.acquisition_outputs is None:
            self.generate_acquisitions(capture_outputs=capture_outputs)
        if not self.use_reference:
            reference_image = None
            reference_image_mask = None
            reference_image_parameters = None
            needs_reference = set(self.metrics) & set(self.default_metrics)
            if needs_reference:
                raise ValueError(
                    f"Metrics {sorted(needs_reference)} need a reference image"
                )
        else:
            if self.reference_image is None:
                self.generate_reference_image()
            if len(self.reference_image.shape) == 3:
                # if reference image is 3D, take the first frame
                reference_image = self.reference_image[0]
            else:
                reference_image = self.reference_image
            reference_image_mask = self.reference_image_mask
            reference_image_parameters = self.reference_image_parameters
            if len(self.metrics.keys()) == 0:
                self.use_default_metrics()
        print("Running analysis...")
        measurement_vectors, inputs, metric = (
            sweep.analyse_sweep_single_reference(
                img_outputs=self.acquisition_outputs,
                img_outputs_masks=self.acquisition_outputs_masks,
                img_params=self.acquisition_outputs_parameters,
                reference_image=reference_image,
                reference_image_mask=reference_image_mask,
                reference_params=reference_image_parameters,
                metrics=self.metrics,
                **self.analysis_parameters,
            )
        )
        print("Analysis complete.")
        self.analysis["unsorted"]["measurement_vectors"] = measurement_vectors
        self.analysis["unsorted"]["inputs"] = inputs
        print("Generating analysis dataframe...")
        self.gen_analysis_dataframe()
        print("Analysis dataframe generated.")
        if plots:
            print("Generating analysis plots...")
            for metric_name in self.metrics.keys():
                for plot_type in ["heatmaps", "lineplots"]:
                    self.generate_analysis_plots(
                        plot_type=plot_type,
                        return_figure=True,
                        metric_name=metric_name,
                        filter_dictionary=None,
                        na_as_zero=self.plot_parameters["general"][
                            "na_as_zero"
                        ],
                        **self.plot_parameters[metric_name][plot_type],
                    )
            print("Analysis plots generated.")
        if save:
            print("saving analysis...")
            self.save_analysis(
                output_name=output_name, output_directory=output_directory
            )
            print("Analysis saved.")
        print("Analysis run complete.")

    def gen_analysis_dataframe(self):
        """
        Generate the analysis dataframe from measurement vectors and parameters.

        Returns
        -------
        None
        """
        unformatted_df, self.analysis["dataframes"] = (
            sweep.measurements_dataframe(
                measurement_vectors=self.analysis["unsorted"][
                    "measurement_vectors"
                ],
                probe_parameters=self.probe_parameters,
                p_structural_integrity=self.structural_integrity_parameters,
                sample_params=self.vsample_parameters,
                mod_acq=self.acquisition_parameters,
                mod_names=self.modalities,
                mod_params=self.modality_parameters,
                metric_names=list(self.metrics.keys()),
            )
        )

    # methods to retrieve attributes
    def get_analysis_output(self, keyname="dataframes"):
        """
        Retrieve the analysis output associated with the specified key.

        Parameters
        ----------
        :param keyname: str, optional
            The key corresponding to the desired analysis output. Defaults to "dataframes".

        Returns
        -------
        Any
            The analysis output associated with the given key.

        Raises
        ------
        KeyError
            If the specified key does not exist in the analysis dictionary.
        """
        return self.analysis[keyname]

    def generate_analysis_plots(
        self,
        plot_type=None,
        metric_name=None,
        decimals: int = None,
        return_figure=True,
        filter_dictionary=None,
        na_as_zero=True,
        **kwargs,
    ):
        """
        Generates and stores analysis plots based on the specified plot type and metric.

        Parameters
        ----------
        :param plot_type: str, optional
            The type of plot to generate. Supported types are "heatmaps" and "lineplots".
            If not specified, defaults to "heatmaps".
        :param metric_name: str, optional
            The name of the metric to plot. Required for generating the plot.
        :param decimals: int, optional
            Number of decimal places to format metric values. If not specified, defaults to 3.
        :param return_figure: bool, optional
            Keep the figure (heatmaps return None otherwise). Defaults to True.
        :param filter_dictionary: dict, optional
            {column: value}: heatmaps use only the matching rows.
        :param na_as_zero: bool, optional
            Show missing values as zero. Defaults to True.
        :param **kwargs: Additional keyword arguments passed to the underlying plotting functions.

        Notes
        -----
        The generated plot is stored in the `self.analysis["plots"]` dictionary under the corresponding plot type and metric name.
        Plot parameters are retrieved from `self.plot_parameters` based on the plot type.
        Requires that analysis output dataframes are available via `self.get_analysis_output(keyname="dataframes")`.

        Returns
        -------
        None
        """
        if decimals is None:
            decimals = "%.3f"
        else:
            decimals = "%." + str(decimals) + "f"
        data = self.get_analysis_output(keyname="dataframes")
        if plot_type is None:
            plot_type = "heatmaps"
        if plot_type not in self.analysis["plots"].keys():
            self.analysis["plots"][plot_type] = {}
        plot_params = self.plot_parameters[plot_type]
        if plot_type == "heatmaps":
            metric_plot = self._gen_heatmaps(
                metric_name=metric_name,
                return_figure=return_figure,
                decimals=decimals,
                filter_dictionary=filter_dictionary,
                na_as_zero=na_as_zero,
                **plot_params,
                **kwargs,
            )
            self.analysis["plots"][plot_type][metric_name] = metric_plot
        elif plot_type == "lineplots":
            metric_plot = self._gen_lineplots(
                data=data,
                metric_name=metric_name,
                decimals=decimals,
                return_figure=return_figure,
                filter_dictionary=filter_dictionary,
                na_as_zero=na_as_zero,
                **plot_params,
                **kwargs,
            )
            self.analysis["plots"][plot_type][metric_name] = metric_plot

    def _gen_heatmaps(
        self,
        metric_name=None,
        category: str = None,
        param1: str = None,
        param2: str = None,
        return_figure=False,
        decimals="%.4f",
        filter_dictionary=None,
        annotations=False,
        palette=None,
        na_as_zero=False,
        **kwargs,
    ):
        """
        Generate heatmap plots for the specified metric and parameters.

        Parameters
        ----------
        :param metric_name: str, optional
            Name of the metric to plot.
        :param category: str, optional
            Category for pivoting data (e.g., modality_name).
        :param param1: str, optional
            First parameter for the heatmap axes.
        :param param2: str, optional
            Second parameter for the heatmap axes.
        :param return_figure: bool, optional
            If True, return the matplotlib figure. Defaults to False.
        :param decimals: str, optional
            Format string for decimal places. Defaults to '%.4f'.
        :param filter_dictionary: dict, optional
            {column: value}: use only the matching rows.
        :param annotations: bool, optional
            Write the values in the cells. Defaults to False.
        :param palette: colour map, optional
            Defaults to a diverging palette.
        :param na_as_zero: bool, optional
            Show missing values as zero. Defaults to False.
        :param **kwargs: Passed to _plots.sns_heatmap_pivots.

        Returns
        -------
        matplotlib.figure.Figure or None
            The generated heatmap figure, if return_figure is True.
        """
        if metric_name is None:
            metric_name = list(self.metrics.keys())[0]
        if category is None:
            category = "modality_name"
        if param1 is None:
            param1 = self.parameters_with_set_values[0]
        if param2 is None:
            param_names_set = self.parameters_with_set_values
            if len(param_names_set) >= 2:
                param2 = self.parameters_with_set_values[1]
            else:
                param2 = "probe_n"
        analysis_resut_df = self.get_analysis_output(keyname="dataframes")
        df = copy.deepcopy(self.analysis["dataframes"])
        if is_numeric_dtype(df[param1]):
            df[param1] = df[param1].round(3)
        if is_numeric_dtype(df[param2]):
            df[param2] = df[param2].round(3)
        pre_filter_dt = True
        if filter_dictionary is not None:
            pre_filter_dt = True
        df_categories, titles = sweep.pivot_dataframes_byCategory(
            dataframe=df,
            category_name=category,
            param1=param1,
            param2=param2,
            metric_name=metric_name,
            pre_filter_dt=pre_filter_dt,
            filter_dictionary=filter_dictionary,
            **kwargs,
        )
        conditions = list(df_categories.keys())
        nconditions = len(conditions)
        if palette is None:
            cmap_palette = sns.diverging_palette(
                20, 200, s=80, l=50, as_cmap=True
            )
        else:
            cmap_palette = palette
        plot = _plots.sns_heatmap_pivots(
            df_categories,
            titles,
            annotations=annotations,
            return_figure=return_figure,
            metric_name=metric_name,
            conditions_cmaps=[cmap_palette] * nconditions,
            decimals=decimals,
            na_as_zero=na_as_zero,
            **kwargs,
        )
        return plot

    def _gen_lineplots(
        self,
        data=None,
        x_param=None,
        metric_name=None,
        hue="modality_name",
        style=None,
        markers=None,
        estimator="mean",
        errorbar="ci",
        figsize=[10, 10],
        decimals="%.4f",
        return_figure=True,
        filter_dictionary=None,
        na_as_zero=False,
        **kwargs,
    ):
        """
        Generate line plots for the specified metric and parameters.

        Parameters
        ----------
        :param data: pandas.DataFrame, optional
            Data to plot. If None, uses self.analysis["dataframes"].
        :param x_param: str, optional
            Parameter for the x-axis.
        :param metric_name: str, optional
            Metric to plot on the y-axis.
        :param hue: str, optional
            Variable that defines subsets of the data, which will be drawn on separate lines.
        :param style: str, optional
            Variable that determines the line style.
        :param markers: bool or list, optional
            Markers for the lines.
        :param estimator: str or callable, optional
            Method for aggregating data.
        :param errorbar: str, optional
            Error bar type.
        :param figsize: list, optional
            Figure size.
        :param decimals: str, optional
            Format string for decimal places.
        :param return_figure, filter_dictionary: optional
            Not used (the figure is always returned).
        :param na_as_zero: bool, optional
            Plot missing values as zero. Defaults to False.
        :param **kwargs: Passed to seaborn.lineplot.

        Returns
        -------
        matplotlib.figure.Figure
            The generated line plot figure.
        """
        if data is None:
            data = self.analysis["dataframes"]
        if x_param is None:
            if len(self.parameters_with_set_values) > 0:
                x_param = self.parameters_with_set_values[0]
            else:
                x_param = "labelling_efficiency"
        if metric_name is None:
            metric_name = list(self.metrics.keys())[0]
        if style is None and len(self.parameters_with_set_values) > 1:
            style = self.parameters_with_set_values[1]
        fig, axes = plt.subplots(figsize=figsize)
        if na_as_zero:
            data_to_plot = data.copy(deep=True)
            data_to_plot.fillna(0, inplace=True)
        else:
            data_to_plot = data
        sns.lineplot(
            data=data_to_plot,
            x=x_param,
            y=metric_name,
            hue=hue,
            style=style,
            markers=markers,
            estimator=estimator,
            errorbar=errorbar,
            ax=axes,
            **kwargs,
        )
        axes.yaxis.set_major_formatter(FormatStrFormatter(decimals))
        axes.xaxis.set_major_formatter(FormatStrFormatter(decimals))
        title = estimator + " " + metric_name + " for " + x_param
        if style is not None:
            title = title + " per " + style
        plt.title(title)
        plt.close()
        return fig

    def save_analysis(
        self, output_name=None, output_directory=None, analysis_type=None
    ):
        """
        Saves analysis results, including dataframes and plots, to the specified output directory.

        Parameters
        ----------
        :param output_name: str, optional
            Base name for the output files. If None, defaults to "vLab4mic_results_".
            The current date (YYYYMMDD) will be appended to the name.
        :param output_directory: str, optional
            Directory where the output files will be saved. If None, uses the instance's `output_directory` attribute.
        :param analysis_type: list of str, optional
            Types of analysis outputs to save. Can include "dataframes" and/or "plots".
            If None, both "dataframes" and "plots" are saved.

        Notes
        -----
        Dataframes are saved as CSV files.
        Plots are saved as PNG files, named according to their metric and plot type.
        The method relies on `get_analysis_output` to retrieve the relevant dataframes and plots.

        Returns
        -------
        None
        """
        now = datetime.now()  # dd/mm/YY H:M:S
        dt_string = now.strftime("%Y%m%d")
        if analysis_type is None:
            analysis_type = ["dataframes", "plots"]
        if output_name is None:
            output_name = "vLab4mic_results_"
        output_name = output_name + dt_string
        if output_directory is None:
            output_directory = self.output_directory
        for keyname in analysis_type:
            if keyname == "dataframes":
                df = self.get_analysis_output(keyname)
                df_name = output_name + "_dataframe.csv"
                files_indir = os.listdir(output_directory)
                if df_name in files_indir:
                    count = 1
                    df_name = output_name + "_dataframe_" + str(count) + ".csv"
                    while df_name in files_indir:
                        count += 1
                        df_name = (
                            output_name + "_dataframe_" + str(count) + ".csv"
                        )
                df.to_csv(os.path.join(output_directory, df_name), index=False)
            elif keyname == "plots":
                plots_dictionary = self.get_analysis_output(keyname)
                for plot_type, plots_by_metric in plots_dictionary.items():
                    for metric, plot in plots_by_metric.items():
                        figure_name = (
                            output_name
                            + "_"
                            + metric
                            + "_"
                            + plot_type
                            + ".png"
                        )
                        current_files = os.listdir(output_directory)
                        if figure_name in current_files:
                            count = 1
                            figure_name = (
                                output_name
                                + "_"
                                + metric
                                + "_"
                                + plot_type
                                + "_"
                                + str(count)
                                + ".png"
                            )
                            while figure_name in current_files:
                                count += 1
                                figure_name = (
                                    output_name
                                    + "_"
                                    + metric
                                    + "_"
                                    + plot_type
                                    + "_"
                                    + str(count)
                                    + ".png"
                                )
                        plot.savefig(
                            os.path.join(output_directory, figure_name)
                        )

    def save_images(
        self, output_name=None, output_directory=None, floats_as=float
    ):
        """
        Save simulated acquisition images and the reference image to disk in TIFF format.

        Parameters
        ----------
        :param output_name: str, optional
            Not used (files are named after the parameter combination ID).
        :param output_directory: str, optional
            Directory where images will be saved. If not provided, a new
            subdirectory "simulated_images_<YYYYMMDD>" (with a counter if it
            exists) of `self.output_directory` is created.
        :param floats_as: callable, optional
            Function to convert numpy float64 values in parameter dictionaries to another type (e.g., float). Defaults to float.

        Returns
        -------
        None

        Notes
        -----
        - Iterates over all parameter combinations in `self.acquisition_outputs`.
        - For each combination, concatenates all replicate images and saves the result as a TIFF file named after the parameter combination ID. If the replicates of a combination differ in image size, each is saved as <combination ID>_rep<NNN>.tiff instead.
        - If `self.reference_image` is present, saves it as "reference.tiff" in the output directory.
        - Saves acquisition parameters as a YAML file in the output directory.
        """
        now = datetime.now()  # dd/mm/YY H:M:S
        dt_string = now.strftime("%Y%m%d")
        if output_name is None:
            output_name = "vLab4mic_images_"
        if output_directory is None:
            foldername = "simulated_images_" + dt_string
            filesindir = os.listdir(self.output_directory)
            if foldername in filesindir:
                count = 1
                foldername = "simulated_images_" + dt_string + "_" + str(count)
                while foldername in filesindir:
                    count += 1
                    foldername = (
                        "simulated_images_" + dt_string + "_" + str(count)
                    )
            output_directory = os.path.join(self.output_directory, foldername)
            if not os.path.exists(output_directory):
                os.makedirs(output_directory)
        for (
            param_combination_id,
            replicates,
        ) in self.acquisition_outputs.items():
            shapes = {np.shape(replicate)[1:] for replicate in replicates}
            if len(shapes) == 1:
                # one stack per combination, replicates one after the other
                image = np.concatenate(replicates)
                dir_name = os.path.join(output_directory, param_combination_id + ".tiff")
                tiff.imwrite(dir_name, image)
            else:
                # the image size can differ between replicates (it follows
                # the extent of each virtual sample): one file per replicate
                for i, replicate in enumerate(replicates):
                    name = f"{param_combination_id}_rep{i:03d}.tiff"
                    tiff.imwrite(os.path.join(output_directory, name), replicate)
        if floats_as is not None and callable(floats_as):
            copy_of_params = copy.deepcopy(self.acquisition_outputs_parameters)
            for combination_id, list_of_parameters in copy_of_params.items():
                for parameter in list_of_parameters:
                    if type(parameter) is dict:
                        for parameter_name in parameter.keys():
                            if type(parameter[parameter_name]) is np.float64:
                                parameter[parameter_name] = floats_as(
                                    parameter[parameter_name]
                                )
            save_yaml(
                data=copy_of_params,
                name="acquisition_parameters",
                output_directory=output_directory,
            )
        else:
            save_yaml(
                data=self.acquisition_outputs_parameters,
                name="acquisition_parameters",
                output_directory=output_directory,
            )
        if self.reference_image is not None:
            # save reference image
            # save reference image without overwriting a condition
            dir_name_ref = os.path.join(output_directory, "reference.tiff")
            tiff.imwrite(dir_name_ref, self.reference_image)

    def add_custom_analysis_metrics(
        self,
        custom_metrics: list[callable] = None,
        heatmap_params={"cmaps_range": "each"},
        lineplots_params=None,
        clear_existing_metrics = False,
        **kwargs,
    ):
        """
        Add custom analysis metric functions to the sweep generator.

        Parameters
        ----------
        :param custom_metrics: list of callable
            Metric functions. Each is named after its __name__ in the
            results and plots, and must accept the keyword arguments given
            in Notes.
        :param heatmap_params: dict, optional
            Heatmap plot parameters for these metrics.
            Defaults to {"cmaps_range": "each"}.
        :param lineplots_params: dict, optional
            Line plot parameters for these metrics. Defaults to None (no
            specific parameters).
        :param clear_existing_metrics: bool, optional
            Remove the metrics selected before this call. Defaults to False.
        :param **kwargs:
            Not used.

        Returns
        -------
        None

        Notes
        -----
        Each metric is called once per simulated image with these keyword
        arguments, and returns a number:
            def custom_metric(reference_image=None,
                              reference_image_pixelsize_nm=None,
                              reference_image_mask=None,
                              simulated_image=None,
                              simulated_image_pixelsize_nm=None,
                              simulated_image_mask=None, **kwargs) -> float:
        simulated_image is the first frame of the simulation; the reference
        arguments are None when the sweep runs without a reference.
        """
        current_metrics = list(self.metrics.keys())
        for m in range(len(custom_metrics)):
            metric_name = custom_metrics[m].__name__
            if metric_name not in current_metrics:
                # self.analysis_parameters["metrics_list"].append(metric_name)
                self.plot_parameters[metric_name] = dict()
            # change plot parameters to different method
            if heatmap_params is not None:
                self.plot_parameters[metric_name]["heatmaps"] = heatmap_params
            else:
                self.plot_parameters[metric_name]["heatmaps"] = {}
            if lineplots_params is not None:
                self.plot_parameters[metric_name][
                    "lineplots"
                ] = lineplots_params
            else:
                self.plot_parameters[metric_name]["lineplots"] = {}
            self.metrics[metric_name] = custom_metrics[m]
        if clear_existing_metrics:
            for c_metrics in current_metrics:
                del self.metrics[c_metrics]
        
    def virtual_sample_from_image(self, image, as_int=True, **kwargs):
        """
        Position the particles of the virtual sample from an image.

        Calls ExperimentParametrisation.use_image_for_positioning with the
        image minimum as background, which sets the particle positions and
        the sample size from the image.

        Parameters
        ----------
        :param image: numpy.ndarray
            2D image used to position particles.
        :param as_int: bool, optional
            Convert the image to integers first. Defaults to True.
        :param **kwargs:
            Passed to use_image_for_positioning, e.g. pixelsize (nm), mode
            ("mask" or "localmaxima") and npositions (number of particles in
            "mask" mode, default 1) and background (default: image minimum).

        Returns
        -------
        None
        """
        if as_int:
            experimental_image_int = np.array(image, dtype=int)
        else:
            experimental_image_int = image
        print("Using image to position particles in virtual sample")
        # the image minimum is the default background
        kwargs.setdefault("background", experimental_image_int.min())
        self.experiment.use_image_for_positioning(
            img=experimental_image_int,
            **kwargs
        )
        print(f"Virtual sample parameterised to: {self.experiment.virtualsample_params}")

def values_from_range(start, stop, step):
    """
    Values of a sweep range given as (start, stop, step).

    Parameters
    ----------
    start, stop, step : float or int
        First value, last value and step. The number of values is
        round((stop - start) / step) + 1, so stop is included when the
        range is a whole number of steps, and floating-point division
        does not drop the last value.

    Returns
    -------
    list
        Values start, start + step, ... up to stop. Integers if start,
        stop and step are all integers.
    """
    if step == 0:
        raise ValueError("The step of a sweep range cannot be 0")
    num = int(round((stop - start) / step)) + 1
    if num < 1:
        raise ValueError(f"Empty sweep range ({start}, {stop}, {step})")
    values = start + step * np.arange(num)
    if all(isinstance(v, (int, np.integer)) for v in (start, stop, step)):
        return [int(v) for v in values]
    return [float(v) for v in values]


def run_parameter_sweep(
    structures: list[str] = None,
    probe_templates: list[str] = None,
    modalities: list[str] = None,
    structure_is_path: bool = False,
    output_directory: str = None,
    output_name: str = None,
    save_analysis_results: bool = True,
    analysis_plots: bool = True,
    save_sweep_images: bool = True,
    sweep_repetitions: int = 3,
    return_generator: bool = False,
    number_of_particles: int = 1,
    particle_positions: int = None,
    reference_structure=None,
    reference_structure_is_path: bool = None,
    reference_probe=None,
    reference_parameters: dict = None,
    reference_image= None,
    reference_image_parameters = None,
    use_reference: bool = True,
    clear_experiment=True,
    run_analysis=True,
    # parameters to sweep
    probe_target_type=None,
    probe_target_value=None,
    probe_target_option=None,
    probe_model=None,
    probe_fluorophore=None,
    probe_paratope=None,
    probe_conjugation_target_info=None,
    probe_secondary_epitope=None,
    peptide_motif: dict = None,
    probe_distance_to_epitope=None,
    probe_steric_hindrance=None,
    probe_DoL=None,
    probe_wobble_theta=None,
    probe_tilt_theta=None,
    labelling_efficiency=None,
    structural_integrity=None,
    structural_integrity_small_cluster=None,
    structural_integrity_large_cluster=None,
    sample_dimensions=None,
    particle_orientations=None,
    xy_orientations = None,
    xz_orientations = None,
    yz_orientations = None,
    rotation_angles=None,
    random_orientations=None,
    random_rotations=None,
    orientation_tilt_max=None,
    position_jitter_nm=None,
    structure_normal_orientation=None,
    minimal_distance=None,
    pixelsize_nm=None,
    lateral_resolution_nm=None,
    axial_resolution_nm=None,
    psf_voxel_nm=None,
    depth_of_field_nm=None,
    exp_time=None,
    # for plot generation
    na_as_zero=True,
    custom_metrics: list[callable] = None,
    default_metrics =  ["ssim", "pearson"],
    plot_parameters=None,
    random_seed: int = None,
    # Parameterise vsample from image
    image4vsample = None,
    image4vsample_parameters = None,
    capture_outputs=True
):
    """
    Run a parameter sweep for virtual microscopy simulations and analysis.

    This function automates the process of generating virtual samples, simulating
    acquisitions, and performing analysis across a range of user-specified parameters.
    It supports batch processing of multiple structures, probes, modalities, and
    imaging/acquisition settings, and can optionally save results and images.

    Parameters
    ----------
    :param structures: list of str, optional
        List of structure IDs or file paths to use in the sweep.
    :param probe_templates: list of str, optional
        List of probe configuration filenames to use in the sweep.
    :param modalities: list of str, optional
        List of imaging modality names to use in the sweep.
    :param structure_is_path: bool, optional
        If True, structures are paths to structure files (CIF/PDB) rather
        than IDs. Default is False.
    :param output_directory: str, optional
        Directory to save outputs. If None, uses default.
    :param output_name: str, optional
        Base name for output files.
    :param save_analysis_results: bool, optional
        Whether to save analysis results. Default is True.
    :param analysis_plots: bool, optional
        Whether to generate analysis plots (saved with
        save_analysis_results). Default is True.
    :param save_sweep_images: bool, optional
        Whether to save simulated images (only if run_analysis is True).
        Default is True.
    :param sweep_repetitions: int, optional
        Number of repetitions per parameter combination. Default is 3.
    :param return_generator: bool, optional
        If True, return the sweep_generator instance. Default is False.
    :param number_of_particles: int, optional
        Number of particles per virtual sample. Default is 1.
    :param particle_positions: int or list, optional
        Explicit particle positions to use. If None, positions are generated.
    :param reference_structure: str, optional
        Structure ID or path for the reference sample.
    :param reference_structure_is_path: bool, optional
        If True, reference_structure is a path to a structure file. If None,
        follows structure_is_path.
    :param reference_probe: str, optional
        Probe configuration for the reference sample. Currently replaced
        by the first sweep probe when the reference is generated (see
        sweep_generator.generate_reference_sample).
    :param reference_parameters: dict, optional
        Virtual sample parameters for the reference sample (see
        sweep_generator.set_reference_parameters).
    :param reference_image: numpy.ndarray, optional
        Image to use as reference instead of a simulated one. Used only if
        reference_image_parameters is also given.
    :param reference_image_parameters: dict, optional
        Passed to sweep_generator.load_reference_image, e.g.
        {"ref_pixelsize": 100} (nm) and reference_image_mask.
    :param use_reference: bool, optional
        If False, the sweep is simulated and analysed without a reference
        image: none is generated (so the reference structure is not loaded)
        or loaded, and the reference_* parameters are ignored. Default
        metrics are not used; custom_metrics are called with
        reference_image=None. Default is True.
    :param clear_experiment: bool, optional
        Whether to clear the experiment before running. Default is True.
    :param run_analysis: bool, optional
        Whether to simulate and analyse the sweep. If False, the sweep is
        only set up (use return_generator to run it later). Default is True.
    For each of these parameters, pass a list of values to sweep over, or a
    tuple (start, stop, step), which gives start, start + step, ... up to
    stop (included; see values_from_range). This applies to every
    parameter, numeric or integer, except random_orientations,
    random_rotations, orientation_tilt_max and position_jitter_nm, which
    also accept a single value.
    For a single value, pass a list with one element.
    If a parameter is None, it is not swept and its default value is used.
    See sweep_generator.set_sweep_parameters for their meaning and units.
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
        - random_orientations, random_rotations, orientation_tilt_max (maximum
          random tilt in degrees about the initial orientation)
        - position_jitter_nm (maximum random offset in nm of every particle
          in x and y, drawn anew for every repetition; off by default; for
          per-axis offsets each value is [x, y, z])
        - minimal_distance
        - pixelsize_nm
        - lateral_resolution_nm
        - axial_resolution_nm
        - psf_voxel_nm
        - depth_of_field_nm
        - exp_time
    :param structure_normal_orientation: str or numpy.ndarray, optional
        How probe normals are computed on every structure: a mode such as
        "local_plane" (correct on flat surfaces), or a normal vector (mode
        "global"). Default: the structure default.
    :param na_as_zero: bool, optional
        Show missing metric values as zero in plots. Default is True.
    :param custom_metrics: list of callable, optional
        Additional metrics, e.g. from
        analysis.distinguishability.feature_metrics; see
        sweep_generator.add_custom_analysis_metrics.
    :param default_metrics: list of str, optional
        Default metrics to compute against the reference. Default is
        ["ssim", "pearson"]. Ignored if use_reference is False; with a
        reference and no metric selected at all, both are used.
    :param plot_parameters: dict, optional
        Plot settings as {plot_type: {parameter: value}}, passed to
        sweep_generator.set_plot_parameters, e.g.
        {"heatmaps": {"param1": "labelling_efficiency",
        "param2": "structural_integrity"}}.
    :param random_seed: int, optional
        Seed for reproducible sweeps.
    :param image4vsample: numpy.ndarray, optional
        Image used to position particles in the virtual samples (see
        sweep_generator.virtual_sample_from_image). Used only if
        image4vsample_parameters is also given; takes precedence over
        particle_positions and number_of_particles.
    :param image4vsample_parameters: dict, optional
        Passed to sweep_generator.virtual_sample_from_image, e.g.
        {"pixelsize": 100, "mode": "mask", "npositions": 3}.
    :param capture_outputs: bool, optional
        Hide the printed output of virtual sample generation. Default is True.

    Returns
    -------
    sweep_generator or None
        If return_generator is True, returns the sweep_generator instance.
        Otherwise, returns None.

    Notes
    -----
    - This function is the main entry point for running parameter sweeps in vLab4Mic.
    - All major simulation and analysis steps are automated.
    - For advanced usage, see the sweep_generator class and related documentation.
    """
    sweep_gen = sweep_generator(random_seed=random_seed)
    if clear_experiment:
        sweep_gen.experiment.clear_experiment()
    sweep_gen.select_structures(
        structures=structures, structure_is_path=structure_is_path
    )
    sweep_gen.select_probe_templates(probe_templates=probe_templates)
    sweep_gen.select_modalities(modalities=modalities)
    sweep_gen.set_output_directory(output_directory=output_directory)
    sweep_gen.set_number_of_repetitions(sweep_repetitions)
    # number of particles across sweep
    if image4vsample is not None and image4vsample_parameters is not None:
        # use image to parameterise virtual sample
        sweep_gen.virtual_sample_from_image(
            image=image4vsample,
            **image4vsample_parameters
        )   
    elif particle_positions is not None:
        # set those positions
        sweep_gen.experiment.set_virtualsample_params(
            particle_positions=particle_positions
        )
    else:
        sweep_gen.experiment.set_virtualsample_params(
            number_of_particles=number_of_particles
        )

    sweep_gen.set_sweep_parameters(
        probe_target_type=probe_target_type,
        probe_target_value=probe_target_value,
        probe_target_option=probe_target_option,
        probe_model=probe_model,
        probe_fluorophore=probe_fluorophore,
        probe_paratope=probe_paratope,
        probe_conjugation_target_info=probe_conjugation_target_info,
        probe_secondary_epitope=probe_secondary_epitope,
        peptide_motif=peptide_motif,
        probe_distance_to_epitope=probe_distance_to_epitope,
        probe_steric_hindrance=probe_steric_hindrance,
        probe_DoL=probe_DoL,
        probe_wobble_theta=probe_wobble_theta,
        probe_tilt_theta=probe_tilt_theta,
        labelling_efficiency=labelling_efficiency,
        structural_integrity=structural_integrity,
        structural_integrity_small_cluster=structural_integrity_small_cluster,
        structural_integrity_large_cluster=structural_integrity_large_cluster,
        sample_dimensions=sample_dimensions,
        particle_orientations=particle_orientations,
        xy_orientations = xy_orientations,
        xz_orientations = xz_orientations,
        yz_orientations = yz_orientations,
        rotation_angles=rotation_angles,
        random_orientations=random_orientations,
        random_rotations=random_rotations,
        orientation_tilt_max=orientation_tilt_max,
        position_jitter_nm=position_jitter_nm,
        minimal_distance=minimal_distance,
        pixelsize_nm=pixelsize_nm,
        lateral_resolution_nm=lateral_resolution_nm,
        axial_resolution_nm=axial_resolution_nm,
        psf_voxel_nm=psf_voxel_nm,
        depth_of_field_nm=depth_of_field_nm,
        exp_time=exp_time,
    )
    if structure_normal_orientation is not None:
        if isinstance(structure_normal_orientation, str):
            sweep_gen.set_structure_normal_params(mode=structure_normal_orientation)
        else:
            sweep_gen.set_structure_normal_params(
                mode="global", normal_vector=np.asarray(structure_normal_orientation)
            )
    sweep_gen.use_reference = use_reference
    if use_reference:
        if (
            reference_image is not None
            and reference_image_parameters is not None
        ):
            sweep_gen.load_reference_image(
                reference_image=reference_image,
                **reference_image_parameters
            )
        if reference_parameters is None:
            reference_parameters = dict()
        sweep_gen.set_reference_parameters(
            reference_structure=reference_structure,
            reference_structure_is_path=reference_structure_is_path,
            reference_probe=reference_probe,
            **reference_parameters,
        )
        sweep_gen.use_default_metrics(metrics=default_metrics)
    sweep_gen.set_na_as_zero_in_plots(na_as_zero=na_as_zero)
    if custom_metrics is not None:
        sweep_gen.add_custom_analysis_metrics(custom_metrics=custom_metrics)
    if plot_parameters is not None:
        for plot_type, parameters in plot_parameters.items():
            sweep_gen.set_plot_parameters(plot_type=plot_type, **parameters)

    if run_analysis:
        sweep_gen.run_analysis(
            save=save_analysis_results,
            plots=analysis_plots,
            output_name=output_name,
            capture_outputs=capture_outputs
            )
        if save_sweep_images:
            sweep_gen.save_images(
                output_name=output_name, output_directory=output_directory
            )
    if return_generator:
        return sweep_gen
