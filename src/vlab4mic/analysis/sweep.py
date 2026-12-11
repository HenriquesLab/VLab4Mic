from ..experiments import ExperimentParametrisation
from ..utils.io.yaml_functions import load_yaml
import os
import vlab4mic
from . import metrics
import numpy as np
import pandas as pd
import itertools
import copy
from tqdm.auto import tqdm
from IPython.utils import io


def sweep_vasmples(
    experiment: ExperimentParametrisation = None,
    structures=None,
    probes=None,
    probe_parameters=None,
    particle_structural_integrity=None,
    virtual_samples=None,
    repetitions=1,
    use_experiment_structure=False,
    structure_is_path=False,
    structure_normal_params=None,
    **kwargs,
):
    """
    Generate virtual samples for all combinations of structures, probes, probe parameters, structural_integrity, and virtual sample parameters.

    The particle positions of the first virtual sample (or those already in
    the experiment) are reused for every later sample, unless
    particle_positions is swept.

    Parameters
    ----------
    experiment : ExperimentParametrisation, optional
        Experiment object to use. If None, a new one is created.
    structures : list, optional
        List of structure IDs, or of paths to structure files if
        structure_is_path is True. Default ["1XI5"].
    probes : list, optional
        List of probe names. Default ["NHS_ester"].
    probe_parameters : dict, optional
        {index: probe parameters} (see create_param_combinations). The
        fluorophore is set to AF647. Default: the probe template values.
    particle_structural_integrity : dict, optional
        {index: structural integrity parameters}. Default: none.
    virtual_samples : dict, optional
        {index: virtual sample parameters}. Default:
        {0: {"random_orientations": False}}.
    repetitions : int, optional
        Number of virtual samples for each combination. Default 1.
    use_experiment_structure : bool, optional
        Use the structure already selected in the experiment.
    structure_is_path : bool, optional
        If True, structures are paths to structure files. Default False.
    structure_normal_params : dict, optional
        Arguments of ExperimentParametrisation.set_structure_normal_params,
        applied to every structure after it is built (e.g. mode
        "local_plane" for flat surfaces). Default: the structure default.
    **kwargs
        Not used.

    Returns
    -------
    experiment : ExperimentParametrisation
        The experiment object used.
    vsample_outputs : dict
        {combination ID: list of exported virtual samples, one per
        repetition}. The ID is "<probe>_<probe parameters>_<structural
        integrity>_<virtual sample>" (indices).
    vsample_params : dict
        {combination ID: [structure, probe, probe parameters, structural
        integrity parameters, virtual sample parameters]}.
    """
    # empty lists, but fill up with default
    pck_dir = os.path.dirname(os.path.abspath(vlab4mic.__file__))
    local_dir = os.path.join(pck_dir, "configs")
    default_probe = "NHS_ester"
    default_fluorophore = "AF647"
    if experiment is None:
        experiment = ExperimentParametrisation()
        experiment.clear_experiment()
    if structures is None:
        structures = [
            "1XI5",
        ]
    if probes is None:
        print("Probe list is None. Using default probe")
        probes = [
            default_probe,
        ]
    if probe_parameters is None:
        probe_filepath = os.path.join(
            local_dir, "probes", default_probe + ".yaml"
        )
        default_params = load_yaml(probe_filepath)
        probe_parameters = dict()
        probe_parameters[0] = None
    if particle_structural_integrity is None:
        particle_structural_integrity = dict()
        particle_structural_integrity[0] = {"use_structural_integrity": False}
    if virtual_samples is None:
        # vprobe_filepath = os.path.join(local_dir, "probes", default_probe + ".yaml")
        # default_vsample =  load_yaml(vprobe_filepath)
        virtual_samples = dict()
        virtual_samples[0] = {"random_orientations": False}
        # virtual_samples = [
        #    None,
        # ]
    vsample_params = dict()
    vsample_outputs = dict()
    if "relative_positions" in experiment.virtualsample_params.keys():
        relative_positions = copy.deepcopy(
            experiment.virtualsample_params["relative_positions"]
        )
        relative_positions_exist = True
    else:
        relative_positions_exist = False
        relative_positions = None

    for struct in structures:
        if use_experiment_structure:
            print("use_experiment_structure == True")
            experiment.build(
                modules=[
                    "structure",
                ]
            )
        elif structure_is_path:
            print("structure_is_path == True")
            experiment.select_structure(
                structure_path=struct,
            )
        else:
            experiment.structure_id = struct
            experiment._build_structure()
        if structure_normal_params is not None:
            experiment.set_structure_normal_params(**structure_normal_params)
        # for rep in range(repetitions):
        probe_n = 0
        for probe in probes:
            print(f"probe: {probe}")
            # probe_param_n = 0
            for probe_param_n, p_param in probe_parameters.items():
                # copy p_param?
                experiment.remove_probes()
                if p_param is None:
                    experiment.add_probe(
                        probe_template=probe,
                    )
                    # experiment.probe_parameters[probe] = default_params
                else:
                    p_param_copy = copy.deepcopy(p_param)
                    p_param_copy["fluorophore_id"] = default_fluorophore
                    experiment.add_probe(probe_template=probe, **p_param_copy)
                for (
                    structural_integrity_n,
                    structural_integrity_pars,
                ) in particle_structural_integrity.items():
                    particle_structural_integrity_copy = copy.deepcopy(
                        structural_integrity_pars
                    )
                    structural_integrity_small_cluster = None
                    structural_integrity_large_cluster = None
                    structural_integrity = None
                    for (
                        d_key,
                        d_val,
                    ) in particle_structural_integrity_copy.items():
                        if d_key == "structural_integrity_small_cluster":
                            structural_integrity_small_cluster = d_val
                        if d_key == "structural_integrity_large_cluster":
                            structural_integrity_large_cluster = d_val
                        if d_key == "structural_integrity":
                            structural_integrity = d_val
                    experiment.set_structural_integrity(
                        structural_integrity=structural_integrity,
                        structural_integrity_small_cluster=structural_integrity_small_cluster,
                        structural_integrity_large_cluster=structural_integrity_large_cluster,
                    )
                    print(experiment.probe_parameters)
                    experiment._build_particle(keep=True)
                    if experiment.generators_status("particle"):
                        if len(experiment.particle.emitters) == 0:
                            print(
                                f"Skipping {probe}. No emitters were generated"
                            )
                            break
                    else:
                        break
                    # vsample_n = 0
                    for vsample_n, vsample_pars in virtual_samples.items():
                        _exported_field = None
                        # combination += str(vsample_n)
                        # experiment.set_virtualsample_params(update_mode=True, **vsample_pars)
                        # _exported_field = experiment._build_coordinate_field(
                        #    keep=False, use_self_particle=True, **vsample_pars
                        # )
                        for rep in range(repetitions):
                            if (
                                relative_positions_exist
                                and relative_positions is not None
                            ):  # keep the same positions
                                experiment.clear_virtual_sample()
                                # positions swept explicitly take precedence
                                vsample_kwargs = dict(vsample_pars)
                                vsample_kwargs.setdefault(
                                    "particle_positions", relative_positions
                                )
                                experiment.set_virtualsample_params(
                                    update_mode=True, **vsample_kwargs
                                )
                                experiment.build(
                                    modules=["coordinate_field"],
                                    use_self_particle=True,
                                )
                            else:
                                experiment.clear_virtual_sample()
                                experiment.set_virtualsample_params(
                                    update_mode=True, **vsample_pars
                                )
                                experiment.build(
                                    modules=["coordinate_field"],
                                    use_self_particle=True,
                                )
                                relative_positions = copy.deepcopy(
                                    experiment.coordinate_field.molecules_params[
                                        "relative_positions"
                                    ]
                                )
                                relative_positions_exist = True
                            _exported_field = (
                                experiment.coordinate_field.export_field()
                            )
                            combination_n = (
                                str(probe_n)
                                + "_"
                                + str(probe_param_n)
                                + "_"
                                + str(structural_integrity_n)
                                + "_"
                                + str(vsample_n)
                            )
                            _parameters = [
                                struct,
                                probe,
                                p_param,
                                structural_integrity_pars,
                                vsample_pars,
                            ]
                            if combination_n not in vsample_params.keys():
                                vsample_params[combination_n] = _parameters
                                vsample_outputs[combination_n] = []
                            vsample_outputs[combination_n].append(
                                _exported_field
                            )
            probe_n += 1
    return experiment, vsample_outputs, vsample_params


def sweep_modalities_updatemod(
    experiment: ExperimentParametrisation = None,
    vsample_outputs=None,
    vsampl_pars=None,
    modalities: list = None,
    modality_params: dict = None,
    modality_acq_prams: dict = None,
):
    """
    Simulate image acquisitions for all virtual samples and modalities.

    Parameters
    ----------
    experiment : ExperimentParametrisation, optional
        Experiment object to use. If None, a new one is created.
    vsample_outputs : dict
        Virtual samples, as returned by sweep_vasmples.
    vsampl_pars : dict
        Virtual sample parameters, as returned by sweep_vasmples.
    modalities : list or str, optional
        List of modality names, or "all" (Widefield, Confocal, SMLM, STED).
        Default: STED.
    modality_params : dict, optional
        {index: modality parameters} (see create_param_combinations).
    modality_acq_prams : dict, optional
        {index: acquisition parameters}. Default: channel "ch0".

    Returns
    -------
    experiment : ExperimentParametrisation
        The experiment object used.
    mod_outputs : dict
        {combination ID: list of image stacks (frames, x, y), one per
        virtual sample}. The ID extends the virtual sample ID with
        "_<modality>_<modality parameters>_<acquisition>" (indices).
    mod_params : dict
        {combination ID: virtual sample parameters + [modality name,
        modality parameters (with "pixelsize" in nm), acquisition
        parameters]}.
    pixelsizes : dict
        Detector pixel size of each modality.
    mod_outputs_masks : dict
        {combination ID: list of boolean masks of the virtual sample, per
        modality}.
    """
    default_mod = "Confocal"
    default_aqc = dict(nframes=2, exp_time=0.005)
    default_vsample = "None"
    mod_outputs = dict()
    mod_outputs_masks = dict()
    mod_params = dict()
    if experiment is None:
        experiment = ExperimentParametrisation()
    if vsample_outputs is None:
        vsample_outputs = [
            default_vsample,
        ]
        # needs default sample. can be a minimal field with a single emitter
    experiment.clear_modalities()
    if modalities == "all":
        list_of_locals = ["Widefield", "Confocal", "SMLM", "STED"]
        for local_mode in list_of_locals:
            experiment.add_modality(local_mode)
    elif modalities is None:
        experiment.add_modality("STED")
    else:
        for modality_name in modalities:
            experiment.add_modality(modality_name)
    if modality_params is None:
        modality_params = {}
        modality_params[0] = {}
    if modality_acq_prams is None:
        modality_acq_prams = {}
        modality_acq_prams[0] = None
    experiment._build_imager(use_local_field=False, prints=False)
    with io.capture_output() as captured:
        experiment._gen_modality_noise_images()
    pixelsizes = dict()
    imager_scale = experiment.imager.roi_params["scale"]
    scalefactor = np.ceil(imager_scale / 1e-9)  # in nanometers
    for mod_name, parameters in experiment.imaging_modalities.items():
        pixelsizes[mod_name] = np.array(
            parameters["detector"]["pixelsize"] * scalefactor
        )
    for vsmpl_id in tqdm(
        list(vsampl_pars.keys()),
        position=0,
        leave=True,
        desc="Unique parameter combination",
    ):
        for virtualsample in tqdm(
            list(vsample_outputs[vsmpl_id]),
            position=1,
            leave=False,
            desc="Repeats",
        ):
            experiment.imager.import_field(**virtualsample)
            with io.capture_output() as captured:
                mod_n = 0
                for modality_name in experiment.selected_mods.keys():
                    for mod_pars_number, mod_pars in modality_params.items():
                        print(
                            f"Modality: {modality_name}, params set: {mod_pars} "
                        )
                        experiment.update_modality(modality_name, **mod_pars)
                        # calculate virtual sample mask per modality
                        vsample_mask_per_mod = (
                            experiment.imager.generate_modality_mask(
                                modality=modality_name
                            )
                        )
                        # mod_threshold = 1  # needs to be modality specific
                        for (
                            mod_acq_number,
                            acq_pars,
                        ) in modality_acq_prams.items():
                            if acq_pars is not None:
                                # keep the swept acquisition parameters
                                # (e.g. exp_time) and add the default
                                # channel if none is given
                                acq_pars = dict(acq_pars)
                                if "channels" not in acq_pars.keys():
                                    acq_pars["channels"] = ["ch0"]
                                channel = acq_pars["channels"][0]
                                experiment.set_modality_acq(
                                    modality_name=modality_name, **acq_pars
                                )
                            else:
                                channel = "ch0"
                                experiment.set_modality_acq(
                                    modality_name=modality_name,
                                    channels=[
                                        channel,
                                    ],
                                )
                                acq_pars = {
                                    "channels": [
                                        channel,
                                    ]
                                }
                            # iteration_name = combination
                            (
                                modality_timeseries,
                                modality_timeseries_noiseless,
                            ) = experiment.run_simulation(
                                name="", save=False, modality=modality_name
                            )
                            mod_comb = (
                                vsmpl_id
                                + "_"
                                + str(mod_n)
                                + "_"
                                + str(mod_pars_number)
                                + "_"
                                + str(mod_acq_number)
                            )
                            mod_parameters = copy.copy(vsampl_pars[vsmpl_id])
                            mod_parameters.append(modality_name)
                            pxsize = (
                                experiment.imager.modalities[modality_name][
                                    "detector"
                                ]["pixelsize"]
                                * 1000
                            )
                            mod_params_copy = copy.deepcopy(mod_pars)
                            mod_params_copy["pixelsize"] = pxsize
                            mod_parameters.append(mod_params_copy)
                            mod_parameters.append(acq_pars)
                            if mod_comb not in mod_params.keys():
                                mod_params[mod_comb] = mod_parameters
                                mod_outputs[mod_comb] = []
                            if mod_comb not in mod_outputs_masks.keys():
                                mod_outputs_masks[mod_comb] = []
                            mod_outputs[mod_comb].append(
                                modality_timeseries[modality_name][channel]
                            )
                            # mask = modality_timeseries[modality_name][0] > mod_threshold
                            mask = vsample_mask_per_mod > 0
                            mod_outputs_masks[mod_comb].append(mask)
                            mod_parameters = None
                    mod_n += 1
    return experiment, mod_outputs, mod_params, pixelsizes, mod_outputs_masks


def generate_global_reference_sample(
    experiment: ExperimentParametrisation = None,
    structure=None,
    probe=None,
    probe_parameters=None,
    virtual_sample=None,
    structure_is_path=False,
    **kwargs,
):
    """
    Generate a global reference virtual sample.

    Parameters
    ----------
    experiment : ExperimentParametrisation, optional
        Experiment object to use. If None, a new one is created.
    structure : str, optional
        Structure ID, or path to a structure file if structure_is_path.
    probe : str, optional
        Probe name. Default "NHS_ester".
    probe_parameters : dict, optional
        Probe parameters. Default: the NHS_ester template. The fluorophore
        is set to AF647 (in this dictionary).
    virtual_sample : dict, optional
        Only recorded in the returned parameters.
    structure_is_path : bool, optional
        If True, structure is a path to a structure file. Default False.
    **kwargs
        Passed to both ExperimentParametrisation.add_probe and
        set_virtualsample_params.

    Returns
    -------
    reference_vsample : dict
        The generated reference virtual sample.
    reference_parameters : list
        [structure, probe, probe parameters, virtual_sample].
    """
    # empty lists, but fill up with default
    pck_dir = os.path.dirname(os.path.abspath(vlab4mic.__file__))
    local_dir = os.path.join(pck_dir, "configs")
    default_reference_probe = "NHS_ester"
    default_reference_fluorophore = "AF647"
    if experiment is None:
        experiment = ExperimentParametrisation()
        experiment.clear_experiment()
    if probe is None:
        probe = default_reference_probe
    if probe_parameters is None:
        probe_filepath = os.path.join(
            local_dir, "probes", default_reference_probe + ".yaml"
        )
        probe_parameters = load_yaml(probe_filepath)
        probe_parameters["fluorophore_id"] = default_reference_fluorophore
    else:
        probe_parameters["fluorophore_id"] = default_reference_fluorophore
    if structure_is_path:
        experiment.select_structure(
            structure_path=structure, structure_id="global_reference"
        )
    else:
        experiment.structure_id = structure
        experiment._build_structure()
    experiment.add_probe(probe_template=probe, **probe_parameters, **kwargs)
    # experiment.structure_label = probe
    # experiment.probe_parameters[probe] = probe_parameters
    experiment._build_particle(keep=True)
    experiment.set_virtualsample_params(**kwargs)
    # combination += str(vsample_n)
    probe_parameters = experiment.probe_parameters[probe]
    refernece_parameters = [structure, probe, probe_parameters, virtual_sample]
    reference_vsample = experiment._build_coordinate_field(
        keep=False, use_self_particle=True
    )
    return reference_vsample, refernece_parameters


def generate_global_reference_modality(
    experiment: ExperimentParametrisation = None,
    reference_vsample=None,
    reference_vsample_params=None,
    modality=None,
    modality_acquisition=None,
    mod_threshold=None,
):
    """
    Generate a global reference image for a given virtual sample and modality.

    Parameters
    ----------
    experiment : ExperimentParametrisation, optional
        Experiment object to use. If None, a new one is created.
    reference_vsample : dict, optional
        Reference virtual sample.
    reference_vsample_params : dict, optional
        Parameters for the reference virtual sample.
    modality : str, optional
        Modality name. Default "Reference".
    modality_acquisition : dict, optional
        Acquisition parameters for the modality.
    mod_threshold : optional
        Not used.

    Returns
    -------
    reference_output : numpy.ndarray
        The simulated reference image (channel "ch0").
    reference_parameters : dict
        "Vector": [reference_vsample_params, modality,
        modality_acquisition]; "ref_pixelsize": pixel size of the image.
    reference_output_mask : numpy.ndarray
        Mask of the virtual sample for the "Reference" modality.
    """
    if experiment is None:
        experiment = ExperimentParametrisation()
        experiment.clear_experiment()
    if modality is None:
        modality = "Reference"
        # modality_acquisition = None
    if modality_acquisition is None:
        experiment.add_modality(modality)

        # experiment.selected_mods[modality] = (
        #    configuration_format.format_modality_acquisition_params()
        # )
    else:
        experiment.add_modality(modality)
        experiment.set_modality_acq(modality, **modality_acquisition)
        # experiment.selected_mods[modality] = modality_acquisition
    experiment._build_imager(use_local_field=False)
    print(experiment.generators_status)
    experiment.imager.import_field(**reference_vsample)
    reference_parameters = dict()
    reference_parameters["Vector"] = [
        reference_vsample_params,
        modality,
        modality_acquisition,
    ]
    reference_output, reference_output_noiseless = experiment.run_simulation(
        name="", save=False
    )
    imager_scale = experiment.imager.roi_params["scale"]
    scalefactor = np.ceil(
        imager_scale / 1e-9
    )  # resulting pixel size in nanometers
    reference_parameters["ref_pixelsize"] = (
        experiment.imager.modalities[modality]["detector"]["pixelsize"]
        * scalefactor
    )
    # if mod_threshold is None:
    #    mod_threshold = 1
    reference_output_mask = experiment.imager.generate_modality_mask(
        modality="Reference"
    )
    return (
        reference_output[modality]["ch0"],
        reference_parameters,
        reference_output_mask,
    )


def analyse_sweep_single_reference(
    img_outputs,
    img_outputs_masks,
    img_params,
    reference_image,
    reference_image_mask,
    reference_params,
    zoom_in=0,
    metrics: dict = None,
    # custom_metrics = None,
    **kwargs,
):
    """
    Analyse a sweep of images against a single reference image using specified metrics.

    Each metric is called, for the first frame of every simulated image,
    with the keyword arguments reference_image,
    reference_image_pixelsize_nm, reference_image_mask, simulated_image,
    simulated_image_pixelsize_nm and simulated_image_mask.

    Parameters
    ----------
    img_outputs : dict
        Simulated images, as returned by sweep_modalities_updatemod.
    img_outputs_masks : dict
        Masks of the simulated images, as returned by
        sweep_modalities_updatemod.
    img_params : dict
        Parameters of each combination, as returned by
        sweep_modalities_updatemod.
    reference_image : numpy.ndarray or None
        Reference image.
    reference_image_mask : numpy.ndarray or None
        Mask of the reference image.
    reference_params : dict or None
        Parameters of the reference image (its "ref_pixelsize" is used).
    zoom_in : float, optional
        Not used. Defaults to 0.
    metrics : dict
        {metric name: function}.
    **kwargs
        Not used.

    Returns
    -------
    measurement_vectors : list
        One list per image: [combination ID, replica number, metric
        values...].
    inputs : dict
        {combination ID: {}} (images are not stored).
    metrics_names_list : list
        Empty list (metric names are the keys of metrics).
    """
    measurement_vectors = []
    # no reference parameters when analysing without a reference image
    if reference_params is None:
        ref_pixelsize = None
    else:
        ref_pixelsize = reference_params["ref_pixelsize"]
    inputs = dict()
    for params_id in img_params.keys():
        inputs[params_id] = dict()
        rep_number = 0
        mod_name = img_params[params_id][5]  # 5th item corresponds to Modality
        modality_pixelsize = img_params[params_id][6]["pixelsize"]
        for img_r, img_mask in zip(
            img_outputs[params_id], img_outputs_masks[params_id]
        ):
            im1 = img_r[0]
            # im1_mask = img_mask
            # im_ref = reference_image
            similarity_vector = []
            metrics_names_list = []
            for metric_name, metric in metrics.items():
                # metrics_names_list.append(metric_name)
                similarity_vector.append(
                    metric(
                        reference_image=reference_image,
                        reference_image_pixelsize_nm=ref_pixelsize,
                        reference_image_mask=reference_image_mask,
                        simulated_image=im1,
                        simulated_image_pixelsize_nm=modality_pixelsize,
                        simulated_image_mask=img_mask,
                    )
                )
                # rep_measurement, ref_used, qry_used, masks_used = metrics.img_compare(
                #    ref = im_ref,
                #    ref_mask=reference_image_mask,
                #    query=im1,
                #    query_mask=im1_mask,
                #    modality_pixelsize=modality_pixelsize,
                #    ref_pixelsize=reference_params["ref_pixelsize"],
                #    force_match=True,
                #    zoom_in=zoom_in,
                #    metrics = metrics
                # )
            # each image as its ID, a replica number and the metrics associated to it
            replicaID_repN_metrics = list([params_id, rep_number]) + list(
                [*similarity_vector]
            )
            measurement_vectors.append(replicaID_repN_metrics)
            # for methods that require image resizing
            # inputs[params_id][rep_number] = [qry_used, im1, ref_used, masks_used]
            rep_number += 1
    return measurement_vectors, inputs, metrics_names_list


def measurements_dataframe(
    measurement_vectors,
    probe_parameters=None,
    p_structural_integrity=None,
    mod_names=None,
    sample_params=None,
    mod_params=None,
    mod_acq=None,
    metric_names=None,
):
    """
    Create a pandas DataFrame from measurement vectors and parameter dictionaries.

    Parameters
    ----------
    measurement_vectors : list
        List of measurement results.
    probe_parameters : dict, optional
        Dictionary of probe parameter sets.
    p_structural_integrity : dict, optional
        Dictionary of structural integrity parameter sets.
    mod_names : list, optional
        List of modality names.
    sample_params : dict, optional
        Dictionary of sample parameter sets.
    mod_params : dict, optional
        Dictionary of modality parameter sets.
    mod_acq : dict, optional
        Dictionary of modality acquisition parameter sets.
    metric_names : list
        Metric names, in the order of the values in measurement_vectors.

    Returns
    -------
    data_frame : pandas.DataFrame
        Columns Combination_id, probe_n, probe_param_n,
        structural_integrity_n, vsample, modality, modality_parameters,
        modality_acqusition (indices from the combination ID) and Replica.
    df_combined : pandas.DataFrame
        data_frame with one column per metric, per swept parameter and
        modality_name.
    """
    measurement_array = np.array(measurement_vectors)
    nrows = len(measurement_array[:, 1])
    ids = [i.split("_") for i in measurement_array[:, 0]]
    ids_array = np.array(ids)
    data_frame = pd.DataFrame(
        data={
            "Combination_id": measurement_array[:, 0],
            "probe_n": ids_array[:, 0],
            "probe_param_n": ids_array[:, 1],
            "structural_integrity_n": ids_array[:, 2],
            "vsample": ids_array[:, 3],
            "modality": ids_array[:, 4],
            "modality_parameters": ids_array[:, 5],
            "modality_acqusition": ids_array[:, 6],
            "Replica": measurement_array[:, 1],
        }
    )
    df_combined = data_frame
    #
    nmetrics = len(metric_names)
    metrics_dictionary = dict()
    for metric_number in range(nmetrics):
        # first two indices are ID and replica number, then one value per metric
        metricvector = measurement_array[:, 2 + metric_number]
        metrics_dictionary[metric_names[metric_number]] = np.array(
            metricvector, dtype=np.float64
        )
    metrics_df = pd.DataFrame(metrics_dictionary)
    df_combined = df_combined.join(metrics_df)
    if probe_parameters:
        probe_param_names = probe_parameters[0].keys()
        tmp_df1 = dict()
        for column_name in probe_param_names:
            tmp_df1[column_name] = []
        for i in range(nrows):
            probe_par_comb_id = int(data_frame.iloc[i]["probe_param_n"])
            for column_name in probe_param_names:
                tmp_df1[column_name].append(
                    probe_parameters[probe_par_comb_id][column_name]
                )
        tmp1 = pd.DataFrame(tmp_df1)
        df_combined = df_combined.join(tmp1)
    if p_structural_integrity:
        structural_integrity_param_names = p_structural_integrity[0].keys()
        tmp_df2 = dict()
        for column_name in structural_integrity_param_names:
            tmp_df2[column_name] = []
        for i in range(nrows):
            structural_integrity_par_comb_id = int(
                data_frame.iloc[i]["structural_integrity_n"]
            )
            for column_name in structural_integrity_param_names:
                tmp_df2[column_name].append(
                    p_structural_integrity[structural_integrity_par_comb_id][
                        column_name
                    ]
                )
        tmp2 = pd.DataFrame(tmp_df2)
        df_combined = df_combined.join(tmp2)
    if sample_params:
        sample_param_names = sample_params[0].keys()
        tmp_df3 = dict()
        for column_name in sample_param_names:
            tmp_df3[column_name] = []
        for i in range(nrows):
            sample_par_comb_id = int(data_frame.iloc[i]["vsample"])
            for column_name in sample_param_names:
                tmp_df3[column_name].append(
                    sample_params[sample_par_comb_id][column_name]
                )
        tmp3 = pd.DataFrame(tmp_df3)
        df_combined = df_combined.join(tmp3)
    if mod_params:
        param_names = mod_params[0].keys()
        tmp_df4 = dict()
        for column_name in param_names:
            tmp_df4[column_name] = []
        for i in range(nrows):
            acq_par_comb_id = int(data_frame.iloc[i]["modality_parameters"])
            for column_name in param_names:
                tmp_df4[column_name].append(
                    mod_params[acq_par_comb_id][column_name]
                )
        tmp4 = pd.DataFrame(tmp_df4)
        df_combined = df_combined.join(tmp4)
    if mod_acq:
        param_names = mod_acq[0].keys()
        tmp_df5 = dict()
        for column_name in param_names:
            tmp_df5[column_name] = []
        for i in range(nrows):
            acq_par_comb_id = int(data_frame.iloc[i]["modality_acqusition"])
            for column_name in param_names:
                tmp_df5[column_name].append(
                    mod_acq[acq_par_comb_id][column_name]
                )
        tmp5 = pd.DataFrame(tmp_df5)
        df_combined = df_combined.join(tmp5)
    if mod_names:
        tmp_df6 = {}
        tmp_df6["modality_name"] = []
        mod_names_id = {}
        for m in range(len(mod_names)):
            mod_names_id[m] = mod_names[m]
        for i in range(nrows):
            acq_par_comb_id = int(data_frame.iloc[i]["modality"])
            tmp_df6["modality_name"].append(mod_names_id[acq_par_comb_id])
        tmp6 = pd.DataFrame(tmp_df6)
        df_combined = df_combined.join(tmp6)

    return data_frame, df_combined


def create_param_combinations(**kwargs):
    """
    Generate all combinations of parameter values.

    Parameters
    ----------
    **kwargs
        Parameter names and their possible values (lists).

    Returns
    -------
    combinations_dict : dict or None
        Dictionary mapping combination index to parameter dictionary
        (Cartesian product of the values), or None without parameters.
    """
    if kwargs:
        # Generate all combinations using itertools.product
        combinations = list(itertools.product(*kwargs.values()))
        # Create a new dictionary with unique integers as keys
        # Each value in the dictionary will be another dictionary where the keys are the parameter names
        combinations_dict = {
            i: {key: value for key, value in zip(kwargs.keys(), combination)}
            for i, combination in enumerate(combinations)
        }
        return combinations_dict


def pivot_dataframes_byCategory(
    dataframe,
    category_name,
    param1,
    param2,
    metric_name,
    pre_filter_dt=False,
    filter_dictionary: dict = None,
    **kwargs,
):
    """
    Pivot a DataFrame by category and two parameters, summarising a metric.

    Parameters
    ----------
    dataframe : pandas.DataFrame
        DataFrame to pivot.
    category_name : str
        Name of the category column.
    param1 : str
        First parameter for pivot index.
    param2 : str
        Second parameter for pivot columns.
    metric_name : str
        Name of the metric to summarise.
    pre_filter_dt : bool, optional
        Keep only the rows matching filter_dictionary first. Default False.
    filter_dictionary : dict, optional
        {column: value} used when pre_filter_dt is True.
    **kwargs
        Not used.

    Returns
    -------
    df_categories : dict
        {category: [mean pivot, standard deviation pivot]}, rounded to 4
        decimals.
    titles : dict
        Dictionary with category, param1, and param2 names.
    """
    df_categories = dict()
    dataframe_copy = copy.deepcopy(dataframe)
    if pre_filter_dt and filter_dictionary is not None:
        for parameter_name, parameter_value in filter_dictionary.items():
            dataframe_copy = dataframe_copy[
                dataframe_copy[parameter_name] == parameter_value
            ]
        # print(dataframe_copy)
    for category, group in dataframe_copy.groupby(category_name):
        summarised_group = None
        summarised_group = (
            group.groupby([param1, param2])
            .agg(
                Mean_Value=(metric_name, "mean"),
                Std_Dev=(metric_name, "std"),
                Replicas_Count=("Replica", "count"),
            )
            .reset_index()
        )
        # get mean and std across parameter combinations of axes_param_names
        condition_mean_pivot = summarised_group.pivot(
            index=param1, columns=param2, values="Mean_Value"
        ).round(4)
        condition_sd_pivot = summarised_group.pivot(
            index=param1, columns=param2, values="Std_Dev"
        ).round(4)
        df_categories[str(category)] = [
            condition_mean_pivot,
            condition_sd_pivot,
        ]
    titles = dict(category=category_name, param1=param1, param2=param2)
    return df_categories, titles


def probe_parameters_sweep(
    probe_target_type: list[str] = None,
    probe_target_value: list[str] = None,
    probe_distance_to_epitope: float = None,
    probe_model: list[str] = None,
    probe_fluorophore: str = None,
    probe_paratope: str = None,
    probe_conjugation_target_info=None,
    probe_DoL: list[float] = None,
    probe_secondary_epitope=None,
    probe_wobbling=None,
    labelling_efficiency: list[float] = None,
):
    """
    Generate combinations of probe parameters for a sweep.

    Only list values are used. A list of one value, or of strings or
    booleans, is used as given; any other list is read as
    [start, stop, number of values] (numpy.linspace).

    Parameters
    ----------
    probe_target_type : list of str, optional
    probe_target_value : list of str, optional
    probe_distance_to_epitope : float, optional
    probe_model : list of str, optional
    probe_fluorophore : str, optional
    probe_paratope : str, optional
    probe_conjugation_target_info : any, optional
    probe_DoL : list of float, optional
    probe_secondary_epitope : any, optional
    probe_wobbling : any, optional
    labelling_efficiency : list of float, optional

    Returns
    -------
    probe_parameters : dict or None
        Dictionary of parameter combinations, or None if no parameters.
    """
    local_params = locals()
    probe_parameters_vectors = {}
    for par, value in local_params.items():
        if value is not None and type(value) is list:
            if len(value) == 1:
                probe_parameters_vectors[par] = value
            else:
                if isinstance(value[0], (str, bool)):
                    probe_parameters_vectors[par] = value
                else:
                    sequence = np.linspace(value[0], value[1], value[2])
                    probe_parameters_vectors[par] = sequence
    probe_parameters = None
    if bool(probe_parameters_vectors):
        probe_parameters = create_param_combinations(
            **probe_parameters_vectors
        )
    return probe_parameters


def virtual_sample_parameters_sweep(
    virtual_sample_template: str = None,
    sample_dimensions: list[float] = None,
    number_of_particles: int = None,
    particle_positions: list[np.array] = None,
    random_orientations=False,
    random_placing=False,
):
    """
    Generate combinations of virtual sample parameters for a sweep.

    Only list values are used. A list of one value, or of strings or
    booleans, is used as given; any other list is read as
    [start, stop, number of values] (numpy.linspace).

    Parameters
    ----------
    virtual_sample_template : str, optional
    sample_dimensions : list of float, optional
    number_of_particles : int, optional
    particle_positions : list of numpy.array, optional
    random_orientations : bool, optional
    random_placing : bool, optional

    Returns
    -------
    field_parameters : dict or None
        Dictionary of parameter combinations, or None if no parameters.
    """
    local_params = locals()
    field_parameters_vectors = {}
    for par, value in local_params.items():
        if value is not None and type(value) is list:
            if len(value) == 1:
                field_parameters_vectors[par] = value
            else:
                if isinstance(value[0], (str, bool)):
                    field_parameters_vectors[par] = value
                else:
                    sequence = np.linspace(value[0], value[1], value[2])
                    field_parameters_vectors[par] = sequence
    field_parameters = None
    if bool(field_parameters_vectors):
        field_parameters = create_param_combinations(
            **field_parameters_vectors
        )
    return field_parameters


def structural_integrity_parameters_sweep(
    structural_integrity_small_cluster: float = None,
    structural_integrity_large_cluster: float = None,
    structural_integrity: float = None,
):
    """
    Generate combinations of structural integrity parameters for a sweep.

    Only list values are used. A list of one value, or of strings or
    booleans, is used as given; any other list is read as
    [start, stop, number of values] (numpy.linspace).

    Parameters
    ----------
    structural_integrity_small_cluster : float, optional
    structural_integrity_large_cluster : float, optional
    structural_integrity : float, optional

    Returns
    -------
    structural_integrity_parameters : dict or None
        Dictionary of parameter combinations, or None if no parameters.
    """
    local_params = locals()
    structural_integrity_parameters_vectors = {}
    for par, value in local_params.items():
        if value is not None and type(value) is list:
            if len(value) == 1:
                structural_integrity_parameters_vectors[par] = value
            else:
                if isinstance(value[0], (str, bool)):
                    structural_integrity_parameters_vectors[par] = value
                else:
                    sequence = np.linspace(value[0], value[1], value[2])
                    structural_integrity_parameters_vectors[par] = sequence
    structural_integrity_parameters = None
    if bool(structural_integrity_parameters_vectors):
        structural_integrity_parameters = create_param_combinations(
            **structural_integrity_parameters_vectors
        )
    return structural_integrity_parameters


def modality_parameters_sweep(
    # modality_name: str = None,
    pixelsize_nm: float = None,
    lateral_resolution_nm: float = None,
    axial_resolution_nm: float = None,
    psf_voxel_nm: int = None,
):
    """
    Generate combinations of modality parameters for a sweep.

    Only list values are used. A list of one value, or of strings or
    booleans, is used as given; any other list is read as
    [start, stop, number of values] (numpy.linspace).

    Parameters
    ----------
    pixelsize_nm : float, optional
    lateral_resolution_nm : float, optional
    axial_resolution_nm : float, optional
    psf_voxel_nm : int, optional

    Returns
    -------
    modality_parameters : dict or None
        Dictionary of parameter combinations, or None if no parameters.
    """
    local_params = locals()
    modality_parameters_vectors = {}
    for par, value in local_params.items():
        if value is not None and type(value) is list:
            if len(value) == 1:
                modality_parameters_vectors[par] = value
            else:
                if isinstance(value[0], (str, bool)):
                    modality_parameters_vectors[par] = value
                else:
                    sequence = np.linspace(value[0], value[1], value[2])
                    modality_parameters_vectors[par] = sequence
    modality_parameters = None
    if bool(modality_parameters_vectors):
        modality_parameters = create_param_combinations(
            **modality_parameters_vectors
        )
    return modality_parameters


def acquisition_parameters_sweep(
    exp_time: list = None,
    noise: list = None,
    nframes: list = None,
    channels: list = None,
):
    """
    Generate combinations of acquisition parameters for a sweep.

    Only list values are used. A list of one value, or of strings or
    booleans, is used as given; any other list is read as
    [start, stop, number of values] (numpy.linspace).

    Parameters
    ----------
    exp_time : list of float, optional
        Exposure times per frame, in seconds (pixel dwell times for
        scanning modalities).
    noise : list of bool, optional
        Whether to add detector noise.
    nframes : list of int, optional
        Numbers of frames.
    channels : list of list of str, optional
        Channels to image.

    Returns
    -------
    acq_parameters : dict or None
        Dictionary of parameter combinations, or None if no parameters.
    """
    local_params = locals()
    acq_parameters_vectors = {}
    for par, value in local_params.items():
        if value is not None and type(value) is list:
            if len(value) == 1:
                acq_parameters_vectors[par] = value
            else:
                if isinstance(value[0], (str, bool)):
                    acq_parameters_vectors[par] = value
                else:
                    sequence = np.linspace(value[0], value[1], value[2])
                    acq_parameters_vectors[par] = sequence
    acq_parameters = None
    if bool(acq_parameters_vectors):
        acq_parameters = create_param_combinations(**acq_parameters_vectors)
    return acq_parameters
