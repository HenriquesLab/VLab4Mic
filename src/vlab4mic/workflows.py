"""Workflow functions that build a simulation step by step.

Load a structure, label it to make a particle, place copies of the particle
in a field (with an optional random seed per field), create the imager for
the chosen modalities and generate the images.
"""

from .generate.molecular_structure import build_structure_cif
from .utils.io.yaml_functions import load_yaml
from .generate.molecular_structure import MolecularReplicates
from .generate import labelled_instance as labinstance
from .generate.labels import construct_label
from .generate.coordinates_field import create_min_field
from .generate.imaging import Imager
from .utils.data_format.configuration_format import (
    compile_modality_parameters,
    format_modality_acquisition_params,
)
from .download import verify_structure
import os
import copy
import itertools
import matplotlib.pyplot as plt
from IPython.utils import io
from tqdm import tqdm
import numpy as np
from scipy.spatial.distance import pdist
from .utils.transform.datatype import truncate
from .utils.data_format.structural_format import label_builder_format
from pathlib import Path

def load_structure(structure_id: str = None, config_dir=None, structure_path=None, structure_format="CIF"):
    """
    Build a structure object from a PDB/CIF ID or a local file, with its configuration.

    If structure_path is given, the structure is read from that file and a
    minimal configuration is returned. Otherwise the structure configuration
    file ``<config_dir>/structures/<structure_id>.yaml`` is loaded (or
    ``_template_.yaml`` if it does not exist) and the CIF file is downloaded
    to the default structure directory if not already there.

    Parameters
    ----------
    structure_id : str, optional
        4-letter ID of structure.
    config_dir : str, optional
        Path of the configuration directory. Required: if None, nothing is
        loaded and None is returned.
    structure_path : str, optional
        Path of a local structure file. If given, the configuration files
        and download are skipped.
    structure_format : str, optional
        Format of the local file in structure_path. Default is "CIF".

    Returns
    -------
    structure : MolecularReplicates
        The loaded structure object.
    structure_params : dict
        Structure parameters loaded from configuration. "labels" is set to
        ["<None>"] if the configuration defines no labels.
    """
    if config_dir is not None:
        if structure_path is not None:
            print("Loading structure from local file")
            structure = build_structure_cif(
                cif_file=structure_path, struct_title="", cif_id=structure_id, format_type=structure_format
            )
            structure_params = dict(
                model = {"ID": structure_id, "format": structure_format, "title": "", "database": ""},
            )
            print("Structure Loaded!")
            return structure, structure_params
        else:
            print("Loading structure.")
            structure_dir = os.path.join(config_dir, "structures")
            config_file = structure_id + ".yaml"
            structure_configuration = os.path.join(structure_dir, config_file)
            structure_configuration_check = Path(structure_configuration)
            if structure_configuration_check.exists():
                structure_params = load_yaml(structure_configuration)
            else:
                template = os.path.join(structure_dir, "_template_.yaml")
                structure_params = load_yaml(template)
            # get CIF path
            cif_file = verify_structure(structure_id)
            # build structure
            title = ""
            if "title" in structure_params["model"]:
                title = structure_params["model"]["title"]
            structure = build_structure_cif(
                cif_file=cif_file,
                struct_title=title,
                cif_id=structure_id,
            )
            print("Structure Loaded!")
            if "labels" not in structure_params.keys():
                print("Structure has no predefined labels")
                structure_params["labels"] = list(["<None>"])
            return structure, structure_params
    else:
        print("No configuration directory exists")


def probe_model(
    model, binding, conjugation_sites, config_dir, probe_name="probe", **kwargs
):
    """
    Load the atomic model of a probe and compute its emitter sites, anchor and axis.

    The anchor is the paratope site (mean of the paratope residues), moved
    away from the structure reference point by binding["distance"]["to_target"].

    Parameters
    ----------
    model : dict
        Model information dictionary; model["ID"] is the structure ID.
    binding : dict
        Binding configuration dictionary. binding["paratope"] (sequence of
        the probe that binds the epitope) is required.
    conjugation_sites : dict
        Conjugation site information; conjugation_sites["target"] holds the
        "type" and "value" used to generate the emitter sites.
    config_dir : str
        Path to configuration directory.
    probe_name : str, optional
        Name for the probe (default "probe").
    **kwargs
        Additional keyword arguments passed to gen_Targets, e.g. epitope
        (a dict with "target" type and value, used to generate an epitope
        site on the probe itself).

    Raises
    ------
    ValueError
        If binding["paratope"] is empty.

    Returns
    -------
    structural_model : MolecularReplicates
        The structure with generated targets.
    target_sites : numpy.ndarray
        Coordinates of target sites.
    anchor_point : numpy.ndarray
        Anchor point for the probe.
    direction_point : numpy.ndarray
        Direction point for the probe.
    probe_epitope : dict
        Dictionary with keys "coordinates" (mean epitope site, or None if no
        epitope was generated) and "normals" (always None).
    """
    anchor_point = None
    probe_epitope = dict(coordinates=None, normals=None)
    structural_model, structure_model_prams = load_structure(model["ID"], config_dir)
    # generate conjugation sites
    # print(conjugation_sites["target"]["value"])
    structural_model.gen_Targets(
        target_name=probe_name,
        target_type=conjugation_sites["target"]["type"],
        target_value=conjugation_sites["target"]["value"],
        **kwargs,
    )
    target_sites = structural_model.label_targets[probe_name]["coordinates"]
    # calculate axis for antibody by getting center of mass and paratope sequence
    if not binding["paratope"]:
        raise ValueError(
            f"Probe model {model['ID']} needs binding.paratope (a sequence of "
            "the probe that binds the epitope) to define its anchor and axis."
        )
    if binding["paratope"]:
        structural_model.gen_Targets(
            target_name="paratope",
            target_type="Sequence",
            target_value=binding["paratope"],
            **kwargs,
        )
        paratopes = structural_model.label_targets["paratope"]["coordinates"]
        if paratopes.shape[0] > 1:
            print("more than one paratope sites recovered. Calculating average")
            paratope_site = np.mean(
                structural_model.label_targets["paratope"]["coordinates"], axis=0
            )
        else:
            paratope_site = structural_model.label_targets["paratope"]["coordinates"]
    direction_point = structural_model.assembly_refpt
    # extend the anchor from paratope
    diff = np.array([0, 0, 0])
    if binding["distance"]["to_target"] is not None and binding["paratope"]:
        difference = paratope_site - direction_point
        unit_vector = difference / np.linalg.norm(difference)
        diff = unit_vector * binding["distance"]["to_target"]
    else:
        binding["distance"]["to_target"] = 0
    print(f"dif:{diff}")
    anchor_point = paratope_site + diff
    # generate a site for binding
    if "epitope" in kwargs.keys():
        print("generating epitope")
        try:
            #print(kwargs["epitope"])
            structural_model.gen_Targets(
                target_name="epitope",
                target_type=kwargs["epitope"]["target"]["type"],
                target_value=kwargs["epitope"]["target"]["value"],
                **kwargs,
            )
            epitope_sites = structural_model.label_targets["epitope"]["coordinates"]
            if epitope_sites.shape[0] > 1:
                print("more than one paratope sites recovered. Calculating average")
                epitope_sites = np.mean(
                    structural_model.label_targets["epitope"]["coordinates"], axis=0
                )
            probe_epitope["coordinates"] = epitope_sites
            print(f"epitope site: {probe_epitope}")
        except:
            print("No epitope generated")
            print(kwargs["epitope"])

    # print(structural_model.label_targets)
    

    return structural_model, target_sites, np.squeeze(anchor_point, axis=None), np.squeeze(direction_point, axis=None), probe_epitope


def particle_from_structure(
    structure: MolecularReplicates, labels=list, config_dir=None
):
    """
    Create a labelled particle from a structure and label definitions.

    Each label is built and added to the structure. Probes with an atomic
    model get their emitters, axis and atoms from probe_model. A
    between_targets distance of "estimate" is replaced by the probe size
    from estimate_probe_size.

    Parameters
    ----------
    structure : MolecularReplicates
        Object representing the parsed CIF structure.
    labels : list of dict
        Label configuration dictionaries, as accepted by construct_label.
    config_dir : str, optional
        Path to configuration directory. Required: if None, nothing is
        built and None is returned.

    Returns
    -------
    particle : LabelledInstance
        The created labelled particle.
    label_params_list : list of dict
        List of label parameter dictionaries.
    """
    if config_dir is not None:
        label_params_list = []
        label_config_dir = os.path.join(config_dir, "probes")
        for label in labels:
            #label_name = label["label_id"] + ".yaml"
            #label_config_path = os.path.join(label_config_dir, label_name)
            label_object, label_params = construct_label(
                label_config_dictionary=label
            )
            # get model for antibody and add to label params
            if label_object.model:
                print("Generating conjugation sites")
                (
                    probe,
                    probe_emitter_sites,
                    anchor_point,
                    direction_point,
                    probe_epitope,
                ) = probe_model(
                    model=label_object.model,
                    binding=label_object.binding,
                    conjugation_sites=label_object.conjugation,
                    epitope=label_object.epitope,
                    config_dir=config_dir,
                )
                if anchor_point.shape == (3,):
                    print("setting new axis")
                    print(anchor_point, direction_point)
                    direction_vector = direction_point - anchor_point
                    label_object.set_axis(pivot=anchor_point, direction=direction_vector)
                    print(f'label object axis: {label_object.params["axis"]}')
                if (
                    probe_epitope["coordinates"] is not None
                    and label_params["as_linker"]
                ):
                    # as_linker is True when this probe has a secondary linker
                    print("Generating linker from epitope site")
                    label_object.set_emitters(probe_epitope["coordinates"])
                else:
                    print(probe_epitope["coordinates"], label_params["as_linker"])
                    print("Setting emitters from probe conjugation sites")
                    label_object.set_emitters(probe_emitter_sites)
                label_params["coordinates"] = label_object.gen_labeling_entity()
                label_params["structural_atoms"] = copy.deepcopy(probe.assembly_atoms)
                print(label_params["coordinates"])
            
            structure.add_label(label_object)
            if label_params["binding"]["distance"]["to_target"] is not None:
                print("Label is indirect label")
                structure.assign_normals2targets()  # default is with scaling
            else:
                print("Label is direct")
            if label_params["binding"]["distance"]["between_targets"] == "estimate":
                label_params["binding"]["distance"]["between_targets"] = (
                    estimate_probe_size(label_params)
                )
            label_params_list.append(label_params)
        inst_builder = structure.create_instance_builder()
        particle = labinstance.create_particle(
            source_builder=inst_builder, label_params_list=label_params_list
        )
        return particle, label_params_list


def estimate_probe_size(label_params):
    """
    Largest dimension of a probe, used as its steric exclusion distance.

    The steric model treats each probe as a sphere of its largest
    dimension: a probe is not placed on an epitope closer than this
    distance to an epitope that already carries a probe.

    Parameters
    ----------
    label_params : dict
        Label parameters. If "structural_atoms" holds the atoms of the
        probe model, the largest distance between any two atoms is used.
        Otherwise (probes without an atomic model) the largest distance
        between the points of the labelling entity (anchor, axis point and
        emitters) is used.

    Returns
    -------
    float
        Largest dimension, in the units of the probe coordinates (Å).
    """
    atoms = label_params.get("structural_atoms")
    if isinstance(atoms, dict):
        atoms = atoms.get("coordinates")
    if atoms is not None and len(atoms) > 3:
        points = np.asarray(atoms, dtype=float)
        try:
            from scipy.spatial import ConvexHull

            points = points[ConvexHull(points).vertices]
        except Exception:
            pass
    else:
        points = np.asarray(label_params["coordinates"], dtype=float)
    if len(points) < 2:
        return 0.0
    return float(np.max(pdist(points)))


def field_from_particle(
    particle: labinstance.LabeledInstance, field_config: str = None, random_seed=None, **kwargs
):
    """
    Create a particle field from an input particle object.

    A minimal field is initialised with create_min_field; by default it
    holds a single particle. Copies of the particle are then placed in the
    field and the static field is built.

    Parameters
    ----------
    particle : LabeledInstance
        Particle object to place in the field.
    field_config : dict, optional
        Field parameters passed as keyword arguments to create_min_field.
    random_seed : int, optional
        Seed for the random placement, orientation and rotation of the
        particles in this field. Default is None (not seeded).
    **kwargs
        Additional keyword arguments passed to create_min_field.

    Returns
    -------
    exported_field : dict
        Exported field dictionary.
    coordinates_field : CoordinatesField
        The coordinates field object.
    """
    if field_config is not None:
        print("Creating field from parameter files")
        # coordinates_field.init_from_file(field_config)
        ## if not file, use as dictionary
        coordinates_field = create_min_field(**field_config, random_seed=random_seed, **kwargs)
        # coordinates_field.init_from_file(field_config)
    else:
        coordinates_field = create_min_field(**kwargs, random_seed=random_seed,)
    coordinates_field.create_molecules_from_InstanceObject(particle, random_seed=random_seed)
    coordinates_field.construct_static_field()
    return coordinates_field.export_field(), coordinates_field


def create_imaging_system(
    exported_field=None, modalities_id_list: list = None, config_dir=None, mod_params=dict(), fluorophore_parameters=None, **kwargs
):
    """
    Create an imaging system object.

    Imports the field into a new Imager, sets the parameters of each
    fluorophore in the field and adds each modality in modalities_id_list,
    from mod_params if given there, otherwise from its configuration file.

    Parameters
    ----------
    exported_field : dict, optional
        Output dictionary from the export_field method of the coordinate field.
        If None, a minimal field is used.
    modalities_id_list : list of str
        List of modality IDs. The IDs must match the name of their configuration file.
    config_dir : str, optional
        Path to configuration directory. Required: if None, nothing is
        created and None is returned.
    mod_params : dict, optional
        Precompiled modality parameters, keyed by modality ID.
    fluorophore_parameters : dict
        Fluorophore parameters keyed by fluorophore ID, with "emission"
        (photon_yield, type, optional photobleaching_rate) and
        "blinking_rates". Required for every fluorophore in the field.
    **kwargs
        Unused.

    Returns
    -------
    image_generator : Imager
        Instance of Imaging class initialised with the input modalities.
    modality_parameters : list of dict
        List of modality parameter dictionaries.
    """
    if config_dir is not None:
        if exported_field is None:
            # minimal field
            coordinates_field = create_min_field()
            exported_field = coordinates_field.export_field()
            image_generator = Imager()
            image_generator.import_field(**exported_field)
        else:
            image_generator = Imager()
            image_generator.import_field(**exported_field)
        fluo_emission = dict()
        for fluo in exported_field["field_emitters"].keys():
            #fluo_dir = os.path.join(config_dir, "fluorophores", fluo)
            #fluopath = fluo_dir + ".yaml"
            # image_generator.set_fluorophores_from_file(fluopath)
            #try:
            #    fluo_params = load_yaml(fluopath)
            #except:
            fluo_params = fluorophore_parameters[fluo]
            image_generator.set_fluorophores_params(
                identifier=fluo,
                photon_yield=fluo_params["emission"]["photon_yield"],
                emission=fluo_params["emission"]["type"],
                blinking_rates=fluo_params["blinking_rates"],
                photobleaching_rate=fluo_params["emission"].get("photobleaching_rate", 0),
            )
            fluo_emission[fluo] = fluo_params["emission"]["type"]
        modality_parameters = []
        for mod in modalities_id_list:
            if mod in mod_params.keys():
                image_generator.set_imaging_modality(**mod_params[mod])
                modality_parameters.append(mod_params[mod])
            else:
                modality, _mod_config = compile_modality_parameters(
                    mod, config_dir, fluo_emission
                )
                modality_parameters.append(modality)
                image_generator.set_imaging_modality(**modality)
        return image_generator, modality_parameters
        


# generate the images of several modalities
def generate_multi_imaging_modalities(
    image_generator,
    experiment_name="multi_imaging_modalities",
    savingdir=None,
    acquisition_param: dict = None,
    write=False,
    **kwargs,
):
    """
    Generate imaging outputs for each modality from the image generator.

    Parameters
    ----------
    image_generator : Imager
        Instance of Imaging class.
    experiment_name : str, optional
        Name to add to each output file. Default is "multi_imaging_modalities".
    savingdir : str, optional
        Output directory for saving images.
    acquisition_param : dict, optional
        Acquisition parameters keyed by modality name (see
        format_modality_acquisition_params). A value of None uses the
        defaults. If None, all modalities use the defaults.
    write : bool, optional
        If True, all output images will be written to savingdir.
    **kwargs
        Unused.

    Returns
    -------
    outputs : dict
        Image time series per modality.
    outputs_noiseless : dict
        Noiseless image time series per modality.
    """
    image_generator.set_experiment_name(experiment_name)
    outputs = dict()
    outputs_noiseless = dict()
    if savingdir is not None:
        image_generator.set_writing_directory(os.path.join(savingdir, ""))
    if acquisition_param is None:
        print("No acquisition parameters defined. Using default on all modalities")
        acquisition_param = {mod: None for mod in image_generator.modalities.keys()}
    for mod, acq_param in copy.copy(acquisition_param).items():
        if acq_param is None:
            acq_params = format_modality_acquisition_params()
        else:
            acq_params = format_modality_acquisition_params(**acq_param)
        acq_params["save"] = write
        timeseries, calibration_beads, timeseries_noiseless, calibration_beads_noiseless = image_generator.generate_imaging(
            modality=mod, **acq_params
        )
        outputs[mod] = timeseries
        outputs_noiseless[mod] = timeseries_noiseless
    return outputs, outputs_noiseless
