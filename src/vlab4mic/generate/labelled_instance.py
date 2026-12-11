import copy
import numpy as np
import warnings
import matplotlib.pyplot as plt
import yaml
import math
from scipy.spatial.distance import pdist
from scipy.spatial.transform import Rotation as R
from ..utils.transform.points_transforms import (
    rotate_pts_by_vector,
    transform_displace_set,
    planar_rotation
)
from ..utils.data_format.visualisation import format_coordinates, set_colorplot
from ..utils.visualisation.matplotlib_plots import (
    add_ax_scatter,
    draw1nomral_segment,
    draw_nomral_segments,
)
from ..utils.transform.cif_builder import create_instance_label
from ..utils.transform.structural_integrity import xmersubset_byclustering
from ..utils.data_format.structural_format import builder_format
from ..utils.sample.arrays import sample_array

class LabeledInstance:
    def __init__(self):
        """
        Initialize a LabeledInstance object with default parameters and attributes.
        """
        self.params = {}
        self.params["ref_point"] = None
        self.params["scale"] = 1e-10
        self.source = {}
        self.source["targets"] = None
        # self.source["reference_pt"] = None
        # self.source["scale"] = None
        # self.source["axis"] = None
        self.source["info"] = None
        self.labels = {}
        self.labelnames = list()
        # instance related
        self.emitters = []
        self.axis = dict()
        self.plotting_params = dict()
        self.radial_hindance = None
        self.structural_integrity = False
        self.structural_integrity_params = dict()
        # Contains the subset of epitopes after structural_integrity calculation
        self.structural_integrity_target_normals = None
        self.fluo2labels = []
        self.status = dict(source=False, labels=False)
        # attributes for sequential labelling
        self.sequential_labelling = False
        self.primary = {}
        self.primary["targets"] = {}
        self.primary["reference_pt"] = None
        self.primary["scale"] = None
        self.primary["axis"] = None
        self.primary["info"] = None
        #
        self.secondary = {}

    def set_params(self, **kwargs):
        """
        Set parameters for the LabeledInstance using keyword arguments.

        Parameters
        ----------
        **kwargs
            Parameter names and values to set.
        """
        for key, value in kwargs.items():
            self.params[key] = value

    def _set_radial_hindrance(self, hindrance):
        self.radial_hindance = hindrance

    # methods to define source entity
    def _set_source_targets(self, targets: dict):
        # keys are the label agent used to define such targets
        self.source["targets"] = targets
        # estimate particle size
        hindrance = 0
        for tgt in self.source["targets"].keys():
            epitopes = self._get_source_coords_normals(tgt)["coordinates"]
            ref_and_epitopes = np.vstack(
                [self.get_ref_point().reshape(1, 3), epitopes]
            )
            max_dist = np.max(pdist(ref_and_epitopes))
            if max_dist > hindrance:
                hindrance = max_dist
        self.radial_hindance = hindrance

    def _set_source_reference(self, ref):
        self.source["reference_pt"] = ref

    def _set_source_scale(self, scale):
        self.source["scale"] = scale

    def _set_source_axis(self, axis: dict):
        self.source["axis"] = axis

    def _set_source_info(self, info: str):
        self.source["info"] = info

    def load_source(
        self,
        targets: dict,
        reference_point: np.ndarray,
        scale: float,
        axis=dict(pivot=np.array([0, 0, 0]), direction=np.array([0, 0, 1])),
        info="NA",
        **kwargs,
    ):
        """
        Set the target sites (source) that labels will bind to.

        If scale differs from the instance scale (params["scale"], default
        1e-10 m), coordinates, normals, reference point and axis are
        converted to the instance scale in place (the input arrays are
        modified). The radial hindrance is set to the largest distance
        between the reference point and any target site.

        Parameters
        ----------
        targets : dict
            Per target name, a dict with "coordinates" (Nx3) and "normals"
            (Nx3 or None).
        reference_point : numpy.ndarray
            Reference point shared by all targets.
        scale : float
            Scale of the input coordinates, in metres.
        axis : dict, optional
            Axis definition with 'pivot' and 'direction'. Default is pivot
            [0, 0, 0], direction [0, 0, 1].
        info : str, optional
            Additional information string. Default is "NA".
        **kwargs
            Ignored.
        """
        if scale != self.params["scale"]:
            scaling_factor = scale / self.params["scale"]
            for tgt in targets.keys():
                if targets[tgt]["normals"] is not None:
                    targets[tgt]["normals"] *= scaling_factor
                targets[tgt]["coordinates"] *= scaling_factor
            reference_point *= scaling_factor
            axis["pivot"] *= scaling_factor
            axis["direction"] *= scaling_factor
        self._set_ref_point(reference_point)
        self._set_source_targets(dict(targets))  # making an explicit copy
        # self._set_source_reference(reference_point)
        self._set_source_scale(scale)
        # self._set_source_axis(axis)
        self.axis = copy.copy(axis)
        self._set_source_info(info)
        self.status["source"] = True
        self.axis_reset = copy.copy(axis)

    def _get_source_target_normals(self, target_name):
        if self.source["targets"][target_name]["normals"] is None:
            return None
        else:
            return self.source["targets"][target_name]["normals"]

    def _get_source_coords_normals(self, target_name):
        # output is a dictionary with keys "coordinates" and "normals"
        return self.source["targets"][target_name]

    def _get_source_target_names(self):
        return self.source["targets"].keys()

    def _get_source_target_label(self, target_name):
        if target_name in self.labels.keys():
            return self.labels[target_name]
        else:
            return None

    def _get_source_parameter(self, key):
        return self.source[key]

    def load_label_file(self, label_yaml):
        """
        Load label definitions from a YAML file and add them to the instance.

        Each entry of the file's "labels" list needs "fluorophore",
        "label_name" and "labeling_efficiency", and optionally "coordinates"
        (probe coordinates; without them the label is direct).

        Parameters
        ----------
        label_yaml : str
            Path to the YAML file containing label definitions.
        """
        with open(label_yaml, "r") as f:
            label_params = yaml.safe_load(f)
        targets = dict()
        for lab in label_params["labels"]:
            # print(lab)
            fluorophore = lab["fluorophore"]
            coordinates = None
            if "coordinates" in lab.keys():
                # print(lab["coordinates"])
                coordinates = np.array(lab["coordinates"])
                # print(coordinates, type(coordinates))
            targets[fluorophore] = coordinates
            self.load_label(
                targets=targets,
                label_name=lab["label_name"],
                labelling_efficiency=lab["labeling_efficiency"],
            )

    # methods to specify labels
    def load_label(
        self,
        targets: dict,
        scale: float = 1e-10,
        axis=None,
        label_name="NA",
        labelling_efficiency: float = 1.0,
        minimal_distance: float = 0.0,
        secondary=False,
        info="NA",
        **kwargs,
    ):
        """
        Add a label (probe) to the instance.

        A label with probe coordinates is indirect; without them (None) it
        is direct. For an indirect label the radial hindrance grows by twice
        the largest extent of the probe.

        Parameters
        ----------
        targets : dict
            One entry: fluorophore name as key, and as value the probe
            coordinates (first two rows: pivot and a point on the probe
            axis, then the emitter sites) or None for direct labelling.
        scale : float, optional
            Scale of the label coordinates, in metres. Default is 1e-10.
        axis : dict, optional
            Axis definition for the label. Default is pivot [0, 0, 0],
            direction [0, 0, 1]; None entries are filled with these.
        label_name : str, optional
            Name of the label; must match the target name it labels.
            Default is "NA".
        labelling_efficiency : float, optional
            Probability that a probe binds each epitope. Default is 1.0.
        minimal_distance : float, optional
            Minimum distance between bound epitopes (steric hindrance), in
            the label scale. Default is 0.0 (no hindrance).
        secondary : bool, optional
            If True, the label is a secondary probe that binds the primary
            probes. Default is False.
        info : str, optional
            Not used. Default is "NA".
        **kwargs
            Stored in the label parameters (e.g. binding, conjugation_sites).
        """
        # Set default axis if None is provided or if axis has None values
        if axis is None:
            axis = dict(pivot=[0, 0, 0], direction=[0, 0, 1])
        else:
            # Ensure axis has valid values, not None
            if axis.get("pivot") is None:
                axis["pivot"] = [0, 0, 0]
            if axis.get("direction") is None:
                axis["direction"] = [0, 0, 1]

        # should check if the name is different
        label_name = label_name
        self.labelnames.append(label_name)
        for (
            keys,
            values,
        ) in targets.items():  # assumption: theres only one key and value
            fluorophore = keys
            emitters = values
        if emitters is None:
            label_type = "direct"
        else:
            label_type = "indirect"
            # add minimal distance to radial hindrance
            probe_max_dist = np.max(pdist(emitters))
            new_hindrance = self.radial_hindance + 2 * probe_max_dist
            if new_hindrance > self.radial_hindance:
                self.radial_hindance = new_hindrance
        colour = set_colorplot(self.plotting_params)
        # print(f"colour assigned to label: {colour}")
        plt_params = dict(
            plotsize=20, plotalpha=1, plotmarker="o", plotcolour=colour
        )
        self.plotting_params[label_name] = plt_params
        label_params = dict(
            emitters=emitters,
            scale=scale,
            axis=axis,
            labelling_efficiency=labelling_efficiency,
            minimal_distance=minimal_distance,
            label_type=label_type,
            fluorophore=fluorophore,
        )
        for key, val in kwargs.items():
            label_params[key] = val
        if secondary:
            self.secondary[label_name] = label_params
        else:
            self.labels[label_name] = label_params
            self.status["labels"] = True

    def _get_labels(self):

        return self.labels

    def get_label_names(self):
        """
        Get the list of label names.

        Returns
        -------
        list of str
            Names of all labels in the instance.
        """
        return self.labelnames

    def _get_label_fluorophore(self, label_name):
        return self.labels[label_name]["fluorophore"]

    def _get_label_emitters(self, label_name):
        # by default we consider each label has
        # a single type of fluorophore conjugated to it
        return self.labels[label_name]["emitters"]

    def _get_label_efficiency(self, label_name):
        return self.labels[label_name]["labelling_efficiency"]

    def _get_label_axis(self, label_name):
        return self.labels[label_name]["axis"]

    def _get_label_minimal_dist(self, label_name):
        return self.labels[label_name]["minimal_distance"]

    def _get_label_type(self, label_name):
        return self.labels[label_name]["label_type"]

    def _get_label_plotting_params(self, label_name):
        if label_name in self.plotting_params.keys():
            return self.plotting_params[label_name]
        else:
            default = {
                "plotsize": 1,
                "plotalpha": 1,
                "plotmarker": "o",
                "plotcolour": "k",
            }
            return default

    # methods to change label parameters
    def _change_label_fluorophore(self, label_name, newfluorophore):
        pass

    def _change_label_efficiency(self, label_name, newefficiency):
        self.labels[label_name]["labelling_efficiency"] = newefficiency

    # methods to generate a labelled instance from a target
    def _label_source_target(self, target_name):
        """
        Create one labelling realisation for a target of the source.

        Targets without normals are labelled directly. If structural
        integrity is set, a subset of the target sites is removed first.
        Labelling then follows create_instance_label: a Bernoulli trial
        per epitope with the labelling efficiency, a steric check in random
        order against probes already placed, and, for indirect labels,
        probe tilt and wobble.

        Parameters
        ----------
        target_name : str
            Target name; the label with the same name is used.

        Returns
        -------
        tuple
            (emitter coordinates, probe vectors or None, fluorophore name,
            plotting parameters, target sites kept after structural
            integrity or None, number of bound epitopes).
        """
        # The target name should correspond to the label name
        # print(f"Generating instance for label {target_name}")

        if (
            self._get_source_target_normals(target_name) is None
        ):  # if no normals exist this is true
            target_type = "direct"
            # print(f"Label has no normals defined. Using as direct labelling")
        else:
            target_type = "indirect"
            # print(f"Label has normals defined. Using as indirect labelling")
        target_normals = self._get_source_coords_normals(target_name)
        ###### print(f"target_normals before breaking: {target_normals}")
        label4target = self._get_source_target_label(target_name)
        # at this point we can sample pairs of target_normals to model structural_integrity
        if self.structural_integrity:
            structural_integrity_target_normals = self._model_structural_integrity(target_normals)
            target_normals = copy.copy(structural_integrity_target_normals)
        else:
            structural_integrity_target_normals = None
        ##### print(f"target_normals after breaking: {target_normals}")
        # print(target_normals, label4target)
        labelling_realisation = np.array([])
        plotting_params = self._get_label_plotting_params(target_name)
        fluorophore_name = self._get_label_fluorophore(target_name)
        labelling_realisation_vectors = None
        if target_normals["coordinates"].shape[0] > 0:
            if label4target is not None:
                labelling_realisation, n_epitopes, labelling_realisation_vectors = (
                    create_instance_label(
                        target_normals, target_type, label4target
                    )
                )
                plotting_params = self._get_label_plotting_params(target_name)
                fluorophore_name = self._get_label_fluorophore(target_name)
            else:
                warnings.warn(
                    f'No Label correspond to target "{target_name}". '
                    "Target will no be considered"
                )
            # generate the emitters positions
            # create_instance_label is capable of considering direct and indirect labelling
            # Once created, define the instance
        else:
            n_epitopes = 0
        return (
            labelling_realisation,
            labelling_realisation_vectors,
            fluorophore_name,
            plotting_params,
            structural_integrity_target_normals,
            n_epitopes
        )

    def _generate_instance_constructor(self):
        """
        Label every target and collect the results for add_emitters_n_refpoint.

        Returns
        -------
        dict
            Emitters and probe vectors per target, reference point, scale,
            axis, fluorophore and plotting parameters per target, and
            n_epitopes (bound epitopes of the last target labelled).
        """
        targets_labeled_instance = {}
        targets_labeled_instance_vectors = {}
        label_fluorophore = {}
        plotting_params = {}
        # for each target create the emitters
        for target_name in self._get_source_target_names():
            # print(target_name)
            self.structural_integrity_target_normals = None
            (
                emitters,
                labelling_realisation_vectors,
                fluorophore_name,
                plotting_par,
                structural_integrity_target_normals,
                n_epitopes
            ) = self._label_source_target(target_name)
            if structural_integrity_target_normals is not None:
                self.structural_integrity_target_normals = structural_integrity_target_normals
            # print(f"Emitters for target {target_name}")
            # print(emitters)
            targets_labeled_instance[target_name] = emitters
            targets_labeled_instance_vectors[target_name] = (
                labelling_realisation_vectors
            )
            label_fluorophore[target_name] = fluorophore_name
            plotting_params[target_name] = plotting_par
        # target_labeled_instance
        # then crete the instance constructor dictionary
        instance_constructor = dict(
            emitters_dictionary=targets_labeled_instance,
            emitters_vectors=targets_labeled_instance_vectors,
            ref_point=self.get_ref_point(),
            scale=self.get_scale(),
            axis=self.axis,
            label_fluorophore=label_fluorophore,
            plotting_params=plotting_params,
            n_epitopes=n_epitopes
        )
        return instance_constructor

    def _generate_primary_epitopes(
        self, emitters_dictionary, emitters_vectors, **kwargs
    ):
        # label the soruces using only the primary
        # create another sequential source
        for target_name in emitters_dictionary.keys():
            col_vec = np.array([i for i in emitters_vectors[target_name]])
            self.primary["targets"][target_name] = dict(
                coordinates=emitters_dictionary[target_name], normals=col_vec
            )

    def _label_primary(self, target_name):
        emitters = None
        target_normals = self.primary["targets"][target_name]
        if target_name in self.secondary.keys():
            label4target = self.secondary[target_name]
            # print(target_normals.keys())
            print(label4target)
            emitters, n_epitopes, labelling_realisation_vectors = create_instance_label(
                target_normals, "indirect", label4target
            )
            return emitters
        else:
            print(f"No secondary for {target_name}")

    def _generate_secondary_labelling(self):
        targets_labeled_instance = {}
        label_fluorophore = {}
        plotting_params = {}
        # for each target create the emitters
        for target_name in self.primary["targets"].keys():
            emitters = self._label_primary(target_name)
            targets_labeled_instance[target_name] = emitters
            # fluorophore_name = self._get_label_fluorophore(target_name)
            label_fluorophore[target_name] = self.secondary[target_name][
                "fluorophore"
            ]
            plotting_params[target_name] = self.plotting_params[target_name]

        instance_constructor = dict(
            emitters_dictionary=targets_labeled_instance,
            ref_point=self.get_ref_point(),
            scale=self.get_scale(),
            axis=self.axis,
            label_fluorophore=label_fluorophore,
            plotting_params=plotting_params,
        )
        return instance_constructor

    def generate_instance(self):
        """
        Generate a new labelling realisation of the instance.

        Each call relabels the source from scratch (new random draws). With
        sequential labelling, primary probes are placed first and the
        secondary probes are then placed on them. Prints a message and does
        nothing if the source or labels are missing.
        """
        if self.sequential_labelling:
            print("Sequential_labelling")
            primaries = self._generate_instance_constructor()
            n_epitopes = primaries["n_epitopes"]
            self._generate_primary_epitopes(**primaries)
            secondaries = self._generate_secondary_labelling()
            self.add_emitters_n_refpoint(n_epitopes= n_epitopes, **secondaries)
            # return primaries
        elif self.status["source"] and self.status["labels"]:
            constructor = self._generate_instance_constructor()
            self.add_emitters_n_refpoint(**constructor)
        else:
            print("Missing source or Label info")

    def add_structural_integrity(
        self,
        integrity=1,
        xmer_neigh_distance=100,
        fracture=-24,
        eps1=20,
        minsamples=1,
    ):
        """
        Set the structural integrity of the instance and relabel it.

        Target sites are grouped into subunits, and subunits are removed
        until about (1 - integrity) of the sites are gone (see
        xmersubset_byclustering). Distances are in the instance coordinate
        units (Å at the default scale).

        Parameters
        ----------
        integrity : float, optional
            Fraction of the structure kept, between 0 and 1. 1 (or a value
            outside [0, 1]) disables structural integrity. Default is 1.
        xmer_neigh_distance : float, optional
            Distance within which subunits are neighbours during removal,
            also used as the distance that keeps the remaining subunits
            connected. Default is 100.
        fracture : int, optional
            Index of the subunit where removal starts; -24 picks one at
            random on each trial. Default is -24.
        eps1 : float, optional
            DBSCAN distance that groups target sites into subunits.
            Default is 20.
        minsamples : int, optional
            DBSCAN min_samples for both clusterings. Default is 1.
        """
        if integrity <= 1 and integrity >= 0:
            deg_dissasembly = 1 - integrity
        else:
            deg_dissasembly = 0
        if deg_dissasembly == 0:
            self.structural_integrity = False
            self.structural_integrity_target_normals = None
            self.generate_instance()
        else:
            d_cluster_params = dict(
                eps1=eps1,
                minsamples1=minsamples,
                eps2=xmer_neigh_distance,
                minsamples2=minsamples,
            )
            self.structural_integrity_params["d_cluster_params"] = d_cluster_params
            self.structural_integrity_params["deg_dissasembly"] = deg_dissasembly
            self.structural_integrity_params["xmer_neigh_distance"] = xmer_neigh_distance
            self.structural_integrity_params["fracture"] = fracture
            self.structural_integrity = True
            self.generate_instance()

    def _model_structural_integrity(self, target_normals_dictionary):
        """
        Keep the subset of target sites left after structural integrity.

        Parameters
        ----------
        target_normals_dictionary : dict
            "coordinates" (Nx3) and "normals" (Nx3 or None).

        Returns
        -------
        dict
            "coordinates" and "normals" (or None) of the sites kept.
        """
        # print(f"input for _model_structural_integrity: {target_normals_dictionary}")
        target_sites = target_normals_dictionary["coordinates"]
        # print(f"in model_structural_integrity: {target_sites.shape}")
        # print(target_sites, self.structural_integrity_params)
        boolean_subset = xmersubset_byclustering(
            epitopes_coords=target_sites,
            return_ids=True,
            **self.structural_integrity_params,
        )
        coor = target_normals_dictionary["coordinates"][boolean_subset,]
        if target_normals_dictionary["normals"] is not None:
            nor = target_normals_dictionary["normals"][boolean_subset,]
        else:
            nor = None
        target_nomral_subset = dict(coordinates=coor, normals=nor)
        target_nomral_subset

        return target_nomral_subset

    # methods to create instance
    def _add_emitters(self, emitters_dictionary: dict):
        self.emitters = emitters_dictionary

    def _set_ref_point(self, newref_point: np.array):
        self.params["ref_point"] = newref_point

    def _set_scale(self, newscale: float):
        self.params["scale"] = newscale

    def _set_axis(self, axis: dict):
        self.axis = axis

    def _set_label_fluorophopre(self, label_fluo: dict):
        self.label2fluo = label_fluo

    def add_emitters_n_refpoint(
        self,
        emitters_dictionary: dict,
        ref_point: np.ndarray,
        scale: float,
        axis: dict,
        label_fluorophore: dict,
        plotting_params: dict,
        n_epitopes = None,
        **kwargs,
    ):
        """
        Add emitters and reference point information to the instance.

        Parameters
        ----------
        emitters_dictionary : dict
            Dictionary of emitters per label.
        ref_point : numpy.ndarray
            Reference point.
        scale : float
            Scale of the coordinates.
        axis : dict
            Axis definition.
        label_fluorophore : dict
            Mapping from label to fluorophore.
        plotting_params : dict
            Plotting parameters for each label.
        n_epitopes : int, optional
            Number of bound epitopes, stored as current_n_epitopes.
        **kwargs
            Ignored.
        """
        self.labelnames = list(emitters_dictionary.keys())
        self._add_emitters(
            dict(emitters_dictionary)
        )  # making an explicit copy
        self._set_ref_point(ref_point)
        self._set_scale(scale)
        self._set_axis(dict(axis))
        self._set_label_fluorophopre(dict(label_fluorophore))
        self._gen_fluo2labels()
        self.current_n_epitopes = n_epitopes
        self.plotting_params = dict(plotting_params)

    def get_axis(self):
        """
        Get the axis information for the instance.

        Returns
        -------
        dict
            Axis definition with 'pivot' and 'direction'.
        """
        return self.axis

    def get_ref_point(self):
        """
        Get the reference point of the instance.

        Returns
        -------
        numpy.ndarray
            Reference point coordinates.
        """
        return self.params["ref_point"]

    def reorient_axis_euler(self, phi=0, theta=0, psi=0, order = "zyx", reset_orientation=False, **kwargs):
        """
        Rotate the instance axis by extrinsic Euler angles.

        The axis direction is rotated by R.from_euler(order, [phi, theta,
        psi]) and the emitters are then moved with transform_reorient_axis.
        With the default order "zyx", phi is a rotation about z, theta
        about y and psi about x, all in degrees.

        Parameters
        ----------
        phi, theta, psi : float, optional
            Angles in degrees, applied to the axes in order. Default is 0.
        order : str, optional
            Euler axis sequence for scipy. Default is "zyx".
        reset_orientation : bool, optional
            If True, only reset the axis to its original orientation (the
            angles are ignored). Default is False.
        """
        combined_R = R.from_euler(order, [phi,theta, psi], degrees=True)
        new_vector = combined_R.apply(self.axis["direction"])
        self.transform_reorient_axis(neworientation=new_vector, reset_orientation=reset_orientation)
    
    def reorient_axis_by_plane(self, xy=0, yz=0, xz=0, reset_orientation=False, sequential=False, **kwargs):
        """
        Rotate the current particle axis by angles given per plane.

        Each angle is passed to reorient_axis_euler on its own: xy as phi
        (about z), yz as theta (about y) and xz as psi (about x). Since the
        axis is rotated, not the particle, an xy rotation does nothing when
        the axis points along z.

        Parameters
        ----------
        xy, yz, xz : float, optional
            Angles in degrees. Default is 0.
        reset_orientation : bool, optional
            Passed to reorient_axis_euler. Default is False.
        sequential : bool, optional
            If True, apply yz, then xz, then xy. Otherwise only the first
            non-zero of yz, xz, xy is applied. Default is False.
        """
        if sequential:
            self.reorient_axis_euler(theta=yz, reset_orientation=reset_orientation)
            self.reorient_axis_euler(psi=xz, reset_orientation=reset_orientation)
            self.reorient_axis_euler(phi=xy, reset_orientation=reset_orientation)
        else: 
            if yz != 0:
                self.reorient_axis_euler(theta=yz, reset_orientation=reset_orientation)
            elif xz != 0:
                self.reorient_axis_euler(psi=xz, reset_orientation=reset_orientation)
            elif xy != 0:
                self.reorient_axis_euler(phi=xy, reset_orientation=reset_orientation)


    def reset_axis_orientation(self):
        """Reorient the instance back to the axis direction set by load_source."""
        self.transform_reorient_axis(neworientation=self.axis_reset["direction"])
        

    def transform_reorient_axis(self, neworientation: np.array, reset_orientation=False):
        """
        Reorient the instance so that its axis points along neworientation.

        Emitters are rotated about the reference point by the rotation that
        takes the current axis direction to neworientation; source target
        sites are not rotated. A zero vector leaves the instance unchanged.

        Parameters
        ----------
        neworientation : numpy.ndarray
            New axis direction.
        reset_orientation : bool, optional
            If True, reset to the original axis direction instead
            (neworientation is ignored). Default is False.
        """
        if reset_orientation:
            self.reset_axis_orientation()
        else:
            if np.linalg.norm(neworientation) == 0:
                print(
                    f"Norm for vector {neworientation} is 0. No reorientation done"
                )
            else:
                thet = np.arccos(
                    np.dot(self.axis["direction"], neworientation)
                    / (
                        np.linalg.norm(self.axis["direction"])
                        * np.linalg.norm(neworientation)
                    )
                )
                if np.absolute(thet) == 1:
                    print(
                        f"input vector {neworientation} "
                        f'has same direction as {self.axis["direction"]}. '
                        f"No reorientation done"
                    )
                else:
                    nori = copy.copy(neworientation)
                    # this function should take the new orientation and match the
                    for trgt in self.labelnames:
                        if self.get_emitter_by_target(trgt) is not None:
                            reoriented = rotate_pts_by_vector(
                                self.get_emitter_by_target(trgt),
                                self.axis["direction"],
                                nori,
                                self.get_ref_point(),
                            )
                            self.emitters[trgt] = reoriented
                    self.axis["direction"] = nori

    def transform_rotate_around_axis(self, degree: float = 0.0):
        """
        Rotate emitters and source target sites about the instance axis.

        Parameters
        ----------
        degree : float, optional
            Rotation angle in degrees. Default is 0.
        """
        theta_radians = degree * (math.pi / 180)


        for labeltype in self.emitters.keys():
            if self.get_emitter_by_target(labeltype) is not None:
                self.emitters[labeltype] = planar_rotation(
                    points=self.get_emitter_by_target(labeltype), 
                    points_reference=self.get_ref_point(), 
                    unitary_vector_of_rotation=self.axis["direction"], 
                    theta=theta_radians)
                # rotate sources as well
                self.source["targets"][labeltype]["coordinates"] = planar_rotation(
                    points=self._get_source_coords_normals(labeltype)[
                            "coordinates"
                        ], 
                    points_reference=self.get_ref_point(), 
                    unitary_vector_of_rotation=self.axis["direction"], 
                    theta=theta_radians)

    def transform_translate(self, newcenter):
        """
        Translate the instance so that its reference point is at newcenter.

        Emitters, source target sites, reference point and axis pivot are
        moved.

        Parameters
        ----------
        newcenter : numpy.ndarray
            New centre coordinates.
        """
        nref = copy.copy(newcenter)
        # move labels
        for labeltype in self.emitters.keys():
            if self.get_emitter_by_target(labeltype) is not None:
                self.emitters[labeltype], _ = transform_displace_set(
                    self.get_emitter_by_target(labeltype),
                    self.get_ref_point(),
                    nref,
                )
                # translate sources as well
                self.source["targets"][labeltype]["coordinates"], _ = (
                    transform_displace_set(
                        self._get_source_coords_normals(labeltype)[
                            "coordinates"
                        ],
                        self.get_ref_point(),
                        nref,
                    )
                )


        # then replace reference point
        self._set_ref_point(nref)
        self.axis["pivot"] = nref

    def get_info(self):
        """Print the number and names of the emitter types."""
        print(
            f"instance has {len(self.emitters.keys())} "
            f"types of emitters with names {list(self.emitters.keys())}"
        )

    def get_scale(self):
        """
        Get the current scale of the instance.

        Returns
        -------
        float
            Scale value.
        """
        return self.params["scale"]

    def scale_coordinates_system(self, new_scale: float):
        """
        Convert all coordinates and distances of the instance to new_scale.

        Rescales reference point, axis pivot, radial hindrance, emitters,
        source targets, probe (primary and secondary) coordinates and
        distances, and structural integrity distances.

        Parameters
        ----------
        new_scale : float
            New scale, in metres (e.g. 1e-9 for nm).
        """
        scaling_factor = self.params["scale"] / new_scale
        # scaling_factor_source = self.source["scale"] / new_scale
        # scale object data
        self.params["ref_point"] = self.params["ref_point"] * scaling_factor
        self.axis["pivot"] = self.axis["pivot"] * scaling_factor
        self.radial_hindance *= scaling_factor
        self._set_scale(new_scale)
        # scale source data
        # self.source["reference_pt"] *= scaling_factor_source
        # self.source["axis"]['pivot'] *= scaling_factor_source
        # self.source["scale"] = new_scale
        # scale emitters and each target in source
        for labeltype in self.emitters.keys():
            # print("scaling")
            if self.get_emitter_by_target(labeltype) is not None:
                # print(f'before: {self.emitters[labeltype]}')
                self.emitters[labeltype] = (
                    self.get_emitter_by_target(labeltype) * scaling_factor
                )
            self.source["targets"][labeltype]["coordinates"] *= scaling_factor
            if self.source["targets"][labeltype]["normals"] is not None:
                print(f"normals not NONE: {scaling_factor}")
                print(
                    self.source["targets"][labeltype]["normals"],
                )
                self.source["targets"][labeltype]["normals"] *= scaling_factor
        # scale probes data
        for labeltype in self.labels.keys():
            probe_scaling_factor = self.labels[labeltype]["scale"] / new_scale
            if self.labels[labeltype]["emitters"] is not None:
                self.labels[labeltype]["emitters"] = (
                    self.labels[labeltype]["emitters"].astype("float64")
                    * probe_scaling_factor
                )
            if self.labels[labeltype]["minimal_distance"] is not None:
                self.labels[labeltype][
                    "minimal_distance"
                ] *= probe_scaling_factor
            if "coordinates" in self.labels[labeltype].keys():
                self.labels[labeltype]["coordinates"] = (
                    self.labels[labeltype]["coordinates"].astype("float64")
                    * probe_scaling_factor
                )
            if (
                self.labels[labeltype]["binding"]["distance"]["to_target"]
                is not None
            ):
                self.labels[labeltype]["binding"]["distance"][
                    "to_target"
                ] *= probe_scaling_factor
            if (
                self.labels[labeltype]["binding"]["distance"][
                    "between_targets"
                ]
                is not None
            ):
                self.labels[labeltype]["binding"]["distance"][
                    "between_targets"
                ] *= probe_scaling_factor
            self.labels[labeltype]["scale"] = new_scale
            # update the primary targets if they exist
            if labeltype in self.primary["targets"].keys():
                self.primary["targets"][labeltype][
                    "coordinates"
                ] *= probe_scaling_factor
                if self.primary["targets"][labeltype]["normals"] is not None:
                    self.primary["targets"][labeltype][
                        "normals"
                    ] *= probe_scaling_factor
        for labeltype in self.secondary.keys():
            probe_scaling_factor = (
                self.secondary[labeltype]["scale"] / new_scale
            )
            if self.secondary[labeltype]["emitters"] is not None:
                self.secondary[labeltype]["emitters"] = (
                    self.secondary[labeltype]["emitters"].astype("float64")
                    * probe_scaling_factor
                )
            if self.secondary[labeltype]["minimal_distance"] is not None:
                self.secondary[labeltype][
                    "minimal_distance"
                ] *= probe_scaling_factor
            if "coordinates" in self.secondary[labeltype].keys():
                self.secondary[labeltype]["coordinates"] = (
                    self.secondary[labeltype]["coordinates"].astype("float64")
                    * probe_scaling_factor
                )
            if (
                self.secondary[labeltype]["binding"]["distance"]["to_target"]
                is not None
            ):
                self.secondary[labeltype]["binding"]["distance"][
                    "to_target"
                ] *= probe_scaling_factor
            if (
                self.secondary[labeltype]["binding"]["distance"][
                    "between_targets"
                ]
                is not None
            ):
                self.secondary[labeltype]["binding"]["distance"][
                    "between_targets"
                ] *= probe_scaling_factor
            self.secondary[labeltype]["scale"] = new_scale
        if self.structural_integrity:
            self.structural_integrity_params["d_cluster_params"]["eps1"] *= scaling_factor
            self.structural_integrity_params["d_cluster_params"]["eps2"] *= scaling_factor
            self.structural_integrity_params["xmer_neigh_distance"] *= scaling_factor

    # methods to get emitters by target name

    def get_emitter_by_target(self, targetname: str):
        """
        Get emitter coordinates for a given target.

        Parameters
        ----------
        targetname : str
            Name of the target.

        Returns
        -------
        numpy.ndarray or None
            Emitter coordinates, or None if there are none.
        """
        if self.emitters[targetname] is None:
            return None
        elif len(self.emitters[targetname]) == 0:
                return None
        else:
            return self.emitters[targetname]

    def _gen_fluo2labels(self):
        inv_map = {}
        for k, v in self.label2fluo.items():
            inv_map[v] = inv_map.get(v, []) + [k]
        self.fluo2labels = inv_map

    def get_emitters_by_fluorophore(self, fluoname: str):
        """
        Get all emitter coordinates for a given fluorophore.

        Parameters
        ----------
        fluoname : str
            Name of the fluorophore.

        Returns
        -------
        numpy.ndarray
            Array of emitter coordinates.
        """
        lab_target = self.fluo2labels[fluoname]
        pulled = np.empty((0, 3))
        for l in lab_target:
            if self.get_emitter_by_target(l) is not None:
                pulled = np.vstack([pulled, self.get_emitter_by_target(l)])
        return pulled

    # Visualisation methods
    def show_probe(
        self,
        probe_name=None,
        axesoff=False,
        return_plot=False,
        view_init=[30, 0, 0],
        xlims=[-100, 100],
        ylims=[-100, 100],
        zlims=None,
        central_axis=True,
        with_structural_atoms=False,
        emitter_plotsize=10,
        emitter_plotcolour="#984ea3",
        emitter_plotalpha=1,
        atoms_fraction=0.1,
        atoms_plotsize=1,
        atoms_plotalpha=1,
        use_dol=False,
        exact_dol= None,
        axis_object=None,
        random_seed=None, 
        **kwargs,
    ):
        """
        Visualise a probe in 3D, centred on the mean of its coordinates.

        Parameters
        ----------
        probe_name : str, optional
            Name of the probe to visualise. Default is the first label.
        axesoff : bool, optional
            If True, hide axes. Default is False.
        return_plot : bool, optional
            Ignored: the axis is returned only if axis_object is given.
        view_init : list of int, optional
            Initial view angles [elev, azim, roll]. Default is [30, 0, 0].
        xlims : list, optional
            X-axis limits. Default is [-100, 100].
        ylims : list, optional
            Y-axis limits. Default is [-100, 100].
        zlims : list, optional
            Z-axis limits. Default is None (from the axis and emitters).
        central_axis : bool, optional
            If True, draw the probe axis. Default is True.
        with_structural_atoms : bool, optional
            If True, also plot a fraction (atoms_fraction) of the probe
            atoms. Default is False.
        emitter_plotsize, emitter_plotcolour, emitter_plotalpha : optional
            Marker style of the emitters.
        atoms_fraction, atoms_plotsize, atoms_plotalpha : optional
            Fraction and marker style of the structural atoms.
        use_dol : bool, optional
            If True and the probe has a DoL, show only the fluorophores of
            one draw: a Poisson number with mean DoL. Default is False.
        exact_dol : list of int, optional
            With use_dol, indices of the conjugation sites to show instead
            of a random draw.
        axis_object : matplotlib 3D axis, optional
            Axis to plot on. If None, a new figure is shown.
        random_seed : int, optional
            Seed for the DoL draw.
        **kwargs
            Ignored.

        Returns
        -------
        matplotlib 3D axis or None
            The axis if axis_object is given, otherwise None.
        """
        if probe_name is None:
            probe_name = list(self.labels.keys())[0]
            print(probe_name)
        if axis_object is None:
            fig = plt.figure()
            ax = fig.add_subplot(111, projection="3d")
            return_plot = False
        else:
            ax = axis_object
            return_plot = True
        # probe_plotting_params = self._get_label_plotting_params(probe_name)
        total_coordinates = copy.copy(self.labels[probe_name]["emitters"])
        total_number_coordinates = total_coordinates.shape[0]
        center = np.mean(total_coordinates, axis=0)
        dol = self.labels[probe_name]["conjugation_sites"]["DoL"]
        probe_emitters = total_coordinates[2:, :].reshape(
                total_number_coordinates - 2, 3
            )
        centered_emitters, translation_vector1 = transform_displace_set(
            probe_emitters, center, np.array([0, 0, 0])
        )
        if dol is not None and use_dol:
            rng_ = np.random.default_rng(seed=random_seed) 
            list_reoriented_points = []
            max_emitters = centered_emitters.shape[0]
            emitter_indices = np.arange(max_emitters)
            if exact_dol is not None:
                int_dol = dol
                selected_emitters = [emitter_indices[x] for x in exact_dol]
                #selected_emitters = emitter_indices[exact_dol]
            else:
                int_dol = rng_.poisson(lam=dol)
                if int_dol > max_emitters:
                    # use max value
                    selected_emitters = emitter_indices
                else:
                    # a draw of 0 shows the probe without fluorophores
                    selected_emitters = rng_.choice(
                        emitter_indices, size=int_dol, replace=False
                    )
            for se in selected_emitters:
                list_reoriented_points.append(centered_emitters[se])
            centered_emitters = np.array(list_reoriented_points).reshape(-1, 3)
        probe_axis = total_coordinates[0:2, :]
        
        centered_axis, translation_vector2 = transform_displace_set(
            probe_axis, center, np.array([0, 0, 0])
        )
        ##
        add_ax_scatter(
            ax,
            format_coordinates(
                centered_emitters, plotmarker="o", plotsize=emitter_plotsize,
                plotalpha=emitter_plotalpha, plotcolour=emitter_plotcolour,
                
            ),
        )
        if with_structural_atoms:
            subset_atoms = sample_array(
                array=self.labels[probe_name]["structural_atoms"],
                fraction=atoms_fraction)
            centered_atoms, translation_vector1 = transform_displace_set(
                    subset_atoms, center, np.array([0, 0, 0])
                )
            add_ax_scatter(
                ax,
                format_coordinates(
                    centered_atoms, plotmarker="o", plotsize=atoms_plotsize,
                    plotalpha=atoms_plotalpha,
                ),
            )
            
        if central_axis:
            axis_segment = dict()
            axis_segment["pivot"] = centered_axis[0]
            axis_segment["direction"] = centered_axis[1] - centered_axis[0]
            draw1nomral_segment(
                axis_segment, ax, lenght=100, colors=["g", "y"]
            )
        ax.set_xlim(xlims)
        ax.set_ylim(ylims)
        if zlims is None:
            zlims = [
                np.min(centered_axis[:, 2]),
                np.min(centered_emitters[:, 2]),
            ]
            ax.set_zlim(zlims)
        else:
            ax.set_zlim(zlims)
        ax.view_init(elev=view_init[0], azim=view_init[1], roll=view_init[2])
        ax.set_box_aspect(
            [
                ub - lb
                for lb, ub in (getattr(ax, f"get_{a}lim")() for a in "xyz")
            ]
        )
        if axesoff:
            ax.set_axis_off()
        else:
            ax.set_xlabel("X (Å)")
            ax.set_ylabel("Y (Å)")
            ax.set_zlabel("Z (Å)")
        if return_plot:
            return ax
        else:
            plt.show()

    def show_instance(
        self,
        labelnames="All",
        reference_point=False,
        view_init=[20, 0, 0],
        axesoff=True,
        show_axis=False,
        with_sources=False,
        return_plot=False,
        source_size=None,
        emitter_plotsize=None,
        xlim=None,
        ylim=None,
        zlim=None,
    ):
        """
        Visualise the labelled instance in 3D.

        Parameters
        ----------
        labelnames : str, optional
            Only "All" is supported. Default is "All".
        reference_point : bool, optional
            If True, show the reference point. Default is False.
        view_init : list of int, optional
            Initial view angles [elev, azim, roll]. Default is [20, 0, 0].
        axesoff : bool, optional
            If True, hide axes. Default is True.
        show_axis : bool, optional
            If True, show the axis. Default is False.
        with_sources : bool, optional
            If True, show source coordinates. Default is False.
        return_plot : bool, optional
            If True, return the matplotlib axis object. Default is False.
        source_size : int, optional
            Size of source markers. Default is None (size 1).
        emitter_plotsize : int, optional
            Size of emitter markers. Default is None (label setting).
        xlim, ylim, zlim : list of 2 floats, optional
            Axis limits. Default is the reference point plus or minus 0.6
            times the radial hindrance.

        Returns
        -------
        matplotlib 3D axis or None
            The axis if return_plot is True, otherwise None.
        """
        if labelnames == "All":
            fig = plt.figure()
            ax = fig.add_subplot(111, projection="3d")
            for labs in self.labelnames:
                lab_plotparams = self._get_label_plotting_params(labs)
                if emitter_plotsize is not None:
                    lab_plotparams["plotsize"] = emitter_plotsize
                add_ax_scatter(
                    ax,
                    format_coordinates(self.emitters[labs], **lab_plotparams),
                )
                if with_sources:
                    if source_size is not None:
                        source_size = source_size
                    else:
                        source_size = 1
                    add_ax_scatter(
                        ax,
                        format_coordinates(
                            self._get_source_coords_normals(labs)[
                                "coordinates"
                            ],
                            plotsize=source_size,
                        ),
                    )
                # add_ax_scatter(ax, format_coordinates(self.emitters[labs]))
        ref = self.get_ref_point()
        margin = self.radial_hindance * 0.6
        if reference_point:
            print(f"Reference point at {ref}")
            ax.scatter(
                ref[0], ref[1], ref[2], c="k", label="ref", s=20, marker="x"
            )
        if show_axis:
            print(f'current axis direction: {self.axis["direction"]}')
            draw1nomral_segment(self.axis, ax, lenght=150, colors=["g", "y"])
        ax.view_init(elev=view_init[0], azim=view_init[1], roll=view_init[2])
        if xlim is not None:
            ax.set_xlim(xlim[0], xlim[1])
        else:
            ax.set_xlim(
                ref[0] - margin,
                ref[0] + margin
            )
        if ylim is not None:
            ax.set_ylim(ylim[0], ylim[1])
        else:
            ax.set_ylim(
                ref[1] - margin,
                ref[1] + margin
            )
        if zlim is not None:
            ax.set_zlim(zlim[0], zlim[1])
        else:
            ax.set_zlim(
                ref[2] - margin,
                ref[2] + margin
            )
        if axesoff:
            ax.set_axis_off()
        else:
            if self.get_scale() == 1e-10:
                ax.set_xlabel("X (Angstroms)")
                ax.set_ylabel("Y (Angstroms)")
                ax.set_zlabel("Z (Angstroms)")
            elif self.get_scale() == 1e-9:
                ax.set_xlabel("X (Nanometers)")
                ax.set_ylabel("Y (Nanometers)")
                ax.set_zlabel("Z (Nanometers)")
        ax.set_box_aspect(
            [
                ub - lb
                for lb, ub in (getattr(ax, f"get_{a}lim")() for a in "xyz")
            ]
        )
        if return_plot:
            return ax
        else:
            fig.show()

    def gen_axis_plot(
        self,
        labelnames="All",
        reference_point=False,
        view_init=[20, 0, 0],
        axesoff=True,
        show_axis=False,
        with_sources=False,
        source_plotsize=None,
        axis_object=None,
        emitter_plotsize=None,
        emitter_plotmarker="o",
        emitter_plotcolour="#984ea3",
        source_plotcolour="#01579D",
        source_plotmarker="D",
        source_plotalpha=1,
        with_normals=False,
        xlim=None,
        ylim=None,
        zlim=None,
        **kwargs,
    ):
        """
        Plot the labelled instance on a given 3D axis.

        Parameters
        ----------
        labelnames : str, optional
            Only "All" is supported. Default is "All".
        reference_point : bool, optional
            If True, show the reference point. Default is False.
        view_init : list of int, optional
            Initial view angles [elev, azim, roll]. Default is [20, 0, 0].
        axesoff : bool, optional
            If True, hide axes. Default is True.
        show_axis : bool, optional
            If True, show the axis. Default is False.
        with_sources : bool, optional
            If True, show source coordinates. Default is False.
        source_plotsize : int, optional
            Size of source markers. Default is None (size 1).
        axis_object : matplotlib 3D axis
            Axis to plot on (required).
        emitter_plotsize : int, optional
            Size of emitter markers. Default is None (label setting).
        emitter_plotmarker, emitter_plotcolour : optional
            Marker and colour of the emitters.
        source_plotcolour, source_plotmarker, source_plotalpha : optional
            Style of the source markers. If structural integrity was
            applied, only the target sites kept are shown.
        with_normals : bool, optional
            With with_sources, also draw the source normals. Default is
            False.
        xlim, ylim, zlim : list of 2 floats, optional
            Axis limits. Default is the reference point plus or minus 0.6
            times the radial hindrance.
        **kwargs
            Passed to draw_nomral_segments.
        """
        if labelnames == "All":
            for labs in self.labelnames:
                lab_plotparams = self._get_label_plotting_params(labs)
                if emitter_plotsize is not None:
                    lab_plotparams["plotsize"] = emitter_plotsize
                if emitter_plotmarker is not None:
                    lab_plotparams["plotmarker"] = emitter_plotmarker
                if emitter_plotcolour is not None:
                    lab_plotparams["plotcolour"] = emitter_plotcolour
                if self.emitters[labs] is None or self.emitters[labs].shape[0] == 0:
                    print(f'No emitters for label {labs}')
                else:
                    add_ax_scatter(
                        axis_object,
                        format_coordinates(self.emitters[labs], **lab_plotparams),
                    )
                    #if zlim is None:
                    #    zlim = [np.min(self.emitters[labs]), np.max(self.emitters[labs])]
                if with_sources:
                    if source_plotsize is not None:
                        source_plotsize = source_plotsize
                    else:
                        source_plotsize = 1
                    if self.structural_integrity_target_normals is not None:
                        #add_ax_scatter(
                        #    axis_object,
                        #    format_coordinates(
                        #        self.structural_integrity_target_normals["coordinates"]
                        #    ),
                        #)
                        add_ax_scatter(
                            axis_object,
                            format_coordinates(
                                self.structural_integrity_target_normals["coordinates"],
                                plotcolour=source_plotcolour,
                                plotsize=source_plotsize,
                                plotmarker=source_plotmarker,
                                plotalpha=source_plotalpha
                            ),
                        )
                    else:
                        add_ax_scatter(
                            axis_object,
                            format_coordinates(
                                self._get_source_coords_normals(labs)[
                                    "coordinates"
                                ],
                                plotcolour=source_plotcolour,
                                plotsize=source_plotsize,
                                plotmarker=source_plotmarker,
                                plotalpha=source_plotalpha
                            ),
                        )
                    if with_normals:
                        draw_nomral_segments(
                            [
                                self.source["targets"][labs]["normals"],
                                self.source["targets"][labs]["coordinates"],
                            ],
                            axis_object,
                            colors=["grey", "green"],
                            **kwargs,
                        )

                # add_ax_scatter(ax, format_coordinates(self.emitters[labs]))
        ref = self.get_ref_point()
        margin = self.radial_hindance * 0.6
        if reference_point:
            print(f"Reference point at {ref}")
            axis_object.scatter(
                ref[0], ref[1], ref[2], c="k", label="ref", s=20, marker="x"
            )
        if show_axis:
            print(f'current axis direction: {self.axis["direction"]}')
            draw1nomral_segment(
                self.axis, axis_object, lenght=150, colors=["g", "y"]
            )
        axis_object.view_init(
            elev=view_init[0], azim=view_init[1], roll=view_init[2]
        )
        if xlim is not None:
            axis_object.set_xlim(xlim[0], xlim[1])
        else:
            axis_object.set_xlim(
                ref[0] - margin,
                ref[0] + margin
            )
        if ylim is not None:
            axis_object.set_ylim(ylim[0], ylim[1])
        else:
            axis_object.set_ylim(
                ref[1] - margin,
                ref[1] + margin
            )
        if zlim is not None:
            axis_object.set_zlim(zlim[0], zlim[1])
        else:
            axis_object.set_zlim(
                ref[2] - margin,
                ref[2] + margin
            )
        if axesoff:
            axis_object.set_axis_off()
        else:
            fontsize = 5
            # axis_object.set_zticks(np.arange(-200, 200, 200))
            axis_object.set_xlabel("X (Angstroms)", size=fontsize)
            axis_object.set_ylabel("Y (Angstroms)", size=fontsize)
            axis_object.set_zlabel("Z (Angstroms)", size=fontsize)
            axis_object.tick_params(
                axis="both", which="major", labelsize=fontsize
            )
        axis_object.set_box_aspect(
            [
                ub - lb
                for lb, ub in (
                    getattr(axis_object, f"get_{a}lim")() for a in "xyz"
                )
            ]
        )


def create_particle(source_builder=None, label_params_list=None):
    """
    Create a LabeledInstance particle from a source builder and label parameters.

    The particle is labelled once (generate_instance) before it is returned.

    Parameters
    ----------
    source_builder : dict, optional
        Dictionary with source parameters.
    label_params_list : list of dict, optional
        List of label parameter dictionaries.

    Returns
    -------
    LabeledInstance
        The created particle instance.
    """
    particle = LabeledInstance()
    if source_builder is not None:
        particle.load_source(**source_builder)  # define the source
    if label_params_list is not None:
        particle = add_label_params_to_particle(particle, label_params_list)
    particle.generate_instance()
    return particle


def add_label_params_to_particle(particle: LabeledInstance, label_params):
    """
    Add label parameters to an initialized particle containing target sites.

    Parameters
    ----------
    particle : LabeledInstance
        The particle to add label parameters to.
    label_params : list of dict
        List of label parameter dictionaries. A label whose target type is
        "Primary" is loaded as a secondary probe and switches on sequential
        labelling.

    Returns
    -------
    LabeledInstance
        The particle with added label parameters.
    """
    targets = dict()
    for lab in label_params:
        # print(lab)
        fluorophore = lab["fluorophore"]
        coordinates = None
        secondary = False
        if lab["target"]["type"] == "Primary":
            print(f'Label: {lab["target"]["value"]} is secondary antibody')
            lab["label_name"] = lab["target"]["value"]
            secondary = True
        if "coordinates" in lab.keys():
            # print(lab["coordinates"])
            coordinates = np.array(lab["coordinates"])
            # print(coordinates, type(coordinates))
        targets[fluorophore] = coordinates
        particle.load_label(
            targets=targets,
            secondary=secondary,
            minimal_distance=lab["binding"]["distance"]["between_targets"],
            **lab,
        )
        particle.sequential_labelling = secondary
        if "epitope_site" in lab.keys():
            print(f'assigning epitope site : {lab["epitope_site"]}')
            particle.source["targets"]["epitope_site"] = copy.copy(
                lab["epitope_site"]
            )
    return particle
