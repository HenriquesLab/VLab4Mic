import numpy as np
from .points_transforms import decorate_epitopes_normals
from ..sample.arrays import binomial_epitope_sampling
from ..transform.normals import add_wobble, tilt_direction


def do_sym_operation(pts_set, sym_operation):
    """
    Apply one symmetry operation (rotation, then translation) to points.

    Parameters
    ----------
    pts_set : array-like
        Nx3 point coordinates.
    sym_operation : list
        [3x3 rotation matrix, translation vector].

    Returns
    -------
    numpy.ndarray
        Nx3 transformed points (empty array if pts_set is empty).
    """
    # pts_set contains the coordinates of all epitopes/atoms of an asymmetric unit
    # sym is a list of 2 objects, the first is a matrix that establishes a rotation
    rot = np.asarray(sym_operation[0])
    translation = sym_operation[1]
    pts = np.asarray(pts_set)
    if len(pts) == 0:
        return np.array([])
    # rot @ p + translation for every point p, written out term by term so
    # the sums are done in the same order as a per-point matrix-vector
    # product (vectorised, without a Python loop over the points)
    pts_set_symm = (
        pts[:, [0]] * rot[:, 0] + pts[:, [1]] * rot[:, 1] + pts[:, [2]] * rot[:, 2]
    ) + translation
    return pts_set_symm


def sym_transforms_numeric_only(
    assembly_transf_dictionary,
    point_coords,
    by_sym_unit=False,
    show_transforms_used=False,
):
    """
    Apply every assembly operation with a numeric ID to a set of points.

    Operations whose ID is not an integer (e.g. "P", "X0") are skipped.

    Parameters
    ----------
    assembly_transf_dictionary : dict
        Operation ID to [rotation matrix, translation vector].
    point_coords : numpy.ndarray
        Nx3 point coordinates.
    by_sym_unit : bool, optional
        If True, return one Nx3 array per operation. Default is False.
    show_transforms_used : bool, optional
        If True, print each operation ID and whether it is used.

    Returns
    -------
    numpy.ndarray
        (M*N)x3 points, or MxNx3 if by_sym_unit, for M operations used.
    """
    # point coords is a numpy array with dimensions nx3,
    # where n is the number of points to transform
    # assembly_transf_dictionary is a dictionary
    # where each key is the name of the transform,
    # and the value of each key a list
    # the first element of the list is the rotation matrix,
    # the second element is the translation vector
    new_points = []
    for op in assembly_transf_dictionary.keys():
        # ignore transformations that have letters
        flag = True
        try:
            # try converting to integer
            int(op)
        except ValueError:
            flag = False
        if show_transforms_used:
            print(op, flag)
        if flag:
            new_points.append(
                do_sym_operation(point_coords, assembly_transf_dictionary[op])
            )
    new_points_per_sym = np.array(new_points)
    if by_sym_unit:
        return new_points_per_sym
    else:
        allatoms = new_points_per_sym.reshape(
            (np.shape(new_points_per_sym)[0]) * (np.shape(new_points_per_sym)[1]), 3
        )
        return allatoms


def summarize_epitope_atoms(atoms_per_epitope, method="average", residue_pos=0):
    # this function takes the output list from get_epitopes_by_sequence()
    # Each element of the list is the collection of atoms that correspond to that epitope
    """
    Summarise the atoms of each epitope into one coordinate.

    Parameters
    ----------
    atoms_per_epitope : list of numpy.ndarray
        Atom coordinates of each epitope.
    method : str, optional
        "average" (mean of the atoms, default), "first" or "last" atom.
        Any other value (e.g. "residue", not implemented) gives zeros.
    residue_pos : int, optional
        Not used.

    Returns
    -------
    numpy.ndarray
        Nx3 epitope coordinates.
    """
    nepitopes = len(atoms_per_epitope)
    epitopes_summary = np.zeros((nepitopes, 3))
    if method == "average":
        for i in range(nepitopes):
            epitopes_summary[i, :] = np.mean(atoms_per_epitope[i], axis=0)
    if method == "last":
        for i in range(nepitopes):
            epitopes_summary[i, :] = atoms_per_epitope[i][-1,]
    if method == "first":
        for i in range(nepitopes):
            epitopes_summary[i, :] = atoms_per_epitope[i][0,]
    if method == "residue":
        pass
    return epitopes_summary


def array_coords_subset(
    array, percentage
):  # Note: this method is deprecated and will be removed in future versions. 
    # Instead, use "sample_array" method found at vlab4mic.utils.sample.sample_array
    # show a percentage of all the atoms contained in the full assembly of a CIF
    # this assumes the shape of array is N x 3, where N is the total number of atoms
    """
    Deprecated: use vlab4mic.utils.sample.arrays.sample_array.

    Return a random subset of int(N * percentage) rows of an Nx3 array
    (the array itself if percentage is 1, None if it is above 1).
    """
    if percentage < 1:
        size = array.shape[0]
        ids = np.random.choice(
            np.arange(0, size), int(size * percentage), replace=False
        )
        subset = array[ids, :]
        return subset
    elif percentage == 1:
        return array


def create_instance_label(
    coords_normals: dict, target_type: str, label_data: dict, **kwargs
):
    # receive points + normals for the target
    # receive the labeling parameters
    """
    Create one labelling realisation of a target.

    Called for each target of a labelled instance. Each epitope is first
    bound with probability labelling_efficiency (Bernoulli trial); bound
    epitopes are then checked in random order and dropped if closer than
    minimal_distance to a probe already placed (see
    sample_epitopes_sterically). Indirect labels then place a probe on each
    epitope (see indirect_labelling).

    Parameters
    ----------
    coords_normals : dict
        "coordinates" (Nx3) and "normals" (Nx3 or None) of the target sites.
    target_type : str
        "direct" or "indirect".
    label_data : dict
        Label parameters (see LabeledInstance.load_label).

    Returns
    -------
    tuple
        (emitter coordinates, number of bound epitopes, probe vectors or
        None). None if target_type is not recognised.
    """
    if target_type == "direct":
        # it could be that the corresponding label is indirect
        # but would not be able to compute since there are no normals
        return direct_labelling(coords_normals, label_data)
    elif target_type == "indirect":
        return indirect_labelling(coords_normals, label_data)


def direct_labelling(coords_normals, label_data, **kwargs):
    """
    Label target sites directly: the emitters are the bound sites.

    Returns
    -------
    tuple
        (Mx3 bound site coordinates, M, None), see binomial_epitope_sampling.
    """
    coordinates = coords_normals["coordinates"]
    efficiency = label_data["labelling_efficiency"]
    label_data["minimal_distance"]
    return binomial_epitope_sampling(
        epitopes=coordinates,
        p=efficiency,
        normals=None,
        min_distance=label_data["minimal_distance"]
    )


def indirect_labelling(coords_nomrals, label_data, **kwargs):
    """
    Label target sites with a probe (indirect labelling).

    Epitopes are bound as in create_instance_label. Each bound epitope's
    normal is tilted by the mean probe tilt (binding "tilt", degrees, with
    a random azimuth), then wobbled within a cone of half-angle
    binding["wobble_range"]["theta"] (degrees) about the tilted axis. A
    copy of the probe is placed along each resulting direction; with a DoL,
    each probe carries a Poisson number of fluorophores with mean DoL.
    Without probe emitters, falls back to direct labelling.

    Parameters
    ----------
    coords_nomrals : dict
        "coordinates" (Nx3) and "normals" (Nx3) of the target sites.
    label_data : dict
        Label parameters (see LabeledInstance.load_label).

    Returns
    -------
    tuple
        (emitter coordinates, number of bound epitopes, probe vectors).
        Emitters and probe vectors are None if no epitope is bound or no
        probe carries a fluorophore, and probe vectors are None for direct
        labelling.
    """
    # label data contains emitter coordinates, labeling efficiency and more parameters
    # needed to create variable or static labeling

    # step1: verify that the target type and its label type correspond
    #       otherwise raise an exception and create a direct labelling
    # step2: if they match sample the available epitopes sterically by
    #       considering the distance imposed by the label
    # step3: then, populate each of those sampled epitopes with the label
    #       coordinates following the orientation
    if label_data["emitters"] is not None:
        # first, if there is a size constraint, sample the maximum number
        # that will fit these constraint

        # second: from those, we take the labeling efficiency into account
        # this is assuming the labeling efficiency is a reflection of
        # the binding energy needed not the steric impediment of nearby fluorophores

        # select randomly, and according to labelling_efficiency
        # the places that will be labelled
        #efficiency = label_data["labelling_efficiency"]
        # DoL None: every conjugation site carries a fluorophore;
        # otherwise a Poisson number with mean DoL (0: no fluorophores)
        dol = label_data["conjugation_sites"]["DoL"]
        epitopes, n_epitopes, normals = binomial_epitope_sampling(
            epitopes=coords_nomrals["coordinates"],
            p=label_data["labelling_efficiency"],
            normals=coords_nomrals["normals"],
            min_distance=label_data["minimal_distance"]
        )  #####################
        # print(f"number of epitopes: {epitopes.shape}")
        if epitopes.shape[0] == 0:
            indirect_realisation = None
            list_reoriented_points_normals = None
        else:
            # tilt the normals by the mean probe tilt (random azimuth); the
            # wobble below is then applied about the tilted axis
            tilt = label_data["binding"].get("tilt")
            if tilt:
                normals = np.array(
                    [tilt_direction(normals[i, :], tilt) for i in range(normals.shape[0])]
                )
            # add wobble to normals
            #normals_ft_epitopes = [normals, epitopes]
            if label_data["binding"]["wobble_range"]["theta"]:
                cone_angle = label_data["binding"]["wobble_range"]["theta"]
                #print(f"Wobbling normals: {cone_angle}")
                
                w_normals = []
                origin = np.array([0, 0, 0])
                for i in range(normals.shape[0]):
                    n_wobbled = add_wobble(origin, normals[i,:], cone_angle_deg=cone_angle)
                    w_normals.append(n_wobbled)
                normals_ft_epitopes = [np.array(w_normals), epitopes]
            else:
                normals_ft_epitopes = [normals, epitopes]
            indirect_realisation, list_reoriented_points_normals = decorate_epitopes_normals(
                normals_ft_epitopes, label_data["emitters"], dol=dol
            )
            if indirect_realisation.shape[0] == 0:
                # no probe carries a fluorophore
                indirect_realisation = None
                list_reoriented_points_normals = None
    else:
        print("No emitters defined in label. Using direct labelling")
        indirect_realisation, n_epitopes, _ = direct_labelling(coords_nomrals, label_data)
        list_reoriented_points_normals = None
    return indirect_realisation, n_epitopes, list_reoriented_points_normals
