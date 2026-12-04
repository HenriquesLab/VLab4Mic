import numpy as np
import copy
from scipy.spatial.transform import Rotation as R  

# # Rodrigues Rotation
def rotate_point(point, axis, angle):
    """Rotate a point about an axis through the origin by angle (radians)."""
    ## implements the Rodrigues' rotation formula
    cos_theta = np.cos(angle)
    sin_theta = np.sin(angle)
    axis = axis / np.linalg.norm(axis)
    cross = np.cross(axis, point)
    dot = np.dot(axis, point)
    return cos_theta * point + sin_theta * cross + (1 - cos_theta) * dot * axis


def rotate_set(points, axi, angl):
    """Rotate each point about axis axi through the origin by angl (radians)."""
    rotated_pts = []
    for pt in range(len(points)):
        rotated_pts.append(rotate_point(points[pt], axi, angl))
    rotated_pts = np.array(rotated_pts)
    return rotated_pts


# following function was reorient_set
def _rotation_axis(current, new):
    # axis that rotates current onto new; for antiparallel vectors the
    # cross product is 0, so any axis perpendicular to current is used
    """Axis rotating vector current onto vector new (any perpendicular axis if antiparallel)."""
    axis = np.cross(current, new)
    if np.linalg.norm(axis) > 1e-12:
        return axis
    helper = np.array([1.0, 0, 0]) if abs(current[0]) < 0.9 * np.linalg.norm(current) else np.array([0, 1.0, 0])
    return np.cross(current, helper)


def labeling_reorient_set(label_points, piv_id, intern_axis_id, direction, end_point):
    # pts are the points to reorient
    # piv_id is the pivot index that will be use to reorient pts
    # intern_axis_id is an index for the other point
    # in pts that will define its internal axis of rotation
    # this also dictates the orientation of the internal axis so that
    # direction sets the new direction all the points need to
    # follow relative to its internal axis
    # ref is the reference point for overall translation of pts
    # Translate towards the origin
    # translated_origin, displacement = displace_set2(pts,piv_id,[0,0,0])
    """
    Rigidly place a labelling entity on an epitope.

    The entity is rotated about its pivot so that its internal axis (from
    point piv_id to point intern_axis_id) points along direction (Rodrigues
    rotation), then translated so that the pivot sits on end_point.

    Parameters
    ----------
    label_points : numpy.ndarray
        Points of the labelling entity (pivot, axis point, emitters).
    piv_id, intern_axis_id : int
        Indices of the pivot and of the point defining the internal axis.
    direction : numpy.ndarray
        Target direction of the internal axis (e.g. the epitope normal).
    end_point : numpy.ndarray
        Position of the pivot after placement (the epitope).

    Returns
    -------
    reoriented : numpy.ndarray
        Placed points.
    axis : numpy.ndarray
        Rotation axis used.
    """
    translated_origin, displacement = transform_displace_set(
        label_points, label_points[piv_id], np.array([0, 0, 0])
    )
    # define an internal axis of orientation
    int_axis = translated_origin[intern_axis_id] - translated_origin[piv_id]
    # get rotation axis
    V = _rotation_axis(int_axis, direction)
    # get angle or rotation in radians
    theta = np.arccos(
        np.clip(
            np.dot(int_axis, direction)
            / (np.linalg.norm(int_axis) * np.linalg.norm(direction)),
            -1,
            1,
        )
    )
    # Rotate pts
    rotated_at_origin = rotate_set(translated_origin, V, theta)
    reoriented, _ = transform_displace_set(
        rotated_at_origin, rotated_at_origin[piv_id], end_point
    )
    return reoriented, V


def transform_displace_set(
    points, external_reference, end_point
):  # previously displace_set_3
    """
    Translate points so that external_reference moves to end_point.

    Returns the translated points and the translation vector.
    """
    # points are the set of points to displace
    # external_reference is the reference point
    # that usually is inside the cloud of points
    ## end_point is where the external_reference will be relocated, so that
    # a translation vector for all points is defined
    transl_vec = end_point - external_reference  # specify the translation vector
    translated = points + transl_vec
    return translated, transl_vec


def rotate_pts_by_vector(pts, current_vector, new_vector, pts_referece_center):
    """Rotate points about a centre so that current_vector turns onto new_vector."""
    translated_origin, displacement = transform_displace_set(
        pts, pts_referece_center, np.array([0, 0, 0])
    )
    # get rotation axis by calculating the cross product of the current axis with new
    ax_of_rot = _rotation_axis(current_vector, new_vector)
    # get angle or rotation in radians
    theta = np.arccos(
        np.clip(
            np.dot(current_vector, new_vector)
            / (np.linalg.norm(current_vector) * np.linalg.norm(new_vector)),
            -1,
            1,
        )
    )
    # Rotate pts
    rotated = rotate_set(translated_origin, ax_of_rot, theta)
    reoriented, _ = transform_displace_set(
        rotated, np.array([0, 0, 0]), pts_referece_center
    )
    return reoriented


# method that takes the epitopes with their corresponding normals
# and takes the labeling entity generated with gen_labeling_entity
def decorate_epitopes_normals(normals_ft_epitopes, labeling_entity, dol:int = None, **kwargs):
    """
    Place a copy of a labelling entity on each epitope.

    labeling_entity is assumed to have the pivot and the axis point as its
    first two points, followed by the emitters; pivot and axis point are
    removed after placement.

    Parameters
    ----------
    normals_ft_epitopes : array-like
        Pair (normals, epitope positions), one entry per epitope.
    labeling_entity : numpy.ndarray
        Pivot, axis point and emitters of the entity.
    dol : float, optional
        Degree of labelling. If given, each probe gets a Poisson number of
        fluorophores with mean dol (all of them if the draw exceeds the
        number available, chosen at random otherwise); probes drawing 0
        are dropped. Default None (all fluorophores kept).

    Returns
    -------
    emitters : numpy.ndarray
        Nx3 positions of the placed emitters.
    normals : list
        Normal of each placed probe.
    """
    labeling_entity_copy = copy.copy(labeling_entity)
    pivot_reference_index = 0
    axis_defining_index = 1
    list_reoriented_points = []
    list_reoriented_points_normals = []
    for repl in range(np.shape(normals_ft_epitopes)[1]):
        new_points, rot_axis = labeling_reorient_set(
            labeling_entity_copy,
            pivot_reference_index,
            axis_defining_index,
            normals_ft_epitopes[0][repl],
            normals_ft_epitopes[1][repl],
        )
        # model degree of labelling: Poisson number of fluorophores per probe
        # (dol <= 0 gives probes without fluorophores)
        if dol is not None:
            int_dol = np.random.poisson(lam=dol) if dol > 0 else 0
            #print(f"DOL = {int_dol}")
            max_emitters = len(new_points)
            if int_dol != 0:
                if int_dol > max_emitters - 2 :
                    # use max value
                    list_reoriented_points.append(new_points)
                    list_reoriented_points_normals.append(normals_ft_epitopes[0][repl])
                else:
                    # take the first two points to keep pivot and axis
                    new_points_dol = copy.copy(new_points[0:2])
                    # then randomly select the rest of the emitters
                    emitter_indices = np.arange(2, max_emitters)
                    selected_emitters = np.random.choice(
                        emitter_indices, size=int_dol, replace=False
                    )
                    for se in selected_emitters:
                        new_points_dol = np.vstack((new_points_dol, new_points[se]))
                    list_reoriented_points.append(new_points_dol)
                    list_reoriented_points_normals.append(normals_ft_epitopes[0][repl])
                    #new_points = new_points[0:(2+int_dol)]
                    #list_reoriented_points.append(new_points)
        else:
            # print(new_points, rot_axis)
            list_reoriented_points.append(new_points)
            list_reoriented_points_normals.append(normals_ft_epitopes[0][repl])
    #print(f"before cleaning: {len(list_reoriented_points)}")
    # cleanup label entities and leave only the true emitters
    cleaned_up_labels = cleanup_labeling_entities(list_reoriented_points)
    return cleaned_up_labels, list_reoriented_points_normals


def cleanup_labeling_entities(labels_on_epitopes):
    """
    Stack the emitters of placed labels, dropping pivot and axis point.

    Each label is assumed to have the pivot and axis point at positions 0
    and 1. Returns an Nx3 array (empty if there are no labels).
    """
    n_epitopes = len(labels_on_epitopes)
    if n_epitopes == 0:
        # e.g. every probe drew 0 fluorophores
        return np.empty((0, 3))
    # print(f"cleaning {n_epitopes}")
    pivot_reference_index = 0
    # prepare the list with the first entity's emitters
    fluorophores_xyz = labels_on_epitopes[pivot_reference_index][
        2:
    ]  # the first two are to be removed
    for i in range(n_epitopes - 1):
        # joining them like this allows for different number of emitters per antibody
        fluorophores_xyz = np.vstack(
            (fluorophores_xyz, labels_on_epitopes[i + 1][2:])
        )  # from i+1 since we already added the first
    return fluorophores_xyz


def planar_rotation(points, points_reference, unitary_vector_of_rotation, theta):
    """ 
    Rotate a set of points around a given rotation axis.

    Parameters
    ----------
    points : Nx3 array
        Array containing the N points to rotate
    points_reference : 1x3 array
        reference point for the set 
    unitary_vector_of_rotation: 1x3 array
        Vector at the origin to define the rotation axis
    theta: float
        Angle for rotation, in radians

    Returns
    -------
    numpy.ndarray
        Rotated points (Nx3).
    """
    translated_origin, displacement = transform_displace_set(
        points, points_reference, np.array([0, 0, 0])
    )
    rotated_at_origin = rotate_set(translated_origin, unitary_vector_of_rotation, theta)
    rotated, _ = transform_displace_set(
        rotated_at_origin, np.array([0, 0, 0]), points_reference
    )
    return rotated
  
def apply_euler_rotation(vector, phi=0, theta=0, psi=0, order = "zyx", reset_orientation=False, **kwargs):
    """
    Rotate vector(s) by Euler angles, in degrees (scipy Rotation).

    phi, theta and psi are the angles about the first, second and third
    axes of order. Lowercase order (default "zyx") gives extrinsic
    rotations: phi about z, theta about y, psi about x.
    reset_orientation is not used. Returns the rotated vector(s).
    """
    combined_R = R.from_euler(order, [phi,theta, psi], degrees=True)
    new_vector = combined_R.apply(vector)
    return new_vector


def photon_limited_lateral_precision(
    photons, psf_sigma_nm, pixelsize_nm, background_photons=0, excess_noise_factor=1
):
    """
    Lateral localisation precision of a single emitter.

    Implements eq. 6 of Mortensen et al. (2010) for least-squares Gaussian
    fitting:

        sigma^2 = F * (sa^2 / N) * (16/9 + 8 pi sa^2 b^2 / (N a^2)),
        with sa^2 = s^2 + a^2 / 12

    where N is photons, s is psf_sigma_nm, a is pixelsize_nm, b^2 is
    background_photons and F is excess_noise_factor.

    Parameters
    ----------
    photons : float
        Photons detected from the emitter (N). Must be positive.
    psf_sigma_nm : float
        Standard deviation of the detection PSF, in nm (s).
    pixelsize_nm : float
        Camera pixel size in sample space, in nm (a).
    background_photons : float, optional
        Background photons per camera pixel (b^2). Default is 0.
    excess_noise_factor : float, optional
        Multiplier of the variance due to the camera: 1 for sCMOS, 2 for
        EMCCD. Default is 1.

    Returns
    -------
    float
        Standard deviation of the lateral localisation error, in nm.

    Raises
    ------
    ValueError
        If photons is not positive.

    References
    ----------
    Mortensen, K. I. et al. Optimized localization analysis for
    single-molecule tracking and super-resolution microscopy. Nat. Methods
    7, 377-381 (2010).
    """
    if photons <= 0:
        raise ValueError(
            "Photon-limited precision needs a positive number of photons "
            f"per localisation, got {photons}"
        )
    sigma_a2 = psf_sigma_nm**2 + pixelsize_nm**2 / 12
    variance = (sigma_a2 / photons) * (
        16 / 9
        + 8 * np.pi * sigma_a2 * background_photons / (photons * pixelsize_nm**2)
    )
    return float(np.sqrt(excess_noise_factor * variance))


def generate_localisations_with_noise(array3d, loc_precision_xy_nm, loc_precision_z_nm, av_loc_per_emitter=1, z_pos=0):
    """
    Draw localisations around each emitter.

    Each emitter gives a Poisson number of localisations with mean
    av_loc_per_emitter. Each localisation is the emitter position plus
    Gaussian noise with standard deviation loc_precision_xy_nm in x and y,
    and loc_precision_z_nm in z.

    Parameters
    ----------
    array3d : numpy.ndarray
        Nx3 array of emitter coordinates, in nm.
    loc_precision_xy_nm : float
        Lateral localisation precision (standard deviation), in nm.
    loc_precision_z_nm : float
        Axial localisation precision (standard deviation), in nm.
    av_loc_per_emitter : float, optional
        Mean number of localisations per emitter. Default is 1.
    z_pos : float, optional
        Not used.

    Returns
    -------
    numpy.ndarray
        Mx3 array of localisation coordinates, in nm.
    """
    locs_i_x_list = []
    locs_i_y_list = []
    locs_i_z_list = []
    for emitter in range(array3d.shape[0]):
        n_locs = np.random.poisson(lam=av_loc_per_emitter)
        locs_i_x = np.random.normal(loc=array3d[emitter][0], scale=loc_precision_xy_nm, size=n_locs)
        locs_i_y = np.random.normal(loc=array3d[emitter][1], scale=loc_precision_xy_nm, size=n_locs)
        locs_i_z = np.random.normal(loc=array3d[emitter][2], scale=loc_precision_z_nm, size=n_locs)
        locs_i_x_list.extend(locs_i_x.tolist())
        locs_i_y_list.extend(locs_i_y.tolist())
        locs_i_z_list.extend(locs_i_z.tolist())
    noisy_locs = np.zeros(shape=(len(locs_i_x_list), 3))
    noisy_locs[:,0] = locs_i_x_list
    noisy_locs[:,1] = locs_i_y_list
    noisy_locs[:,2] = locs_i_z_list
    return noisy_locs