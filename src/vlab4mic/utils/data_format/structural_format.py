import numpy as np


def builder_format(
    targets: dict,
    reference_point: np.ndarray,
    scale: float = 1e-10,
    axis: dict = dict(pivot=None, direction=None),
    info: str = "No info",
    **kwargs,
):
    """
    Pack the inputs of a particle (instance) builder into a dictionary.

    targets is a dictionary with at least two keys: "coordinates" and
    "normals". Extra keyword arguments are added as entries.
    """
    instance_builder = dict(
        targets=targets,
        reference_point=reference_point,
        scale=scale,
        axis=axis,
        info=info,
    )
    for key, value in kwargs.items():
        instance_builder[key] = value
    return instance_builder


def label_builder_format(
    label_id,
    fluorophore_id,
    labelling_efficiency=1,
    target_info=None,
    as_linker=False,
    enable_wobble=False,
    wobble_theta = None,
    **kwargs,
):
    """
    Pack the parameters of a label into a dictionary.

    If target_info is empty, only label_id, fluorophore_id and
    labelling_efficiency are kept; otherwise target_info, as_linker,
    enable_wobble, wobble_theta and any extra keyword arguments are added.
    """
    if target_info:
        label_info = dict(
            label_id=label_id,
            fluorophore_id=fluorophore_id,
            labelling_efficiency=labelling_efficiency,
            target_info=target_info,
            as_linker=as_linker,
            enable_wobble=enable_wobble,
            wobble_theta=wobble_theta
        )
        for key, val in kwargs.items():
            label_info[key] = val
    else:
        label_info = dict(
            label_id=label_id,
            fluorophore_id=fluorophore_id,
            labelling_efficiency=labelling_efficiency,
        )
    return label_info


def struct_params_format(struct_ID=None, title=None, labels=list(["<None>"])):
    """Return the structure parameters as a dict with keys id, title and labels."""
    structure_params = dict(id=struct_ID, title=title, labels=labels)
    return structure_params
