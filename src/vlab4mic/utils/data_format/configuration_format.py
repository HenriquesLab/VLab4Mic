from ..io.yaml_functions import load_yaml
import yaml
import os


def compile_modality_parameters(
    modality_id: list, congifuration_directory, fluo_emissions=None, prints=False
):
    """
    Build the imager parameters of a modality from its configuration file.

    args:
        modality_id: (string) ID of modality; reads
            <congifuration_directory>/modalities/<modality_id>.yaml
        congifuration_directory: (string) Path of configuration settings
        fluo_emissions: (dict, optional) Emission type per fluorophore ID.
            If None, filters and emission are None. Otherwise each fluorophore
            gets its own channel unless the modality defines "filters".
        prints: (bool) Print the channels created.

    returns:
        modality_params: dictionary with filters, psf_params, detector,
            emission, modality (name) and emitters
        mod_pars: the raw modality configuration
    """
    # load modality configuration file
    mode_file = modality_id + ".yaml"
    modality_config_path = os.path.join(
        congifuration_directory, "modalities", mode_file
    )
    mod_pars = load_yaml(modality_config_path)
    # approximate psf stack size
    psf_params = dict(
        stack_source=mod_pars["PSF"]["source"],
        scale=mod_pars["scale"],
        shape=[150, 150, 150],  # arbitrary, ideally should cover the whole PSF
        std_devs=[
            mod_pars["PSF"]["resolution"]["X"] / mod_pars["PSF"]["voxelsize"],
            mod_pars["PSF"]["resolution"]["Y"] / mod_pars["PSF"]["voxelsize"],
            mod_pars["PSF"]["resolution"]["Z"] / mod_pars["PSF"]["voxelsize"],
        ],
        voxelsize=[
            mod_pars["PSF"]["voxelsize"],
            mod_pars["PSF"]["voxelsize"],
            mod_pars["PSF"]["voxelsize"],
        ],
        depth=int(mod_pars["depth"] / mod_pars["PSF"]["voxelsize"]),
    )
    factor_ = 1000  # to match detector params to imager, needs fix
    detector_params = dict(
        scale=1.0e-06,
        pixelsize=mod_pars["detector"]["pixelsize"] / factor_,
        noise_model=dict(
            binomial={"p": mod_pars["detector"]["noise"]["binomial"]},
            gamma={
                "g": mod_pars["detector"]["noise"]["gain"],
                "em_gain": bool(mod_pars["detector"]["noise"].get("em_gain", False)),
            },
            baselevel={"bl": mod_pars["detector"]["noise"]["baselevel"]["mean"]},
            gaussian={
                "sigma": mod_pars["detector"]["noise"]["gaussian"]["standard_dev"]
            },
            conversion={"adu": mod_pars["detector"]["noise"]["ADU"]},
        ),
        noise_order=["binomial", "gamma", "baselevel", "gaussian", "conversion"],
        bits_pixel=32,
        scanning=bool(mod_pars["detector"].get("scanning", False)),
    )
    if "emitters" in mod_pars.keys():
        emitters = mod_pars["emitters"]
    else:
        emitters = None
    # get filters default should be one per channel
    if fluo_emissions is None:
        filter_dictionary = None
        emission_behaviour = None
        modality_name = mod_pars["name"]
        modality_params = dict(
            filters=filter_dictionary,
            psf_params=psf_params,
            detector=detector_params,
            emission=emission_behaviour,  # blinking or constant
            modality=modality_name,
            emitters=emitters
        )
        return modality_params, mod_pars
    else:
        if (
            "filters" not in mod_pars.keys()
        ):  # each fluorophore will be assign and independent channel
            if prints:
                print("Creating channel for each fluorophore")
            ch = 0
            filter_dictionary = dict()
            for fluoname in list(fluo_emissions.keys()):
                if prints:
                    print(fluoname)
                channel_name = "ch" + str(ch)
                fluorophores_in_channel = []
                fluorophores_in_channel.append(
                    fluoname
                )  # this is because a channel can have several fluorophores
                filter_dictionary[channel_name] = fluorophores_in_channel
                ch += 1
        else:
            filter_dictionary = mod_pars["filters"]
        # get emission type from fluorophore
        emission_behaviour = define_emission_behaviour("constant", fluo_emissions)
        print(f"emission for {str(modality_id)} set to {emission_behaviour}")
        # assign modality name
        modality_name = mod_pars["name"]
        modality_params = dict(
            filters=filter_dictionary,
            psf_params=psf_params,
            detector=detector_params,
            emission=emission_behaviour,  # blinking or constant
            modality=modality_name,
            emitters=emitters
        )
        return modality_params, mod_pars


def define_emission_behaviour(mod_emission, fluo_emissions):
    """
    Resolve the emission behaviour from the modality and fluorophore emissions.

    Returns "constant" if mod_emission is "constant"; "blinking" if
    mod_emission is "blinking" and no fluorophore in fluo_emissions is
    "constant" (otherwise "constant"); None for any other mod_emission.
    """
    emission = None
    if mod_emission == "constant":
        emission = "constant"
    elif mod_emission == "blinking":
        emission = "blinking"
        for key, value in fluo_emissions.items():
            if value == "constant":
                emission = "constant"

    return emission


def format_modality_acquisition_params(
    exp_time=0.001,
    noise=True,
    save=False,
    nframes=10,
    channels=[
        "ch0",
    ],
    **kwargs,
):
    """
    Create expected format for acquisition parameters.

    Returns a dict with exp_time, noise, save, nframes and channels; extra
    keyword arguments are ignored.
    """
    mod_acquisition_params = dict(
        exp_time=exp_time, noise=noise, save=save, nframes=nframes, channels=channels
    )
    return mod_acquisition_params


def write_parameters(
    structure=None,
    probes=None,
    virtualsample=None,
    modalities=None,
    acquisition=None,
    writingpath: str = None,
    **kwargs,
):
    """
    Write the simulation parameters to "parameters.yml" in writingpath.

    The five parameter sets are written as separate YAML documents. The
    "field_emitters" and "reference_point" entries are removed from
    virtualsample (in place) first. Nothing is done if writingpath is empty.
    """
    if writingpath:
        virtualsample.pop("field_emitters")
        virtualsample.pop("reference_point")
        saving_path = os.path.join(writingpath, "parameters.yml")
        with open(saving_path, "w") as outfile:
            yaml.dump_all(
                [structure, probes, virtualsample, modalities, acquisition],
                outfile,
                default_flow_style=False,
            )
