import numpy as np
import matplotlib.pyplot as plt
from datetime import datetime
import math
import os
import copy
import yaml
import warnings
from ..utils.io.yaml_functions import load_yaml

# from .psf.image_psf import load_psf
from ..utils.transform.datatype import *

from ..utils.transform import image_convolution as conv
from .psfs import elliptical_gaussian_3sigmas

from ..utils.io.text import write_txt
from ..utils.io.tiff import write_tif
from ..utils.data_format.visualisation import format_coordinates
from ..utils.visualisation.matplotlib_plots import add_ax_scatter
from ..utils.transform.noise import add_image_noise
from ..utils.transform import points_transforms


class Imager:
    # Optical params
    def __init__(self):
        """
        Initialize the Imager object with default ROI and imaging parameters.
        """
        self.roi_params = {}
        self.roi_params["scale"] = 1e-6
        self.roi_params["reference_point"] = [0, 0]  # center of the imagexy
        self.roi_params["dimension_sizes"] = [1, 1, 1]  # size of the ROI
        self.roi_params["focus_plane"] = 0.0
        self.roi_params["plot_spacing"] = 0.1
        self.roi_params["ranges"] = []
        self.modalities = dict()

        self.field = {}
        self.field["reference_point"] = None
        self.fluorophore_params = (
            dict()
        )  # contain its photophysical parameters such as excitation and emission
        self.emitters_by_fluorophore = dict()
        self.emitters_by_channel = dict()
        self.writing_dir = ""
        self.identifier = ""

    def set_experiment_name(self, name: str):
        """
        Set the experiment identifier for the imager.

        Parameters
        ----------
        name : str
            Name or identifier for the experiment.
        """
        self.identifier = name

    def set_roi_from_file(self, roi_yaml: str):
        """
        Set ROI parameters from a YAML configuration file.

        Parameters
        ----------
        roi_yaml : str
            Path to the YAML file containing ROI parameters.
        """
        with open(roi_yaml, "r") as f:
            roi_p = yaml.safe_load(f)
        self.set_roi_params(**roi_p)

    # methods to get and set roi params
    def set_roi_params(self, **kwargs):
        """
        Set ROI parameters from keyword arguments.

        Parameters
        ----------
        **kwargs
            ROI parameter names and values.
        """
        if kwargs is not None:
            for key, value in kwargs.items():
                self.roi_params[key] = value
            self._calculate_roi_ranges()

    def _calculate_roi_ranges(self):
        dimensions = self.get_roi_params("dimension_sizes")
        reference_xy = self.get_roi_params("reference_point")
        referencez = self.get_roi_params("focus_plane")
        xrange = [
            (reference_xy[0] - (dimensions[0] / 2)),
            (reference_xy[0] + (dimensions[0] / 2)),
        ]
        yrange = [
            (reference_xy[1] - (dimensions[1] / 2)),
            (reference_xy[1] + (dimensions[1] / 2)),
        ]
        zrange = [
            (referencez - (dimensions[2] / 2)),
            (referencez + (dimensions[2] / 2)),
        ]
        self.roi_params["ranges"] = [xrange, yrange, zrange]

    def get_absolute_reference_point(self):
        """
        Get the absolute reference point in 3D (including focus plane).

        Returns
        -------
        numpy.ndarray
            Array of shape (1, 3) with the absolute reference point.
        """
        focus_plane = self.get_roi_params("focus_plane")
        ref_pt = self.get_roi_params("reference_point")
        ref_pt.append(focus_plane)
        # print(ref_pt)
        return np.array(ref_pt).reshape((1, 3))

    def set_focus(self, focus: float):
        """
        Set the focus plane position.

        Parameters
        ----------
        focus : float
            Z position of the focus plane.
        """
        self.roi_params["focus_plane"] = focus
        self._calculate_roi_ranges()

    def set_roi_position(self, x, y):
        """
        Set the (x, y) position of the ROI reference point.

        Parameters
        ----------
        x : float
            X coordinate.
        y : float
            Y coordinate.
        """
        self.roi_params["reference_point"] = [x, y]
        self._calculate_roi_ranges()

    def set_roi_sizes(self, x, y):
        """
        Set the size of the ROI in the x and y dimensions.

        Parameters
        ----------
        x : float
            Size in the x dimension.
        y : float
            Size in the y dimension.
        """
        self.roi_params["dimension_sizes"][0] = x
        self.roi_params["dimension_sizes"][1] = y
        self._calculate_roi_ranges()
        self._adjust_modalities_imsizes()

    def get_roi_params(self, parameter: str):
        """
        Get a copy of a specific ROI parameter.

        Parameters
        ----------
        parameter : str
            Name of the ROI parameter.

        Returns
        -------
        Any
            Value of the requested ROI parameter.
        """
        return copy.copy(self.roi_params[parameter])

    def import_field(
        self,
        field_emitters: dict,
        field_scale: float,
        plotting_params: dict,
        reference_point=None,
        field_sizes=None,
        particle_positions=None,
        particle_size=None,
        **kwargs,
    ):
        """
        Import an emitter field, rescaled to the imager scale.

        Coordinates are multiplied by field_scale / ROI scale. The ROI is
        resized to the field size, recentred laterally on the field
        reference point, and the focus is set to its z.

        Parameters
        ----------
        field_emitters : dict
            Emitter coordinates (Nx3) by fluorophore.
        field_scale : float
            Scale of the field coordinates, in metres.
        plotting_params : dict
            Plotting parameters for emitters, by fluorophore.
        reference_point : array-like
            Reference point (x, y, z) of the field. Required.
        field_sizes : array-like
            Size of the field in each dimension. Required.
        particle_positions : array-like
            Particle positions, used for masks. Required.
        particle_size : float, optional
            Particle size. Default None (stored as 0).
        **kwargs
            Not used.
        """
        if field_scale == self.get_roi_params("scale"):
            print(
                "FOV scale and current scale are the same. No scaling performed"
            )
            scaling_factor = 1
        else:
            scaling_factor = field_scale / self.get_roi_params("scale")
            # print(f"scaling factor set to {scaling_factor}")
        self.set_roi_sizes(
            field_sizes[0] * scaling_factor, field_sizes[1] * scaling_factor
        )
        self.field["reference_point"] = reference_point * scaling_factor
        self.recenter_roi()
        self.set_focus(self.field["reference_point"][2])
        for fluoname, emitters in field_emitters.items():
            self.emitters_by_fluorophore[fluoname] = emitters * scaling_factor
        self.plotting_params = plotting_params
        self.particle_positions = particle_positions * scaling_factor
        if particle_size is not None:
            self.particle_size = particle_size * scaling_factor
        else:
            self.particle_size = 0

    def recenter_roi(self):
        """
        Recenter the ROI laterally based on the field's reference point.

        Only the XY reference point is updated; the focus plane (Z) is left
        unchanged so that a prior ``set_focus()`` call is not silently undone.
        """
        field_xyz = self.field["reference_point"]
        # print(field_xyz)
        self.set_roi_position(field_xyz[0], field_xyz[1])

    # fluorophore parameters
    def set_fluorophores_from_file(self, fluo_params: str):
        """
        Set fluorophore parameters from a YAML configuration file.

        Parameters
        ----------
        fluo_params : str
            Path to the YAML file containing fluorophore parameters.
        """
        fluo_p = load_yaml(fluo_params)
        self.set_fluorophores_params(**fluo_p)

    def set_fluorophores_params(
        self,
        identifier: str,
        photon_yield: int,
        emission: str,
        blinking_rates: dict,
        **kwargs,
    ):
        """
        Set parameters for a fluorophore.

        Parameters
        ----------
        identifier : str
            Name or ID of the fluorophore.
        photon_yield : int
            Number of photons emitted per second.
        emission : str
            Emission type ("constant"; "blinking" is not available).
        blinking_rates : dict
            Blinking parameters, passed to set_3state_blinking_params.
        **kwargs
            photobleaching_rate : float, optional
                Photobleaching rate per frame (see
                _generate_constant_emission_modality). Default is 0.
            plotcolour : str, optional
                Colour for plots.
        """
        fluoname = identifier
        # print(fluo)
        if "plotcolour" in kwargs.keys():
            fluo_color = kwargs["plotcolour"]
        else:
            fluo_color = "blue"
        photons_per_second = photon_yield
        self.fluorophore_params[fluoname] = dict(
            photons_per_second=photons_per_second,
            emission=emission,
            blinking=dict(),
            plotcolour=fluo_color,
            photobleaching_rate=float(kwargs.get("photobleaching_rate") or 0.0),
        )
        self.set_3state_blinking_params(fluoname, **blinking_rates)

    # self.set_3state_blinking_params()

    def set_fluorophore_photobleaching_rate(self, fluorophore_name, rate):
        """
        Set the photobleaching rate of a fluorophore.

        Parameters
        ----------
        fluorophore_name : str
            Name of the fluorophore.
        rate : float
            Photobleaching rate per frame (k): each emitter survives an
            exponentially distributed number of frames with mean 1/k, so the
            expected signal in frame f is exp(-k f) of the first frame.
            0 disables photobleaching.

        Returns
        -------
        None
        """
        self.fluorophore_params[fluorophore_name]["photobleaching_rate"] = float(rate)

    def set_fluorophore_photons_per_second(
        self, fluorophore_name, photon_yield
    ):
        """
        Set the photon yield for a fluorophore.

        Parameters
        ----------
        fluorophore_name : str
            Name of the fluorophore.
        photon_yield : int
            Number of photons per second.
        """
        self.fluorophore_params[fluorophore_name][
            "photons_per_second"
        ] = photon_yield

    def set_3state_blinking_params(
        self,
        fluorophore_name,
        kon,
        koff,
        kbleach,
        initial_state,
        photons_per_blink,
        **kwargs,
    ):
        """
        Set three-state blinking parameters for a fluorophore.

        Parameters
        ----------
        fluorophore_name : str
            Name of the fluorophore.
        kon : float
            On rate.
        koff : float
            Off rate.
        kbleach : float
            Bleaching rate.
        initial_state : int
            Initial state.
        photons_per_blink : float
            Photons emitted per blink.
        **kwargs
            Additional keyword arguments.
        """
        blink_dictionary = dict(
            kon=kon,
            koff=koff,
            kbleach=kbleach,
            initial_state=initial_state,
            photons_per_blink=photons_per_blink,
        )
        self.fluorophore_params[fluorophore_name]["blinking"] = dict(
            blink_dictionary
        )

    # modality module
    def set_imaging_modality_from_file(self, modality_file: str):
        """
        Set imaging modality parameters from a YAML configuration file.

        Parameters
        ----------
        modality_file : str
            Path to the YAML file containing modality parameters.
        """
        with open(modality_file, "r") as f:
            modality_p = yaml.safe_load(f)
        self.set_imaging_modality(**modality_p)

    def set_imaging_modality(
        self,
        filters: dict,
        psf_params: dict,
        detector: dict,
        emission="constant",
        modality: str = "modality1",
        emitters: dict = None,
        prints=False,
        **kwargs,
    ):
        """
        Set parameters for an imaging modality.

        Parameters
        ----------
        filters : dict
            Filter/channel configuration.
        psf_params : dict
            PSF parameters.
        detector : dict
            Detector parameters.
        emission : str, optional
            Emission type. Default is "constant".
        modality : str, optional
            Name of the modality. Default is "modality1".
        emitters : dict, optional
            Localisation parameters, passed to _set_emitter_params
            (lateral_precision, axial_precision, nlocalisations,
            precision_model, rendering_kernel_nm, ...). Default None (no
            localisations).
        prints : bool, optional
            If True, print debug information.
        **kwargs
            Not used.
        """
        self._create_modality(modality)
        self._set_modality_channels(modality, filters, prints=prints)
        self._set_modality_emission(modality, emission)
        self._set_modality_psf(modality, **psf_params, prints=prints)
        self._set_modality_detector(modality, **detector)
        if emitters is not None:
            self._set_emitter_params(modality, **emitters)
        else:
            self._set_emitter_params(modality)

    def _set_emitter_params(
        self,
        modality: str,
        lateral_precision=None,
        axial_precision=None,
        nlocalisations=None,
        **kwargs,
    ):
        """
        Set how emitters are turned into localisations for a modality.

        If lateral_precision (or a photon-limited precision model) and
        nlocalisations are set, generate_imaging replaces each emitter by
        localisations drawn around it. Otherwise emitters are imaged as
        they are.

        Parameters
        ----------
        modality : str
            Name of the modality.
        lateral_precision : float, optional
            Lateral localisation precision (standard deviation), in nm.
            Used when precision_model is "fixed".
        axial_precision : float, optional
            Axial localisation precision (standard deviation), in nm.
            Used when precision_model is "fixed".
        nlocalisations : float, optional
            Mean number of localisations per emitter.
        **kwargs
            rendering_kernel_nm : float or "precision"
                Standard deviation (nm) of the Gaussian used to render
                localisations; "precision" uses the lateral localisation
                precision, 0 renders a histogram. See get_rendering_kernel.
            precision_model : str
                "fixed" (default) or "photon_limited".
            detection_psf_sigma_nm, camera_pixelsize_nm,
            background_photons, excess_noise_factor,
            axial_precision_ratio : float
                Parameters of the "photon_limited" model. See
                get_localisation_precision.
        """
        self.modalities[modality]["emitters"] = dict(kwargs)
        if lateral_precision is not None:
            self.modalities[modality]["emitters"][
                "lateral_precision"
            ] = lateral_precision
        else:
            self.modalities[modality]["emitters"]["lateral_precision"] = None
        if axial_precision is not None:
            self.modalities[modality]["emitters"][
                "axial_precision"
            ] = axial_precision
        else:
            self.modalities[modality]["emitters"]["axial_precision"] = None
        if nlocalisations is not None:
            self.modalities[modality]["emitters"][
                "nlocalisations"
            ] = nlocalisations
        else:
            self.modalities[modality]["emitters"]["nlocalisations"] = None

    def get_photon_exposure(self, modality, exp_time):
        """
        Time each emitter emits towards the detector in one frame.

        For camera-based modalities this is the exposure time. For
        point-scanning modalities (detector "scanning": true), exp_time is
        the pixel dwell time, and an emitter is excited while the beam
        scans its PSF footprint, about 2 pi sx sy / pixel^2 pixels, where
        sx, sy are the lateral PSF standard deviations; the emission time is
        the dwell time times this number of pixels (at least one pixel).

        Parameters
        ----------
        modality : str
            Name of the modality.
        exp_time : float
            Exposure time per frame (camera) or pixel dwell time
            (scanning), in seconds.

        Returns
        -------
        float
            Emission time per frame, in seconds.
        """
        detector = self.modalities[modality]["detector"]
        if not detector.get("scanning", False):
            return exp_time
        psf = self.modalities[modality]["psf"]
        sigma_x = psf["std_devs"][0] * psf["voxelsize"][0]
        sigma_y = psf["std_devs"][1] * psf["voxelsize"][1]
        # detector pixel size is stored in micrometres
        pixel_nm = detector["pixelsize"] * 1000
        footprint = max(1.0, 2 * np.pi * sigma_x * sigma_y / pixel_nm**2)
        return exp_time * footprint

    @staticmethod
    def _note_default(record, modality, key, value, reason="not set"):
        """Warn that a parameter falls back to a default and log it in record."""
        warnings.warn(
            f"{modality}: '{key}' {reason}; using {value!r}", stacklevel=3
        )
        if record is not None:
            record.setdefault("defaults_used", {})[key] = value

    @staticmethod
    def _note(record, modality, message):
        """Warn about a computation that is skipped and log it in record."""
        warnings.warn(f"{modality}: {message}", stacklevel=3)
        if record is not None:
            record.setdefault("notes", []).append(message)

    @classmethod
    def _record_rendering(cls, record, modality, render_record, convolution_type):
        """
        Log in record whether localisations went through the rendering Gaussian.

        render_record holds one bool per frame (see
        image_convolution.frame_by_volume_convolution). It stays empty when
        the convolution type does not render localisations.
        """
        params = record.setdefault("parameters", {})
        filtered = int(sum(render_record))
        unfiltered = len(render_record) - filtered
        params["rendering_filtered_frames"] = filtered
        params["rendering_unfiltered_frames"] = unfiltered
        if not render_record:
            params["rendering_filter_applied"] = False
            cls._note(
                record, modality,
                f"convolution_type '{convolution_type}' does not render "
                "localisations; Gaussian filter not applied",
            )
            return
        if unfiltered == 0:
            params["rendering_filter_applied"] = True
            return
        params["rendering_filter_applied"] = "partial" if filtered else False
        if not params.get("rendering_kernel_nm"):
            cls._note(
                record, modality,
                "rendering kernel is 0; localisations rendered as a histogram "
                "(no Gaussian filter)",
            )
        else:
            cls._note(
                record, modality,
                f"{unfiltered} of {len(render_record)} frames had no photons; "
                "intensity voxel left unchanged (no Gaussian filter)",
            )

    def get_rendering_kernel(self, modality, lateral_precision=None, record=None):
        """
        Lateral rendering kernel for localisations of a modality.

        Localisations are displaced once by the localisation precision and
        then rendered with a lateral Gaussian of this standard deviation,
        without convolution with the modality PSF.

        Parameters
        ----------
        modality : str
            Name of the modality.
        lateral_precision : float, optional
            Lateral localisation precision of the acquisition (nm), used
            when rendering_kernel_nm is "precision".
        record : dict, optional
            If given, the resolved kernel and any default used are stored
            in it.

        Returns
        -------
        float
            Standard deviation of the rendering kernel, in nm. With
            rendering_kernel_nm "precision" (SMLM configuration default) it
            is the lateral localisation precision, as in the common practice
            of rendering each localisation as a Gaussian of its uncertainty;
            0 renders a histogram of localisations. If rendering_kernel_nm is
            not set, or is "precision" without a lateral precision, 0 is
            used.

        Raises
        ------
        ValueError
            If rendering_kernel_nm is a string other than "precision".
        """
        kernel = self.modalities[modality]["emitters"].get("rendering_kernel_nm")
        if kernel is None:
            self._note_default(record, modality, "rendering_kernel_nm", 0.0)
            value = 0.0
        elif isinstance(kernel, str):
            if kernel.lower() != "precision":
                raise ValueError(
                    f"rendering_kernel_nm must be a number or 'precision', got {kernel!r}"
                )
            if lateral_precision is None:
                self._note_default(
                    record, modality, "rendering_kernel_nm", 0.0,
                    reason="is 'precision' but no lateral precision is available",
                )
                value = 0.0
            else:
                value = float(lateral_precision)
        else:
            value = float(kernel)
        if record is not None:
            record.setdefault("parameters", {})["rendering_kernel_nm"] = value
        return value

    def get_localisation_precision(self, modality, fluo, exp_time, record=None):
        """
        Lateral and axial localisation precision for a modality.

        With precision_model "fixed" (default), returns the lateral_precision
        and axial_precision set for the modality.

        With precision_model "photon_limited", the lateral precision follows
        from the mean photons per localisation (fluorophore
        photons_per_second times the emission time from
        get_photon_exposure) through
        points_transforms.photon_limited_lateral_precision, using the
        modality's detection_psf_sigma_nm, camera_pixelsize_nm,
        background_photons (default 0) and excess_noise_factor (default 1).
        The axial precision is the lateral precision times
        axial_precision_ratio (default 1). With no photons (exp_time or
        photon rate of 0), both precisions are None and a note is logged,
        so no localisations are generated.

        Parameters
        ----------
        modality : str
            Name of the modality.
        fluo : str
            Name of the fluorophore.
        exp_time : float
            Exposure time per frame (camera) or pixel dwell time
            (scanning), in seconds.
        record : dict, optional
            If given, the parameters used are stored under "parameters",
            defaults taken for missing ones under "defaults_used", and
            skipped computations under "notes".

        Returns
        -------
        lateral : float or None
            Lateral localisation precision (standard deviation), in nm.
        axial : float or None
            Axial localisation precision (standard deviation), in nm.

        Raises
        ------
        ValueError
            If precision_model is unknown, or if the photon-limited model
            lacks detection_psf_sigma_nm or camera_pixelsize_nm.
        """
        emitters = self.modalities[modality]["emitters"]
        model = emitters.get("precision_model")
        if model is None:
            model = "fixed"
            self._note_default(record, modality, "precision_model", model)
        params = {} if record is None else record.setdefault("parameters", {})
        params["precision_model"] = model
        if model == "fixed":
            lateral = emitters["lateral_precision"]
            axial = emitters["axial_precision"]
        elif model == "photon_limited":
            for key in ("detection_psf_sigma_nm", "camera_pixelsize_nm"):
                if emitters.get(key) is None:
                    raise ValueError(
                        f"{modality}: precision_model 'photon_limited' needs '{key}'"
                    )
            resolved = {}
            for key, default in (
                ("background_photons", 0),
                ("excess_noise_factor", 1),
                ("axial_precision_ratio", 1),
            ):
                if emitters.get(key) is None:
                    self._note_default(record, modality, key, default)
                    resolved[key] = default
                else:
                    resolved[key] = emitters[key]
            photons = (
                self.fluorophore_params[fluo]["photons_per_second"]
                * self.get_photon_exposure(modality, exp_time)
            )
            params.update(
                detection_psf_sigma_nm=emitters["detection_psf_sigma_nm"],
                camera_pixelsize_nm=emitters["camera_pixelsize_nm"],
                photons_per_localisation=float(photons),
                **resolved,
            )
            if photons <= 0:
                # no photons (e.g. noise-only images): no localisations
                self._note(
                    record, modality,
                    "no photons per localisation; localisations are not generated",
                )
                lateral, axial = None, None
            else:
                lateral = points_transforms.photon_limited_lateral_precision(
                    photons,
                    psf_sigma_nm=emitters["detection_psf_sigma_nm"],
                    pixelsize_nm=emitters["camera_pixelsize_nm"],
                    background_photons=resolved["background_photons"],
                    excess_noise_factor=resolved["excess_noise_factor"],
                )
                axial = lateral * resolved["axial_precision_ratio"]
        else:
            raise ValueError(
                f"Unknown precision_model '{model}' for modality {modality}. "
                "Use 'fixed' or 'photon_limited'."
            )
        params["lateral_precision_nm"] = lateral
        params["axial_precision_nm"] = axial
        return lateral, axial

    def _create_modality(self, modality: str):
        self.modalities[modality] = dict(
            filters=None, detector=None, psf=None, emission=None, emitters=None
        )

    def _set_modality_channels(
        self, modality, fluorophores_in_channel, prints=False
    ):
        if fluorophores_in_channel is None:
            if prints:
                print("Creating channel for each fluorophore")
            ch = 0
            filter_dictionary = dict()
            for fluoname in list(self.emitters_by_fluorophore.keys()):
                if prints:
                    print(fluoname)
                channel_name = "ch" + str(ch)
                fluorophores_in_channel = []
                fluorophores_in_channel.append(
                    fluoname
                )  # this is because a channel can have several fluorophores
                filter_dictionary[channel_name] = fluorophores_in_channel
                ch += 1
            self.modalities[modality]["filters"] = filter_dictionary
        else:
            self.modalities[modality]["filters"] = fluorophores_in_channel

    def _set_modality_psf(
        self,
        modality: str,
        stack_source: str = "generate",
        prints=False,
        **kwargs,
    ):
        if stack_source == "generate":
            psf_stack, convolution_type = self._generate_analytical_PSF_stack(
                **kwargs, prints=prints
            )
            focus_plane = int((psf_stack.shape)[2] / 2)
            # print(f"focus plane: {focus_plane}")
        else:
            if prints:
                print(f"Loading PSF from file path: {stack_source}")
            psf_stack, convolution_type = self._load_PSF_from_file(
                stack_source, **kwargs
            )
            focus_plane = int(
                (psf_stack.shape)[2] / 2
            )  # this will be changed if the parameter is defined
        # initialising the psf parameters
        self.modalities[modality]["psf"] = dict(
            psf_stack=psf_stack,
            convolution_type=convolution_type,
            focus_plane=focus_plane,
        )
        for key, value in kwargs.items():
            self.modalities[modality]["psf"][key] = value
        # define the psf depth
        if "depth" not in self.modalities[modality]["psf"]:
            depth_default = int((psf_stack.shape)[2] / 2)
            if prints:
                print("No depth parameter found for psf, assigning default")
            self.modalities[modality]["psf"]["depth"] = depth_default

    def _set_modality_emission(self, modality, emission):
        self.modalities[modality]["emission"] = emission

    def _set_modality_detector(
        self,
        modality,
        image_size=[],  # deprecated, image size will only be taken from ROI
        pixelsize=None,
        bits_pixel=None,
        noise_model=None,
        noise_order=None,
        scanning=False,
        **kwargs,
    ):
        """
        Set detector parameters: pixel size, bit depth, noise model and
        order (defaults from _gen_default_noise_model), and the image size
        from the ROI. image_size is deprecated and ignored.

        scanning: if True, the modality is a point-scanning method and the
        exposure time is the pixel dwell time (see get_photon_exposure).
        """
        # image_size_ROI = self.get_roi_params("dimension_sizes")[0:2]
        modality_imsize = self._calculate_imsize_from_ROIranges(pixelsize)
        # print(f"image_size calculated: {modality_imsize} ")
        noise_model_0, noise_order_0 = self._gen_default_noise_model()
        self.modalities[modality]["detector"] = dict(
            image_size=[],
            pixelsize=pixelsize,
            bits_pixel=bits_pixel,
            noise_model=noise_model_0,
            noise_order=noise_order_0,
            scanning=bool(scanning),
        )
        if noise_order is not None:
            self.set_noise_order(modality, noise_order)
        if noise_model is not None:
            for noise_t, params in noise_model.items():
                self.set_noise_model_param(modality, noise_t, params)
        self._set_image_size(modality, modality_imsize)

    def _calculate_imsize_from_ROIranges(
        self, mod_pixelsize
    ):  # There should be specified the scale of the pixelsize of modality
        roi_scale = self.get_roi_params("scale")
        xrange = self.get_roi_params("ranges")[0]
        yrange = self.get_roi_params("ranges")[1]
        xsize = int((xrange[1] - xrange[0]) / mod_pixelsize)
        ysize = int((yrange[1] - yrange[0]) / mod_pixelsize)
        imsize = [xsize, ysize]
        return imsize

    def _adjust_modalities_imsizes(self):
        for mod in self.modalities.keys():
            # print(f"adjusting imsize for {mod}")
            mode_pixelsize = self.modalities[mod]["detector"]["pixelsize"]
            modality_imsize = self._calculate_imsize_from_ROIranges(
                mode_pixelsize
            )
            # print(f"image_size calculated: {modality_imsize} ")
            self._set_image_size(mod, modality_imsize)

    def set_noise_order(self, modality, noise_order: list):
        """
        Set the order in which noise types are applied for a modality.

        Parameters
        ----------
        modality : str
            Name of the modality.
        noise_order : list of str
            List specifying the order of noise types.
        """
        self.modalities[modality]["detector"]["noise_order"] = noise_order
        # print(f"Noise order set as: {noise_order}")

    def set_noise_model_param(self, modality, noise_type, params: dict):
        """
        Set parameters for a specific noise type in a modality.

        Parameters
        ----------
        modality : str
            Name of the modality.
        noise_type : str
            Type of noise.
        params : dict
            Parameters for the noise type.
        """
        self.modalities[modality]["detector"]["noise_model"][
            noise_type
        ] = params
        # print(f"Noise model set as: {noise_type} with params {params}")

    def _gen_default_noise_model(self):
        noise_model = dict(
            binomial={"p": 1},
            gamma={"g": 1},
            gaussian={"sigma": 1},
            poisson={"mock": None},
            conversion={"adu": 1},
            baselevel={"bl": 1},
        )
        noise_order = ["baselevel", "gaussian", "conversion"]
        return noise_model, noise_order

    def _set_image_size(self, modality, imsize):
        # adjust ROI size
        self.modalities[modality]["detector"]["image_size"] = imsize

    # generate and load PSFs
    def _generate_analytical_PSF_stack(
        self, shape=[24, 24, 24], std_devs=[1, 1, 1], prints=False, **kwargs
    ):
        """
        Generate an elliptical 3D Gaussian PSF, normalised to sum 1.

        shape: in voxels.
        std_devs: standard deviation per dimension, in voxels.
        Returns the PSF stack and the convolution type "3Dvolume".
        """
        if prints:
            print(
                f"Generating unitary analytical PSF stack with shape {shape} "
                f"and standard deviations {std_devs}"
            )
        psf_stack = elliptical_gaussian_3sigmas(shape=shape, std_devs=std_devs)
        convolution_type = "3Dvolume"
        return psf_stack, convolution_type

    def _load_PSF_from_file(
        self, path: str, transpose=None, unitary=None, **kwargs
    ):
        raise NotImplementedError(
            "Loading a PSF from file is not yet implemented. "
            "Set 'source: generate' in your modality configuration to use "
            "an analytically generated PSF instead."
        )

    # Imaging methods
    def generate_imaging(
        self,
        modality=None,
        channels: list = [
            "ch0",
        ],
        nframes=1,
        nbeads=0,
        save=False,
        noise=False,
        exp_time=0.001,
        masks=False,
        **kwargs,
    ):
        """
        Simulate an image sequence of the virtual sample with a modality.

        For each channel and each fluorophore it captures, this method:

        1. Takes the emitters within the ROI.
        2. Draws the photons each emitter emits per frame, from the
           fluorophore photon rate and exp_time (see
           calculate_photons_per_frame).
        3. For localisation-based modalities (precision and number of
           localisations set), replaces each emitter with localisations
           drawn around it, with the precision given by
           get_localisation_precision, and draws photons for each
           localisation the same way.
        4. Convolves the emitters with the modality PSF, or renders the
           localisations with a lateral Gaussian (see get_rendering_kernel),
           and adds the fluorophore signals of the channel.
        5. Adds detector noise if noise is True, except for channels where
           every fluorophore is rendered as localisations: such images are
           reconstructions, whose photon noise is in the localisation
           precision. Bead images still get detector noise.

        The record of each fluorophore (see get_positions) stores whether
        the rendering Gaussian was applied ("rendering_filter_applied":
        True, False or "partial", with the number of filtered and
        unfiltered frames) and whether detector noise was added
        ("detector_noise_applied").

        Parameters
        ----------
        modality : str, optional
            Name of the modality. Default is the first modality added.
        channels : list of str, optional
            Channels to simulate. Default is ["ch0"].
        nframes : int, optional
            Number of frames. Default is 1.
        nbeads : int, optional
            Number of beads to simulate alongside the sample. Default is 0.
        save : bool, optional
            Write to the writing directory the emitter (and localisation)
            positions as ThunderSTORM-style CSV (see write_positions) and the
            images as TIFF, per fluorophore before noise and per channel
            after it. Default is False.
        noise : bool, optional
            Add detector noise. Default is False.
        exp_time : float, optional
            Exposure time per frame, in seconds; for point-scanning
            modalities, the pixel dwell time (see get_photon_exposure).
            Default is 0.001.
        masks : bool or str, optional
            If set, image the particle positions as a binary mask instead of
            the emitters, without noise. Default is False.
        **kwargs
            convolution_type : str, optional
                Overrides the modality convolution type. "raw_volume" and
                "raw_volume_activation" return, per frame, the 3D volume
                before projection (convolved, or only voxelised), keyed by
                the convolution type instead of the channel, with None as
                the noiseless output.

        Returns
        -------
        output_per_channel : dict
            Images per channel, with noise if noise is True.
        beads_per_channel : dict
            Bead images per channel (None if not simulated).
        output_per_channel_noiseless : dict
            Images per channel without noise.
        beads_per_channel_noiseless : dict
            Bead images per channel without noise.
        """
        if modality is None:
            modality = list(self.modalities.keys())[0]
        # get fluorophores to simulate
        print(
            f"Simulating imaging from modality: {modality} in channel {channels}"
        )
        output_per_channel = dict()
        output_per_channel_noiseless = dict()
        # positions used for this acquisition, per channel and fluorophore
        if not hasattr(self, "last_positions"):
            self.last_positions = dict()
        self.last_positions[modality] = dict()
        beads_per_channel = dict()
        beads_per_channel_noiseless = dict()
        for ch in channels:
            if ch not in self.modalities[modality]["filters"].keys():
                raise ValueError(
                    f"Channel {ch} not found in modality {modality} filters"
                )
            else:
                fluonames = list(self.modalities[modality]["filters"][ch])
                # prepare a dictionary that contains the emitters per channel defined
                output_per_fluoname = dict()
                # fluorophores of the channel rendered as localisations
                rendered_fluos = []
                writing_notes = (
                    self.identifier + "_" + str(modality) + "_" + str(ch) + "_"
                )
                for (
                    fluo
                ) in (
                    fluonames
                ):  # a channel could capture multiple fluorophores
                    # print(fluo)
                    writing_notes_fluo = writing_notes + str(fluo)
                    if masks:
                        emitters = self.get_emitters_in_ROI(fluo, masks=masks)
                    else:
                        emitters = self.get_emitters_in_ROI(fluo)
                    n_emitters = emitters.shape[0]
                    # per frame: was the rendering Gaussian applied
                    render_record = None
                    positions_record = dict(
                        emitters=np.empty((0, 3)),
                        emitter_photons=np.empty(0),
                        localisations=None,
                        localisation_photons=None,
                        localisation_uncertainty=None,
                        # parameters used, config keys filled by a default,
                        # and computations that were skipped
                        parameters=dict(exp_time=exp_time, nframes=nframes),
                        defaults_used={},
                        notes=[],
                    )
                    if n_emitters < 1:
                        no_emitters = True
                        # if no emitter is in range, an image with noise should be generated
                        emitters = np.array(
                            [
                                [0, 0, 0],
                            ]
                        )
                        photons_frames = np.repeat(0, nframes).reshape(
                            (1, nframes)
                        )
                        emission_notes = "None"
                        print(f"photons should be zero: {photons_frames}")
                        field_data, psf_data = (
                            self._homogenise_scales4convolution_modality(
                                modality, emitters, photons_frames
                            )
                        )

                    else:
                        no_emitters = False
                        # adjust the absolute XY positions to the ROI dimensions
                        emitters[:, 0] = (
                            emitters[:, 0] - self.roi_params["ranges"][0][0]
                        )
                        emitters[:, 1] = (
                            emitters[:, 1] - self.roi_params["ranges"][1][0]
                        )
                        photons_frames, emission_notes = (
                            self.calculate_photons_per_frame(
                                modality, fluo, n_emitters, nframes, exp_time
                            )
                        )
                        field_data, psf_data = (
                            self._homogenise_scales4convolution_modality(
                                modality, emitters, photons_frames
                            )
                        )
                        # true emitter positions (nm, ROI origin) and photons
                        positions_record["emitters"] = np.array(
                            field_data["field_coordinates"], dtype=float
                        )
                        positions_record["emitter_photons"] = np.asarray(
                            photons_frames
                        ).sum(axis=1)
                        # check for parameters for localisation generation
                        loc_precision_xy_nm, loc_precision_z_nm = (
                            self.get_localisation_precision(
                                modality, fluo, exp_time, record=positions_record
                            )
                        )
                        av_loc_per_emitter = self.modalities[modality][
                            "emitters"
                        ]["nlocalisations"]
                        positions_record["parameters"][
                            "nlocalisations"
                        ] = av_loc_per_emitter
                        if (loc_precision_xy_nm is None) != (
                            av_loc_per_emitter is None
                        ):
                            missing = (
                                "nlocalisations"
                                if av_loc_per_emitter is None
                                else "localisation precision"
                            )
                            self._note(
                                positions_record, modality,
                                f"{missing} not set; localisations are not "
                                "generated and emitters are imaged directly",
                            )
                        if (
                            loc_precision_xy_nm is not None
                            and av_loc_per_emitter is not None
                        ):
                            localisations = points_transforms.generate_localisations_with_noise(
                                array3d=field_data["field_coordinates"],
                                loc_precision_xy_nm=loc_precision_xy_nm,
                                loc_precision_z_nm=loc_precision_z_nm,
                                av_loc_per_emitter=av_loc_per_emitter,
                            )
                            if localisations.shape[0] > 0:
                                n_emitters = localisations.shape[0]
                                photons_frames, emission_notes = (
                                    self.calculate_photons_per_frame(
                                        modality,
                                        fluo,
                                        n_emitters,
                                        nframes,
                                        exp_time,
                                    )
                                )
                                field_data["field_coordinates"] = localisations
                                field_data["photons_frames"] = photons_frames
                                positions_record["localisations"] = np.array(
                                    localisations, dtype=float
                                )
                                positions_record["localisation_photons"] = (
                                    np.asarray(photons_frames).sum(axis=1)
                                )
                                positions_record["localisation_uncertainty"] = (
                                    loc_precision_xy_nm
                                )
                                # localisations already carry their error:
                                # render them instead of convolving with the PSF
                                psf_data = dict(psf_data)
                                psf_data["render_sigma_xy"] = (
                                    self.get_rendering_kernel(
                                        modality,
                                        loc_precision_xy_nm,
                                        record=positions_record,
                                    )
                                    / psf_data["psf_pixelsizeXY"]
                                )
                                render_record = []
                                psf_data["render_record"] = render_record
                                if psf_data["render_sigma_xy"] > 0:
                                    voxels_xy = [
                                        n * float(field_data["field_pixelsizeXY"])
                                        / psf_data["psf_pixelsizeXY"]
                                        for n in field_data["field_size"][:2]
                                    ]
                                    positions_record["parameters"][
                                        "render_truncate"
                                    ] = conv.render_truncate(
                                        voxels_xy, psf_data["render_sigma_xy"]
                                    )
                            else:
                                self._note(
                                    positions_record, modality,
                                    "no localisations drawn; image has noise only",
                                )
                                no_emitters = True
                                # if no emitter is in range, an image with noise should be generated
                                emitters = np.array(
                                    [
                                        [0, 0, 0],
                                    ]
                                )
                                photons_frames = np.repeat(0, nframes).reshape(
                                    (1, nframes)
                                )
                                field_data, psf_data = (
                                    self._homogenise_scales4convolution_modality(
                                        modality, emitters, photons_frames
                                    )
                                )

                    # keep and optionally write the emitter (and localisation)
                    # positions used for this image
                    self.last_positions[modality].setdefault(ch, {})[fluo] = (
                        positions_record
                    )
                    if save:
                        self.write_positions(
                            positions_record, writing_notes_fluo
                        )
                    if "convolution_type" in kwargs.keys():
                        convolution_type = kwargs["convolution_type"]
                    elif masks:
                        convolution_type = "mask"
                    else:
                        convolution_type = self.modalities[modality]["psf"][
                            "convolution_type"
                        ]
                    psf_size = psf_data["psf_array"].shape
                    print(f"size of psf is: {psf_size}")
                    simparams = dict(
                        field_data=field_data,
                        psf_data=psf_data,
                        nbeads=nbeads,
                        photons_per_bead=self.fluorophore_params[fluo][
                            "blinking"
                        ]["photons_per_blink"],
                        psf_projection_depth=self.modalities[modality]["psf"][
                            "depth"
                        ],
                    )
                    if convolution_type == "direct":
                        pass
                    elif convolution_type == "mask":
                        images = conv.generate_frames_volume_convolution(
                            **field_data,
                            **psf_data,
                            asframes=True,
                            as_mask=True,
                        )
                        beads = None
                        noise = False
                    elif convolution_type == "raw_volume":
                        images = conv.generate_frames_volume_convolution(
                            **field_data,
                            **psf_data,
                            asframes=False,
                        )
                        beads = None
                    elif convolution_type == "raw_volume_activation":
                        images = conv.generate_frames_volume_convolution(
                            **field_data,
                            **psf_data,
                            asframes=False,
                            activation_only=True,
                        )
                        beads = None
                    else:
                        images, beads = self.images_by_convolutions(
                            convolution_type, **simparams
                        )
                    if render_record is not None:
                        rendered_fluos.append(fluo)
                        self._record_rendering(
                            positions_record, modality, render_record,
                            convolution_type,
                        )
                    writing_notes_fluo = writing_notes_fluo + emission_notes
                    # print(f"max and min only photons: {np.max(images)}, {np.min(images)}")
                    # Beta implementation to save images before detection
                    if save:
                        self._save_timeseries_with_beads(
                            images, beads, writing_notes_fluo
                        )

                    # wrap up the images from a single fluorophore in the channel
                    output_per_fluoname[fluo] = dict(
                        images=images, beads=beads
                    )
                if convolution_type not in [
                    "raw_volume",
                    "raw_volume_activation",
                ]:
                    timeseries_noiseless, beadstack_noiseless = (
                        self._add_fluorophore_signals(output_per_fluoname)
                    )
                    # remove the round-off of the FFT convolution (~-1e-16)
                    timeseries_noiseless = self._crop_negative(
                        timeseries_noiseless
                    )
                    beadstack_noiseless = self._crop_negative(
                        beadstack_noiseless
                    )
                    # # # Up to here only the photon information on arrival
                    timeseries_noise = None
                    beadstack_noise = None
                    # rendered localisations are a reconstruction: their
                    # photon noise is already in the localisation precision
                    render_only = len(rendered_fluos) == len(fluonames)
                    for fluo in fluonames:
                        record = self.last_positions[modality][ch][fluo]
                        record["parameters"]["detector_noise_applied"] = bool(
                            noise and not render_only
                        )
                        if not noise:
                            continue
                        if render_only:
                            self._note(
                                record, modality,
                                "rendered localisations are a reconstruction; "
                                "detector noise not applied (photon noise is "
                                "in the localisation precision)",
                            )
                        elif fluo in rendered_fluos:
                            self._note(
                                record, modality,
                                f"channel {ch} mixes rendered localisations and "
                                "PSF-convolved emitters; detector noise applied "
                                "to the rendered localisations too",
                            )
                    if noise:
                        print("Adding noise")
                        timeseries_noise = np.zeros(
                            shape=timeseries_noiseless.shape, dtype=np.float32
                        )
                        timeseries_noise = self._crop_negative(
                            timeseries_noiseless
                        )
                        # print(np.max(timeseries), np.min(timeseries))
                        if not render_only:
                            timeseries_noise = self.add_detector_noise(
                                modality, timeseries_noise
                            )
                        if beadstack_noiseless is not None:
                            beadstack_noise = np.zeros(
                                shape=beadstack_noiseless.shape,
                                dtype=np.float32,
                            )
                            beadstack_noise = self.add_detector_noise(
                                modality, beadstack_noiseless
                            )
                        else:
                            beadstack_noise = None
                    else:
                        timeseries_noise = copy.deepcopy(timeseries_noiseless)
                        beadstack_noise = copy.deepcopy(beadstack_noiseless)
                    if save:
                        # gt_positions = self.generate_ground_truth_positions(groundtruth_emitters)
                        timeseries_noise = self._crop_negative(
                            timeseries_noise
                        )
                        beadstack_noise = self._crop_negative(beadstack_noise)
                        writing_notes_fluo = writing_notes_fluo + "_withNoise_"

                        self._save_timeseries_with_beads(
                            timeseries_noise,
                            beadstack_noise,
                            writing_notes_fluo,
                        )
                    output_per_channel[ch] = timeseries_noise
                    output_per_channel_noiseless[ch] = timeseries_noiseless
                    beads_per_channel[ch] = beadstack_noise
                    beads_per_channel_noiseless[ch] = beadstack_noiseless
                    # return timeseries_noise, beadstack_noise, timeseries_noiseless, beadstack_noiseless
                else:
                    ch = convolution_type
                    images_noiseless = None
                    beadstack_noiseless = None
                    output_per_channel[ch] = images
                    output_per_channel_noiseless[ch] = images_noiseless
                    beads_per_channel[ch] = beads
                    beads_per_channel_noiseless[ch] = beadstack_noiseless
                    # return images, beads, images_noiseless, beadstack_noiseless
        return (
            output_per_channel,
            beads_per_channel,
            output_per_channel_noiseless,
            beads_per_channel_noiseless,
        )

    def generate_modality_mask(self, modality=None, channel="ch0"):
        """
        Binary mask of the particle positions imaged with a modality.

        Parameters
        ----------
        modality : str
            Modality name. Must be given (None is not resolved).
        channel : str, optional
            Channel. Default "ch0".

        Returns
        -------
        numpy.ndarray
            Mask of the pixels around each particle (particle size plus the
            modality PSF width).
        """
        _1, _2, vsample_binay_positions, _3 = self.generate_imaging(
            modality=modality, masks="mask"
        )
        particle_positions = np.argwhere(
            vsample_binay_positions[channel][0] > 0
        )
        if particle_positions.shape[0] > 0:
            psf_lateral_resolution = self.modalities[modality]["psf"][
                "std_devs"
            ][0]
            pixelsize_detection = (
                self.modalities[modality]["detector"]["pixelsize"] * 1000
            )
            particle_size = self.particle_size * 100
            particle_and_width = (psf_lateral_resolution + particle_size) * 10
            modality_psf_width_px = int(
                np.ceil(particle_and_width / pixelsize_detection)
            )
            print(
                f"width: {modality_psf_width_px}, p_size: {particle_and_width}, psf_lateral_resolution: {psf_lateral_resolution}, {pixelsize_detection}"
            )
            mask_with_psf = np.zeros(
                shape=vsample_binay_positions[channel][0].shape
            )
            max_x, max_y = vsample_binay_positions[channel][0].shape
            for i in range(particle_positions.shape[0]):
                x, y = particle_positions[i]
                low_x = np.floor(x - modality_psf_width_px)
                if low_x < 0:
                    low_x = 0
                high_x = np.ceil(x + modality_psf_width_px)
                if high_x > max_x:
                    high_x = max_x
                low_y = np.floor(y - modality_psf_width_px)
                if low_y < 0:
                    low_y = 0
                high_y = np.ceil(y + modality_psf_width_px)
                if high_y > max_y:
                    high_y = max_y
                mask_with_psf[
                    int(low_x) : int(high_x), int(low_y) : int(high_y)
                ] = 1
            return mask_with_psf
        else:
            return np.zeros(shape=vsample_binay_positions[channel][0].shape)

    def get_positions(self, modality=None):
        """
        Emitter and localisation positions of the last acquisition.

        Parameters
        ----------
        modality : str, optional
            Modality name. Default: all modalities imaged so far.

        Returns
        -------
        dict
            {modality: {channel: {fluorophore: record}}}, or the inner
            dictionary for one modality. Each record has "emitters" (Nx3,
            nm, ROI origin), "emitter_photons" (photons over all frames),
            and, for localisation-based modalities, "localisations" (Mx3,
            nm), "localisation_photons" and "localisation_uncertainty" (nm);
            these are None otherwise. "parameters" holds the values actually
            used to simulate the image (exposure, frames, precision model and
            precisions, rendering kernel, ...), "defaults_used" the config
            keys that were not set and took a default, and "notes" the steps
            that were skipped.
        """
        positions = getattr(self, "last_positions", {})
        if modality is None:
            return positions
        return positions.get(modality, {})

    def write_positions(self, positions_record, notes):
        """
        Write emitter and localisation tables for one fluorophore.

        Files are written to the writing directory as
        <date>_<notes>_emitters.csv and, if localisations were simulated,
        <date>_<notes>_localisations.csv, in ThunderSTORM-style CSV
        (see utils.io.localisation_table).

        Parameters
        ----------
        positions_record : dict
            A record from get_positions.
        notes : str
            Text identifying the acquisition in the file names.

        Returns
        -------
        list of str
            Paths written.
        """
        from datetime import datetime

        from ..utils.io.localisation_table import write_localisation_table

        prefix = os.path.join(
            self.writing_dir, datetime.now().strftime("%Y%m%d") + "_" + notes
        )
        written = [
            write_localisation_table(
                prefix + "_emitters.csv",
                positions_record["emitters"],
                photons=positions_record["emitter_photons"],
            )
        ]
        if positions_record.get("localisations") is not None:
            written.append(
                write_localisation_table(
                    prefix + "_localisations.csv",
                    positions_record["localisations"],
                    photons=positions_record["localisation_photons"],
                    uncertainty=positions_record["localisation_uncertainty"],
                )
            )
        return written

    def write_ground_truth_positions(
        self, emitters, header=None, notes="", no_emitters=False
    ):
        """
        Write emitter coordinates as comma-separated text lines.

        Parameters
        ----------
        emitters : numpy.ndarray
            Nx3 coordinates.
        header : str, optional
            First line of the file.
        notes : str, optional
            Filename suffix (see write_text).
        no_emitters : bool, optional
            If True, write only the header.
        """
        # first, create the list of lines
        textlines = []
        # header = "x [nm],y [nm],z [nm]"
        textlines.append(header)
        if no_emitters:
            self.write_text(textlines, notes)
        else:
            for i in range(emitters.shape[0]):
                string_ = generate_coordinate_textline(
                    emitters[i, 0], emitters[i, 1], emitters[i, 2]
                )
                textlines.append(string_)
            self.write_text(textlines, notes)

    def _crop_negative(self, stack):
        """Clip negative values of an image stack to zero (None is returned as None)."""
        if stack is None:
            return None
        else:
            # negative values (readout noise around a zero baseline) are
            # clipped to zero, not shifted, so saved and returned images
            # agree everywhere else
            return np.clip(stack, 0, None)

    def _add_fluorophore_signals(self, output_per_fluoname: dict):
        """
        Sum the images (and bead images, if any) of the fluorophores of a
        channel.

        output_per_fluoname maps each fluorophore to a dict with "images"
        and "beads" (or None). Returns the summed images and beads (None if
        the first fluorophore has no beads).
        """
        fluorophores = list(output_per_fluoname.keys())
        shp_ims = output_per_fluoname[fluorophores[0]]["images"].shape
        timeseries = np.zeros((shp_ims))
        for fl in fluorophores:
            both_images = np.array(
                [timeseries, output_per_fluoname[fl]["images"]]
            )
            timeseries = np.sum(both_images, axis=0)
        if output_per_fluoname[fluorophores[0]]["beads"] is not None:
            shp_bds = output_per_fluoname[fluorophores[0]]["beads"].shape
            beadstack = np.zeros((shp_bds))
            for fl in fluorophores:
                both_beads = np.array(
                    [beadstack, output_per_fluoname[fl]["beads"]]
                )
                beadstack = np.sum(both_beads, axis=0)
        else:
            beadstack = None
        return timeseries, beadstack

    def add_detector_noise(self, modality, stack):
        """
        Add detector noise to an image stack according to the modality's noise model.

        Parameters
        ----------
        modality : str
            Name of the modality.
        stack : numpy.ndarray
            Image stack to which noise will be added.

        Returns
        -------
        numpy.ndarray
            Image stack with noise added.
        """

        # consider all the parameters of the detection system and corrupt
        # the photon data
        noise_params = self.modalities[modality]["detector"]["noise_model"]
        noise_order = self.modalities[modality]["detector"]["noise_order"]
        for noise_type in noise_order:
            # print(noise_type)
            stack = add_image_noise(
                noise_type, stack, **noise_params[noise_type]
            )
            # includes the processes from collecting the photons, multiplying
            # and all possible source of noise
            # plus the ADU conversion factor
        # Effectively is the digitalisation part and sets the saturation level
        stack = self._adjust_to_pixel_depth(modality, stack)
        return stack

    def _adjust_to_pixel_depth(self, modality, stack):
        # the detector output is unsigned: readout noise around a zero
        # baseline is clipped to 0. The top is clipped to the saturation of
        # the bit depth (no upper clip if the bit depth is not set)
        """Clip an image stack to the range of the detector, 0 to the bit-depth saturation."""
        bits = self.modalities[modality]["detector"].get("bits_pixel")
        if bits is None:
            return np.clip(stack, 0, None)
        saturation = (2**bits) - 1
        return np.clip(stack, 0, saturation)

    def _save_timeseries_with_beads(
        self, timeseries_stack, beads_stack, notes
    ):
        notes_images = notes + "_timeseries_photons"
        self.write_tiff_stack(timeseries_stack, notes_images)
        if beads_stack is not None:
            notes_beads = notes + "_calibrationbeads_photons"
            self.write_tiff_stack(beads_stack, notes_beads)

    def images_by_convolutions(
        self,
        convolution_type,
        field_data,
        psf_data,
        nbeads,
        photons_per_bead,
        psf_projection_depth=1,
    ):
        """
        Generate frames (and bead frames) for a convolution type.

        Parameters
        ----------
        convolution_type : str
            "3Dvolume", "2Dlookup" or "2Dlookup_optim".
        field_data, psf_data : dict
            From _homogenise_scales4convolution_modality.
        nbeads : int
            Number of beads; none are simulated if below 1.
        photons_per_bead : float
            Photons per bead.
        psf_projection_depth : int, optional
            Slices summed around the focal slice ("3Dvolume"). Default 1.

        Returns
        -------
        images : numpy.ndarray
            Frames at the detector pixel size.
        beads : numpy.ndarray or None
            Bead frames, or None if nbeads < 1.
        """
        if convolution_type == "2Dlookup":
            # generate convolutions plane by plane then collapse
            downsampled_images, upsampled_images = (
                conv.generate_frames_projection_conv(**field_data, **psf_data)
            )
            # print("GENERATING BEADS")
            if nbeads >= 1:
                downsampled_beads, upsampled_beads = (
                    conv.generate_beads_projection_conv(
                        **field_data,
                        **psf_data,
                        nbeads=nbeads,
                        bead_photons=photons_per_bead,
                    )
                )
            else:
                downsampled_beads = None
        elif convolution_type == "2Dlookup_optim":
            emitters, images, downsampled_images = (
                conv.generate_frames_projection_conv_optimised2(
                    **field_data, **psf_data
                )
            )
            if nbeads >= 1:
                downsampled_beads, upsampled_beads = (
                    conv.generate_beads_projection_conv(
                        **field_data,
                        **psf_data,
                        nbeads=nbeads,
                        bead_photons=photons_per_bead,
                    )
                )
            else:
                downsampled_beads = None
        elif convolution_type == "3Dvolume":
            # generate convolutions using the whole volume
            downsampled_images = conv.generate_frames_volume_convolution(
                **field_data,
                **psf_data,
                asframes=True,
                psf_projection_depth=psf_projection_depth,
            )
            if nbeads >= 1:
                downsampled_beads = (
                    conv.generate_beads_frames_volume_convolution(
                        **field_data,
                        **psf_data,
                        nbeads=nbeads,
                        bead_photons=photons_per_bead,
                        asframes=True,
                    )
                )
            else:
                downsampled_beads = None
        return (
            downsampled_images,
            downsampled_beads,
        )  # change at will if needed to get the original images

    def get_emitters_in_ROI(self, fluoname: str, masks=False):
        """
        Get emitters of a given fluorophore that are within the ROI.

        The ROI is the box defined by the "ranges" ROI parameter (minimum
        and maximum per axis). Coordinates are returned as stored, without
        offsetting them to the ROI origin.

        Parameters
        ----------
        fluoname : str
            Name of the fluorophore.
        masks : bool, optional
            If True, filter the particle positions instead of the emitters
            of fluoname (used to create sample masks). Default is False.

        Returns
        -------
        numpy.ndarray
            Nx3 array of coordinates within the ROI. Empty (0x3) if there
            are no emitters or none of them is within the ROI.
        """
        # get limits of ROI in xyz
        # to match the previous implementation
        # the limits must be from 0 to maxX in microns
        ranges = self.get_roi_params("ranges")
        if masks:
            points = self.particle_positions
        else:
            points = self._get_emitters_by_fluorophorename(fluoname)
        # print(ranges, points)
        points = np.asarray(points)
        if points.size == 0:
            # no emitters: return an empty Nx3 array
            return np.empty((0, 3))
        # a single emitter might be given as a 1D array
        points = points.reshape(-1, points.shape[-1])
        rangesT = np.array(ranges).T
        roi_corners = [rangesT[0].tolist(), rangesT[1].tolist()]
        logical = [inCube(X, roi_corners) for X in points]
        emitters_in_ROI = points[logical, :]
        # up to here the points are only the ones contained
        # in the ROI, but we still need to offset the coordinates
        return copy.copy(emitters_in_ROI)

    def calculate_photons_per_frame(
        self,
        modality,
        fluo,
        n_emitters,
        nframes,
        exp_time=1,
        **kwargs,
    ):
        """
        Calculate the number of photons per frame for emitters.

        The emission model is the one stored for the modality, taken from
        the fluorophore configuration (emission type):

        - "constant" (or any type other than "blinking"): each emitter
          emits a Poisson number of photons per frame with mean
          photons_per_second (fluorophore) times the emission time from
          get_photon_exposure (exp_time, or the dwell time times the PSF
          footprint for scanning modalities).
          With a photobleaching_rate k (fluorophore), each emitter stops
          emitting after an exponentially distributed number of frames, so
          the signal decays as exp(-k frame).
        - "blinking": not available (raises NotImplementedError).

        Parameters
        ----------
        modality : str
            Name of the modality.
        fluo : str
            Name of the fluorophore.
        n_emitters : int
            Number of emitters.
        nframes : int
            Number of frames.
        exp_time : float, optional
            Exposure time per frame (camera) or pixel dwell time
            (scanning), in seconds. Default is 1.
        **kwargs
            Not used.

        Returns
        -------
        photon_frames : numpy.ndarray
            Photon counts, shape (n_emitters, nframes); a 1D array of
            nframes zeros if n_emitters is 0.
        emission_notes : str
            Notes about the emission model used.
        """
        # which model to use
        if n_emitters == 0:
            photon_frames = np.repeat(0, nframes)
            emission_notes = "noemitters"
        else:
            emission = self.modalities[modality]["emission"]
            if emission == "blinking":
                raise NotImplementedError(
                    "The blinking emission model is not available; use "
                    "constant emission (fluorophore emission type: constant), "
                    "optionally with photobleaching_rate."
                )
            else:  # if emission == "constant":
                photons_per_second = self.fluorophore_params[fluo][
                    "photons_per_second"
                ]
                photons_per_frame = (
                    self.get_photon_exposure(modality, exp_time)
                    * photons_per_second
                )
                print(
                    f"Average number of photons per frame: {photons_per_frame}"
                )
                photon_frames = self._generate_constant_emission_modality(
                    nframes,
                    n_emitters,
                    photons_per_frame,
                    photobleaching_rate=self.fluorophore_params[fluo].get(
                        "photobleaching_rate", 0.0
                    ),
                )
                emission_notes = "constant_emission_"
        return photon_frames, emission_notes

    def _generate_photons_blinking_modality(
        self, nframes, nemitters, **kwargs
    ):
        """
        Photons per frame for emitters with blinking kinetics.

        Parameters
        ----------
        nframes : int
            Number of frames.
        nemitters : int
            Number of emitters.
        **kwargs
            Blinking kinetics and photon budget of the fluorophore, passed
            to blinking_2states_1bleach_bulk: initial_state, kon, koff,
            kbleach, and photons_per_blink (mean photons per frame while on).

        Returns
        -------
        numpy.ndarray
            Array of shape (nemitters, nframes) with photons per frame.

        Notes
        -----
        The functions that simulate the blinking traces
        (blinking_2states_1bleach_bulk and binary_trace) are not defined in
        vlab4mic, so this model currently raises NameError.
        """
        # simulate blinking traces for the N emitters
        # kinetic parameters are in seconds
        tcs = blinking_2states_1bleach_bulk(nframes, nemitters, **kwargs)
        blinking_traces = binary_trace(tcs)  ##
        photons_array = np.random.poisson(
            kwargs["photons_per_blink"], nemitters * nframes
        ).reshape(nemitters, nframes)
        photons_frames = np.multiply(photons_array, blinking_traces)
        return photons_frames

    def _generate_constant_emission_modality(
        self, nframes, nemitters, photons_per_second, exposure_time=1, **kwargs
    ):
        """
        Photons per frame for emitters with constant emission.

        Photon counts are Poisson distributed with mean
        photons_per_second * exposure_time. calculate_photons_per_frame
        passes the mean photons per frame as photons_per_second, with the
        default exposure_time of 1.

        Parameters
        ----------
        nframes : int
            Number of frames.
        nemitters : int
            Number of emitters.
        photons_per_second : float
            Mean photon emission rate.
        exposure_time : float, optional
            Exposure time per frame, in seconds. Default is 1.
        **kwargs
            photobleaching_rate : float, optional
                Rate per frame k. Each emitter stops emitting after an
                exponentially distributed number of frames (mean 1/k), so
                the expected signal in frame f is exp(-k f) of the first
                frame. Default 0 (no photobleaching).

        Returns
        -------
        numpy.ndarray
            Array of shape (nemitters, nframes) with photons per frame.
        """
        exposure_photons = photons_per_second * exposure_time
        photons_frames = np.random.poisson(
            exposure_photons, nemitters * nframes
        ).reshape(nemitters, nframes)
        photobleaching_rate = kwargs.get("photobleaching_rate") or 0.0
        if photobleaching_rate > 0:
            # each emitter emits until it bleaches after an exponentially
            # distributed number of frames, so the mean signal decays as
            # exp(-rate * frame)
            survival = np.random.exponential(
                1.0 / photobleaching_rate, size=(nemitters, 1)
            )
            frames = np.arange(nframes)[None, :]
            photons_frames = photons_frames * (frames < survival)
        return photons_frames

    def _homogenise_scales4convolution_modality(
        self, modality, emitters_in_channel, photons_frames, **kwargs
    ):
        """
        Collect the field and PSF data needed to generate frames, with all
        lengths in the PSF scale.

        The emitter coordinates, detector pixel size and focus plane are
        multiplied by ceil(ROI scale / PSF scale); e.g. with the ROI in
        micrometres and the PSF in nanometres, by 1000.

        Returns
        -------
        field_data : dict
            field_scale, field_size (detector pixels), field_pixelsizeXY,
            field_coordinates, field_zfocus and photons_frames.
        psf_data : dict
            psf_scale, psf_array, psf_zstep, psf_pixelsizeXY and
            psf_focus_slice.
        """
        # check if scaling is needed
        psf_scale = self.modalities[modality]["psf"]["scale"]
        # print(f"psf scale: psf_scale")
        scaling = math.ceil(self.get_roi_params("scale") / psf_scale)
        # print(f"scaling for converting field data for convolution: {scaling}")
        # define field values
        scaling_used = scaling
        field_size = self.modalities[modality]["detector"][
            "image_size"
        ]  # in pixels xyz
        field_pixelsizeXY = (
            self.modalities[modality]["detector"]["pixelsize"] * scaling
        )  # detector pixelsize
        field_coordinates = emitters_in_channel * scaling
        field_zfocus = self.get_roi_params("focus_plane") * scaling
        # ALL PARAMETERS REGARDING FIELD ARE NOW IN PSF SCALE UNITS
        field_scale = psf_scale
        field_data = dict(
            field_scale=field_scale,
            field_size=field_size,
            field_pixelsizeXY=field_pixelsizeXY,
            field_coordinates=field_coordinates,
            field_zfocus=field_zfocus,
            photons_frames=photons_frames,
        )
        # psf parameters
        psf_scale = psf_scale
        psf_array = self.modalities[modality]["psf"]["psf_stack"]
        psf_zstep = self.modalities[modality]["psf"]["voxelsize"][
            2
        ]  # dimensions are assumed to be xyz
        psf_pixelsizeXY = self.modalities[modality]["psf"]["voxelsize"][
            0
        ]  # equal pixelsize laterally
        psf_focus_slice = int(self.modalities[modality]["psf"]["focus_plane"])
        psf_data = dict(
            psf_scale=psf_scale,
            psf_array=psf_array,
            psf_zstep=psf_zstep,
            psf_pixelsizeXY=psf_pixelsizeXY,
            psf_focus_slice=psf_focus_slice,
        )
        # print(f"Matching PSF and coordinates scales")
        return field_data, psf_data

    def _get_emitters_by_fluorophorename(self, fluo):
        return np.array(self.emitters_by_fluorophore[fluo])

    def set_writing_directory(self, saving_dir):
        """
        Set the directory for saving output files.

        Parameters
        ----------
        saving_dir : str
            Path to the directory for saving files.
        """
        self.writing_dir = saving_dir

    def write_tiff_stack(self, image_stk, notes):
        """
        Write an image stack to a TIFF file.

        Parameters
        ----------
        image_stk : numpy.ndarray
            Image stack to save.
        notes : str
            Notes or filename suffix for the output file.
        """
        path = self.writing_dir
        write_tif(image_stk, path, notes)

    def write_text(self, list_of_lines, notes):
        """
        Write a list of text lines to a file.

        Parameters
        ----------
        list_of_lines : list of str
            Lines to write.
        notes : str
            Notes or filename suffix for the output file.
        """
        # text is written line by line
        path = self.writing_dir
        write_txt(list_of_lines, path, notes)

    # methods for visualisation
    def show_field(
        self,
        fluo_type="all",
        view_init=[30, 0, 0],
        initial_pos=True,
        reference_pt=False,
        axesoff=False,
        emitters_plotsize=None,
        return_fig=False,
    ):
        """
        Visualise the emitters in 3D, with the focal plane over the ROI.

        Parameters
        ----------
        fluo_type : str, optional
            Not used; all fluorophores are shown. Default is "all".
        view_init : list of int, optional
            Initial view angles [elev, azim, roll]. Default is [30, 0, 0].
        initial_pos : bool, optional
            Not used. Default is True.
        reference_pt : bool, optional
            If True, show the reference point. Default is False.
        axesoff : bool, optional
            If True, hide axes. Default is False.
        emitters_plotsize : float, optional
            If given, overrides the plot size of every fluorophore (stored
            in plotting_params). Default is None.
        return_fig : bool, optional
            If True, return the matplotlib figure. Default is False.

        Returns
        -------
        matplotlib.figure.Figure or None
            The figure if return_fig is True, otherwise None.
        """
        # FOCUS
        roi_ranges = self.get_roi_params("ranges")
        z_focus = self.get_roi_params("focus_plane")
        visualisation_scale = 1e-9  # needed for meshgrid
        factor = self.get_roi_params("scale") / visualisation_scale
        xrang = np.array(roi_ranges[0]) * factor
        yrang = np.array(roi_ranges[1]) * factor
        plot_scale = self.get_roi_params("scale") / factor
        # print(f"Showing field on scale: {plot_scale} meters")
        # print(f"dimension ranges in XY pane: {xrang, yrang}")
        # print(f"position of focus {z_focus}")
        xx, yy = np.meshgrid(
            range(int(xrang[0]), int(xrang[1])),
            range(int(yrang[0]), int(yrang[1])),
        )
        zz = yy * 0 + (z_focus * factor)
        fig = plt.figure()
        ax = fig.add_subplot(111, projection="3d")
        ax.plot_surface(xx, yy, zz, alpha=0.2)
        # show ROI reference point
        if reference_pt:
            ref_pt = self.get_absolute_reference_point() * factor
            add_ax_scatter(ax, format_coordinates(ref_pt))
        # EMITTERS PER FLUOROPHORE SPECIES
        if self.emitters_by_fluorophore is not None:
            for fname, coords in self.emitters_by_fluorophore.items():
                # print(fname)
                if emitters_plotsize is not None:
                    self.plotting_params[fname]["plotsize"] = emitters_plotsize
                add_ax_scatter(
                    ax,
                    format_coordinates(
                        coords * factor, **self.plotting_params[fname]
                    ),
                )
        ax.set_box_aspect(
            [
                ub - lb
                for lb, ub in (getattr(ax, f"get_{a}lim")() for a in "xyz")
            ]
        )
        ax.view_init(elev=view_init[0], azim=view_init[1], roll=view_init[2])
        if axesoff:
            ax.set_axis_off()
        if return_fig:
            return fig

    def get_modality_psf_stack(self, modality: str):
        """
        Get the PSF stack for a given modality.

        Parameters
        ----------
        modality : str
            Name of the modality.

        Returns
        -------
        numpy.ndarray
            PSF stack for the modality.

        Raises
        ------
        ValueError
            If the modality is not found.
        """
        if modality in self.modalities.keys():
            return self.modalities[modality]["psf"]["psf_stack"]
        else:
            raise ValueError(f"Modality {modality} not found in modalities")
