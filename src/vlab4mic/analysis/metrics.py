from skimage.metrics import structural_similarity as ssim
from scipy.ndimage import zoom
import numpy as np
from scipy.ndimage import gaussian_filter
from skimage.feature import peak_local_max
from scipy.stats import pearsonr
import cv2
import copy


def match_image_sizes(
    reference_image=None,
    reference_image_pixelsize_nm=None,
    reference_image_mask=None,
    simulated_image=None,
    simulated_image_pixelsize_nm=None,
    simulated_image_mask=None,
):
    """
    Resample a simulated image to the pixel size of a reference image.

    The simulated image is interpolated to the reference pixel size, then
    both images are zero-padded, centred, to a common shape (see
    resize_images_interpolation). Masks, if both are given, are resampled
    the same way (nearest neighbour) and combined.

    Parameters
    ----------
    reference_image, simulated_image : numpy.ndarray
        2-D images.
    reference_image_pixelsize_nm, simulated_image_pixelsize_nm : float
        Pixel sizes in nm. Both are required (ValueError otherwise).
    reference_image_mask, simulated_image_mask : numpy.ndarray, optional
        Boolean masks of the pixels to compare.

    Returns
    -------
    reference_interpolated, simulated_image_interpolated : numpy.ndarray
        Images on a common pixel grid.
    union_mask : numpy.ndarray or None
        Union of the resampled masks, or None if a mask is missing.
    """
    if not reference_image_pixelsize_nm or not simulated_image_pixelsize_nm:
        raise ValueError(
            "Both 'reference_image_pixelsize_nm' and 'simulated_image_pixelsize_nm' must be "
            "provided to match image sizes. Please supply 'ref_pixelsize' when loading the "
            "reference image."
        )
    union_mask = None
    reference_interpolated, simulated_image_interpolated = (
        resize_images_interpolation(
            img1=reference_image,
            img2=simulated_image,
            px_size_im1=reference_image_pixelsize_nm,
            px_size_im2=simulated_image_pixelsize_nm,
        )
    )
    if reference_image_mask is not None and simulated_image_mask is not None:
        reference_mask_interpolated, simulated_image_mask_interpolated = (
            resize_images_interpolation(
                img1=reference_image_mask,
                img2=simulated_image_mask,
                px_size_im1=reference_image_pixelsize_nm,
                px_size_im2=simulated_image_pixelsize_nm,
                interpolation_order=0,  # because they are masks
            )
        )
        union_mask = np.logical_or(
            reference_mask_interpolated, simulated_image_mask_interpolated
        )
        # masks_interpolated["reference_mask"] = reference_mask_interpolated
        # masks_interpolated["query_mask"] = simulated_image_mask_interpolated
        # masks_interpolated["union_mask"] = union_mask
    return reference_interpolated, simulated_image_interpolated, union_mask


def structural_similarity(
    reference_image=None,
    reference_image_pixelsize_nm=None,
    reference_image_mask=None,
    simulated_image=None,
    simulated_image_pixelsize_nm=None,
    simulated_image_mask=None,
):
    """
    Structural similarity (SSIM) between a reference and a simulated image.

    SSIM is computed on the 2-D images with local windows of up to 7x7
    pixels and averaged over the masked pixels. The data range is taken
    from both images.

    Parameters
    ----------
    reference_image, simulated_image : numpy.ndarray
        2-D images to compare.
    reference_image_pixelsize_nm, simulated_image_pixelsize_nm : float
        Pixel sizes in nm; the simulated image is resampled to the
        reference pixel size first (see match_image_sizes).
    reference_image_mask, simulated_image_mask : numpy.ndarray, optional
        Boolean masks of the pixels to compare. The union of both masks is
        used; without both masks, all pixels are used.

    Returns
    -------
    float
        Mean SSIM over the compared pixels (1 for identical images).
    """
    reference_interpolated, simulated_image_interpolated, union_mask = (
        match_image_sizes(
            reference_image=reference_image,
            reference_image_pixelsize_nm=reference_image_pixelsize_nm,
            reference_image_mask=reference_image_mask,
            simulated_image=simulated_image,
            simulated_image_pixelsize_nm=simulated_image_pixelsize_nm,
            simulated_image_mask=simulated_image_mask,
        )
    )
    reference_interpolated = np.asarray(reference_interpolated, dtype=float)
    simulated_image_interpolated = np.asarray(simulated_image_interpolated, dtype=float)
    # SSIM is computed on the 2-D images (local windows of neighbouring
    # pixels) and averaged over the masked pixels
    data_range = max(reference_interpolated.max(), simulated_image_interpolated.max()) - min(
        reference_interpolated.min(), simulated_image_interpolated.min()
    )
    if data_range == 0:
        data_range = 1.0
    win_size = min(7, *reference_interpolated.shape)
    if win_size % 2 == 0:
        win_size -= 1
    _, ssim_map = ssim(
        reference_interpolated,
        simulated_image_interpolated,
        data_range=data_range,
        win_size=win_size,
        full=True,
    )
    if union_mask is None:
        return float(ssim_map.mean())
    return float(ssim_map[union_mask].mean())


def pearson_correlation(
    reference_image=None,
    reference_image_pixelsize_nm=None,
    reference_image_mask=None,
    simulated_image=None,
    simulated_image_pixelsize_nm=None,
    simulated_image_mask=None,
):
    """
    Pearson correlation between the pixels of a reference and a simulated image.

    Parameters
    ----------
    reference_image, simulated_image : numpy.ndarray
        2-D images to compare.
    reference_image_pixelsize_nm, simulated_image_pixelsize_nm : float
        Pixel sizes in nm; the simulated image is resampled to the
        reference pixel size first (see match_image_sizes).
    reference_image_mask, simulated_image_mask : numpy.ndarray, optional
        Boolean masks of the pixels to compare. The union of both masks is
        used; without both masks, all pixels are used.

    Returns
    -------
    float
        Pearson correlation coefficient of the compared pixels.
    """
    reference_interpolated, simulated_image_interpolated, union_mask = (
        match_image_sizes(
            reference_image=reference_image,
            reference_image_pixelsize_nm=reference_image_pixelsize_nm,
            reference_image_mask=reference_image_mask,
            simulated_image=simulated_image,
            simulated_image_pixelsize_nm=simulated_image_pixelsize_nm,
            simulated_image_mask=simulated_image_mask,
        )
    )
    if union_mask is None:
        union_mask = np.ones(np.shape(reference_interpolated), dtype=bool)
    pearson_correlation, pval = pearsonr(
        reference_interpolated[union_mask].flatten(),
        simulated_image_interpolated[union_mask].flatten(),
    )
    return pearson_correlation


def img_compare(
    ref,
    query,
    metric=[
        "ssim",
    ],
    force_match=False,
    zoom_in=0,
    ref_mask=None,
    query_mask=None,
    custom_metrics=None,
    **kwargs,
):
    """
    Compare two images using specified similarity metrics (legacy).

    Sweeps use the metric functions (structural_similarity,
    pearson_correlation) instead. As written, this function only works with
    force_match=True and both masks given (the union mask is needed by
    every metric).

    Parameters
    ----------
    ref : numpy.ndarray
        Reference image.
    query : numpy.ndarray
        Image to compare against the reference.
    metric : list of str, optional
        Names of the metrics: "ssim", "pearson" or a key of custom_metrics.
        Default is ["ssim"].
    force_match : bool, optional
        If True, resize images to match pixel sizes before comparison. Default is False.
    zoom_in : float, optional
        Zoom factor for cropping the images before comparison. Default is 0.
    ref_mask, query_mask : numpy.ndarray, optional
        Masks of the pixels to compare; their union is used.
    custom_metrics : dict, optional
        {name: function} of additional metrics. A metric that does not
        return a float is recorded as None.
    **kwargs
        'ref_pixelsize' and 'modality_pixelsize' (used with force_match),
        also passed to the custom metrics.

    Returns
    -------
    similarity_vector : list
        List of similarity values for each metric.
    ref : numpy.ndarray
        (Possibly resized) reference image.
    query : numpy.ndarray
        (Possibly resized) query image.
    masks_used : dict
        reference_mask, query_mask and union_mask (empty without masks).
    """
    reference_image = ref.copy()
    query_image = query.copy()
    ref_pixelsize = None
    query_pixelsize = None
    if force_match:
        if "ref_pixelsize" in kwargs and "modality_pixelsize" in kwargs:
            ref_pixelsize = copy.copy(kwargs["ref_pixelsize"])
            query_pixelsize = copy.copy(kwargs["modality_pixelsize"])
            ref, query = resize_images_interpolation(
                img1=ref,
                img2=query,
                px_size_im1=kwargs["ref_pixelsize"],
                px_size_im2=kwargs["modality_pixelsize"],
                zoom_in=zoom_in,
            )
            masks_used = dict()
            if ref_mask is not None and query_mask is not None:
                ref_mask_interpolated, query_mask_interpolated = (
                    resize_images_interpolation(
                        img1=ref_mask,
                        img2=query_mask,
                        px_size_im1=kwargs["ref_pixelsize"],
                        px_size_im2=kwargs["modality_pixelsize"],
                        zoom_in=zoom_in,
                        interpolation_order=0,  # because they are masks
                    )
                )
                union_mask = np.logical_or(
                    ref_mask_interpolated, query_mask_interpolated
                )
                masks_used["reference_mask"] = ref_mask_interpolated
                masks_used["query_mask"] = query_mask
                masks_used["union_mask"] = union_mask
        else:
            ref, query = resize_images_interpolation(
                img1=ref, img2=query, zoom_in=zoom_in
            )
    similarity_vector = []
    for method in metric:
        if method == "ssim":
            similarity = ssim(
                ref[union_mask],
                query[union_mask],
                data_range=query[union_mask].max() - query[union_mask].min(),
            )
            similarity_vector.append(similarity)
        elif method == "pearson":
            similarity, pval = pearsonr(
                ref[union_mask].flatten(), query[union_mask].flatten()
            )
            similarity_vector.append(similarity)
        elif method in custom_metrics.keys():
            custom_measurement = custom_metrics[method](
                reference_image=reference_image,
                reference_image_pixelsize_nm=ref_pixelsize,
                simulated_image=query_image,
                simulated_image_pixelsize_nm=query_pixelsize,
                image_mask=union_mask,
                resized_reference_image=ref,
                resized_simulated_image=query,
                **kwargs,
            )
            # custom_measurement = metric_calculator.run_metric()
            if isinstance(custom_measurement, float):
                similarity_vector.append(custom_measurement)
            else:
                similarity_vector.append(None)
    return similarity_vector, ref, query, masks_used


def _padding(img1, img2, zoom_in=0, **kwargs):
    """
    Pad two images with zeros so they have the same shape, centring the originals.

    Parameters
    ----------
    img1 : numpy.ndarray
        First image.
    img2 : numpy.ndarray
        Second image.
    zoom_in : float, optional
        Zoom factor for cropping after padding. Default is 0.
    **kwargs
        Additional keyword arguments.

    Returns
    -------
    tuple of numpy.ndarray
        The padded (and possibly zoomed) images.
    """
    if img1.shape == img2.shape:
        if zoom_in:
            img1 = zoom_img(img1, zoom_in=zoom_in)
            img2 = zoom_img(img2, zoom_in=zoom_in)
        return img1, img2
    else:
        height1, width1 = img1.shape
        height2, width2 = img2.shape
        max_width = max(width1, width2)
        max_height = max(height1, height2)

        # Calculate the padding needed for both images
        padding1_top = (max_height - height1) // 2
        padding1_left = (max_width - width1) // 2

        padding2_top = (max_height - height2) // 2
        padding2_left = (max_width - width2) // 2

        # Create padded arrays (with zero padding)
        img1_padded = np.zeros((max_height, max_width), dtype=np.float32)
        img2_padded = np.zeros((max_height, max_width), dtype=np.float32)

        # Place the original images into the center of the padded arrays
        img1_padded[
            padding1_top : padding1_top + height1,
            padding1_left : padding1_left + width1,
        ] = img1
        img2_padded[
            padding2_top : padding2_top + height2,
            padding2_left : padding2_left + width2,
        ] = img2
        if zoom_in:
            img1_padded = zoom_img(img1_padded, zoom_in=zoom_in)
            img2_padded = zoom_img(img2_padded, zoom_in=zoom_in)
        return img1_padded, img2_padded


def resize_images_interpolation(
    img1, img2, px_size_im1=1, px_size_im2=1, interpolation_order=3, zoom_in=0
):
    """
    Resize and interpolate images to match pixel sizes, then pad as needed.

    img2 is interpolated to the pixel size of img1 (zoom factor
    px_size_im2 / px_size_im1); img1 is not resampled.

    Parameters
    ----------
    img1 : numpy.ndarray
        Reference image.
    img2 : numpy.ndarray
        Image to compare against reference.
    px_size_im1 : float, optional
        Pixel size of image 1. Default is 1.
    px_size_im2 : float, optional
        Pixel size of image 2. Default is 1.
    interpolation_order : int, optional
        Order of interpolation (passed to scipy.ndimage.zoom). Default is 3.
    zoom_in : float, optional
        Zoom factor for cropping after resizing. Default is 0.

    Returns
    -------
    tuple of numpy.ndarray
        The resized and padded images.
    """
    pixel_size_ratio = px_size_im2 / px_size_im1

    resized_img2 = zoom(img2, pixel_size_ratio, order=interpolation_order)

    return _padding(img1, resized_img2, zoom_in)


def zoom_img(img, zoom_in=0, **kwargs):
    """
    Crop the centre of the image by a zoom factor.

    Parameters
    ----------
    img : numpy.ndarray
        Image to crop.
    zoom_in : float, optional
        Fraction of the image side removed in total (half from each side).
        Values below 0 or of 0.9 and above are treated as 0 (no crop).
        Default is 0.
    **kwargs
        Additional keyword arguments.

    Returns
    -------
    numpy.ndarray
        Cropped image.
    """
    if zoom_in >= 0.9 or zoom_in < 0:
        zoom_in = 0
    if zoom_in:
        imshape = img.shape
        patchsize = np.ceil(imshape[0] - (imshape[0] * zoom_in))
        center_x = int(imshape[0] / 2)
        center_y = int(imshape[1] / 2)
        half_patch = int(patchsize / 2)
        img = img[
            center_y - half_patch : center_y + half_patch,
            center_x - half_patch : center_x + half_patch,
        ]
    return img


def image_preprocess(img, background=None, sigma=None, **kwargs):
    """
    Preprocess an image by subtracting background and applying Gaussian filter.

    Parameters
    ----------
    img : numpy.ndarray
        Image to preprocess.
    background : float or numpy.ndarray, optional
        Value or image to subtract as background.
    sigma : float, optional
        Standard deviation for Gaussian filter.
    **kwargs
        Additional keyword arguments.

    Returns
    -------
    numpy.ndarray
        Preprocessed image.
    """
    if background:
        img = img - background
    if sigma:
        img = gaussian_filter(img, sigma=sigma)
    return img


def local_maxima_positions(
    img, min_distance=1, threshold=None, background=None, sigma=None, **kwargs
):
    """
    Find local maxima positions in an image.

    Parameters
    ----------
    img : numpy.ndarray
        Input image. With more than two dimensions, the mean over the last
        axis is used.
    min_distance : int, optional
        Minimum number of pixels separating peaks. Default is 1.
    threshold : float, optional
        Minimum intensity of peaks (after preprocessing). Default is None.
    background, sigma : optional
        Passed to image_preprocess.
    **kwargs
        Passed to skimage.feature.peak_local_max.

    Returns
    -------
    xy : numpy.ndarray
        Array of (row, col) indices of local maxima.
    img_pre : numpy.ndarray
        Preprocessed image used for peak finding.
    """
    if len(img.shape) > 2:
        img = np.mean(img, axis=-1)
    # remove background as offset value
    img_pre = image_preprocess(img, background, sigma)
    xy = peak_local_max(
        img_pre, min_distance=min_distance, threshold_abs=threshold, **kwargs
    )
    return xy, img_pre


def pixel_positions_to_relative(
    indices, image_sizes, pixelsize, elevation_img, normalise_elevation=True
):
    """
    Convert pixel indices to relative positions in the image.

    Parameters
    ----------
    indices : list or numpy.ndarray
        List of pixel indices.
    image_sizes : tuple or list
        Size of the image, in the units of pixelsize; positions are
        index * pixelsize / image_sizes.
    pixelsize : float
        Size of a pixel.
    elevation_img : numpy.ndarray or None
        Image giving the z value at each pixel. If None, z = 0.
    normalise_elevation : bool, optional
        Divide elevation_img by its maximum first. Default True.

    Returns
    -------
    xyz_relative : list of numpy.ndarray
        List of relative positions (x, y, z).
    """
    image_relative_positions = [
        (np.array(p) * pixelsize) / image_sizes for p in indices
    ]
    if elevation_img is not None:
        xyz_relative = []
        if normalise_elevation:
            elevation_img_norm = elevation_img / elevation_img.max()
            for xypos, z_index in zip(image_relative_positions, indices):
                print(
                    f"xy: {xypos},z_index: {z_index}, z: {elevation_img_norm[z_index[0], z_index[1]]}"
                )
                xyz_relative.append(
                    np.append(
                        xypos, elevation_img_norm[z_index[0], z_index[1]]
                    )
                )
        else:
            for xypos, z_index in zip(image_relative_positions, indices):
                xyz_relative.append(
                    np.append(xypos, elevation_img[z_index[0], z_index[1]])
                )
    else:
        xyz_relative = [
            np.append(xypos, 0) for xypos in image_relative_positions
        ]
    return xyz_relative


def get_circles(
    img,
    blur_px=1,
    dp=0.1,
    minDist=3,
    param1=1,
    param2=12,
    minRadius=3,
    maxRadius=7,
    **kwargs,
):
    """
    Detect circles in an image using the Hough Circle Transform.

    Parameters
    ----------
    img : numpy.ndarray
        Input image. It is shifted to non-negative values and converted to
        8 bits first.
    blur_px : int, optional
        Size of the box blur kernel (0 for no blur). Default is 1.
    dp : float, optional
        Inverse ratio of the accumulator resolution to the image resolution. Default is 0.1.
    minDist : int, optional
        Minimum distance between detected centers. Default is 3.
    param1 : int, optional
        First method-specific parameter for HoughCircles. Default is 1.
    param2 : int, optional
        Second method-specific parameter for HoughCircles. Default is 12.
    minRadius : int, optional
        Minimum circle radius. Default is 3.
    maxRadius : int, optional
        Maximum circle radius. Default is 7.
    **kwargs
        Additional keyword arguments.

    Returns
    -------
    circles : numpy.ndarray or None
        Detected circles.
    gray_blurred : numpy.ndarray
        Blurred 8-bit image used for detection.
    circle_params : dict
        Parameters used for circle detection.
    """
    gray_blurred = img
    if gray_blurred.min() < 0:
        gray_blurred += -gray_blurred.min()
    if gray_blurred.dtype != np.uint8:
        if gray_blurred.dtype in [np.float32, np.float64]:
            # gray_blurred = np.uint8(gray_blurred * 255)
            gray_blurred = np.uint8(gray_blurred / gray_blurred.max() * 255)
        else:
            # gray_blurred = gray_blurred.astype(np.uint8)
            gray_blurred = (gray_blurred / 256).astype("uint8")
    if blur_px:
        gray_blurred = cv2.blur(gray_blurred, (blur_px, blur_px), 0)
    else:
        gray_blurred = gray_blurred
    circles = cv2.HoughCircles(
        gray_blurred,
        cv2.HOUGH_GRADIENT,
        dp=dp,
        minDist=minDist,
        param1=param1,
        param2=param2,
        minRadius=minRadius,
        maxRadius=maxRadius,
    )
    cirlce_params = dict(
        dp=dp,
        minDist=minDist,
        param1=param1,
        param2=param2,
        minRadius=minRadius,
        maxRadius=maxRadius,
    )
    return circles, gray_blurred, cirlce_params
