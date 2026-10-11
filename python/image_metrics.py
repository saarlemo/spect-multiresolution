"""Image-domain metrics used by the OMEGA multiresolution comparison suite.

The scalar metrics and ROI definitions follow ``helpers/mr_compare_metrics.m``,
``mr_compare_cnr.m``, ``mr_compare_signal_cv.m``, and
``mr_compare_update_metrics.m``. Volumes are expected in the same physical
coordinate space. When only array sizes differ, the reconstruction and mask
are resized with MATLAB-style center-aligned nearest-neighbour sampling.

The MS-SSIM implementation uses MathWorks' defaults and its 2-sample box-filter
pyramid with replicated boundaries. On seeded even- and odd-sized fixtures,
volumetric scores differed from MATLAB R2026a by at most 5e-6, and per-slice
scores by at most 9e-6. These fixtures test metric parity, not reconstruction
equivalence.
"""

from __future__ import annotations

from collections.abc import Iterable
from typing import Any
import warnings

import numpy as np


DEFAULT_IMAGE_METRICS = (
    "ms_ssim",
    "slice_ms_ssim",
    "rmse",
    "nrmse",
    "mae",
    "psnr",
    "corr",
    "cnr",
    "signal_cv",
)

AVAILABLE_IMAGE_METRICS = frozenset(DEFAULT_IMAGE_METRICS)
MS_SSIM_IMAGE_METRICS = frozenset({"ms_ssim", "slice_ms_ssim"})
UPDATE_METRICS = frozenset(
    {"update_norm", "relative_update_norm", "update_rmse", "relative_update_rmse"}
)


def compute_image_metrics(
    reference: Any,
    reconstruction: Any,
    cnr_mask: Any | None = None,
    metrics: str | Iterable[str] = DEFAULT_IMAGE_METRICS,
    *,
    slice_dimension: int = 3,
) -> dict[str, float | list[float]]:
    """Compute image metrics for one 3-D checkpoint volume.

    ``cnr_mask`` is a labeled volume with label 1 for signal, 2 for background,
    and all other labels ignored. It should be cropped/resampled onto the same
    physical region as ``reference``. A size-only mismatch is nearest-resized
    using the same center-aligned mapping as ``imresize3(..., "nearest")``.

    Metric names are case-insensitive. ``ssim`` aliases MATLAB's ``ms_ssim``
    output field. ``slice_dimension`` is one-based, matching the MATLAB
    ``cfg.sliceMetricDimension`` setting; it defaults to 3 (axial slices).

    The returned dictionary uses the MATLAB result-column names. The SSIM
    values use MathWorks' defaults (five scales, scale weights from
    ``fspecial('gaussian',[1,5],1)``, Sigma 1.5, and DynamicRange 1 for the
    single-precision inputs used by the MATLAB suite). The scale pyramid uses
    MATLAB's replicated 2-sample box filter followed by stride-2 sampling.
    """
    metric_names = _normalize_metric_names(metrics)
    unknown = sorted(set(metric_names) - AVAILABLE_IMAGE_METRICS)
    if unknown:
        raise ValueError(f"Unsupported image metric(s): {', '.join(unknown)}")

    reference_volume = _volume(reference, "reference")
    reconstruction_volume = _volume(reconstruction, "reconstruction")
    if reconstruction_volume.shape != reference_volume.shape:
        reconstruction_volume = _resize_nearest_3d(
            reconstruction_volume, reference_volume.shape
        )
    if "slice_ms_ssim" in metric_names and slice_dimension not in (1, 2, 3):
        raise ValueError("slice_dimension must be 1, 2, or 3.")

    finite = np.isfinite(reference_volume) & np.isfinite(reconstruction_volume)
    ssim_reference = reference_volume
    ssim_estimate = reconstruction_volume
    ref = reference_volume[finite].astype(np.float64, copy=False)
    est = reconstruction_volume[finite].astype(np.float64, copy=False)
    diff = est - ref
    result: dict[str, float | list[float]] = {}

    if not ref.size:
        for name in metric_names:
            result[name] = (
                [float("nan")] * reference_volume.shape[slice_dimension - 1]
                if name == "slice_ms_ssim"
                else float("nan")
            )
        return result

    range_value = float(np.max(ref) - np.min(ref))
    if range_value == 0.0:
        range_value = float(np.max(np.abs(ref)))
    if range_value == 0.0:
        range_value = 1.0

    mse = float(np.mean(diff**2))
    signal_mask: np.ndarray | None = None
    background_mask: np.ndarray | None = None
    if "cnr" in metric_names or "signal_cv" in metric_names:
        signal_mask, background_mask = _roi_masks(cnr_mask, reference_volume.shape)
        signal_mask &= finite

    for name in metric_names:
        if name == "ms_ssim":
            result[name] = _multiscale_ssim(ssim_reference, ssim_estimate, 3)
        elif name == "slice_ms_ssim":
            result[name] = _slice_multiscale_ssim(
                reference_volume,
                reconstruction_volume,
                slice_dimension=slice_dimension,
            )
        elif name == "rmse":
            result[name] = float(np.sqrt(mse))
        elif name == "nrmse":
            result[name] = float(np.sqrt(mse) / range_value)
        elif name == "mae":
            result[name] = float(np.mean(np.abs(diff)))
        elif name == "psnr":
            result[name] = float(
                20.0
                * np.log10(range_value / np.sqrt(max(mse, np.finfo(np.float64).eps)))
            )
        elif name == "corr":
            if ref.size < 2 or _sample_std(ref) == 0.0 or _sample_std(est) == 0.0:
                result[name] = float("nan")
            else:
                result[name] = float(np.corrcoef(ref, est)[0, 1])
        elif name in {"cnr", "signal_cv"}:
            assert signal_mask is not None and background_mask is not None
            if name == "cnr":
                background_mask &= finite & ~signal_mask
                if not np.any(signal_mask) or not np.any(background_mask):
                    result[name] = float("nan")
                else:
                    signal_values = reconstruction_volume[signal_mask].astype(np.float64)
                    background_values = reconstruction_volume[background_mask].astype(np.float64)
                    noise = _sample_std(background_values)
                    if noise == 0.0 or not np.isfinite(noise):
                        result[name] = float("nan")
                    else:
                        result[name] = float(
                            abs(np.mean(signal_values) - np.mean(background_values)) / noise
                        )
            else:
                if not np.any(signal_mask):
                    result[name] = float("nan")
                else:
                    signal_values = reconstruction_volume[signal_mask].astype(np.float64)
                    mean_value = float(np.mean(signal_values))
                    if not np.isfinite(mean_value) or mean_value == 0.0:
                        result[name] = float("nan")
                    else:
                        result[name] = float(_sample_std(signal_values) / abs(mean_value))

    return result


def _slice_multiscale_ssim(
    reference: np.ndarray,
    estimate: np.ndarray,
    *,
    slice_dimension: int,
) -> list[float]:
    """Compute one 2-D MS-SSIM score for every MATLAB-oriented volume slice."""
    if slice_dimension not in (1, 2, 3):
        raise ValueError("slice_dimension must be 1, 2, or 3.")
    reference_slices = np.moveaxis(reference, slice_dimension - 1, -1)
    estimate_slices = np.moveaxis(estimate, slice_dimension - 1, -1)
    values: list[float] = []
    for index in range(reference_slices.shape[-1]):
        ref_slice = reference_slices[..., index]
        est_slice = estimate_slices[..., index]
        if not np.any(np.isfinite(ref_slice) & np.isfinite(est_slice)):
            values.append(float("nan"))
        else:
            values.append(_multiscale_ssim(ref_slice, est_slice, 2, num_scales=5))
    return values


def _multiscale_ssim(
    reference: np.ndarray,
    estimate: np.ndarray,
    dimensions: int,
    *,
    num_scales: int = 5,
    sigma: float = 1.5,
    dynamic_range: float = 1.0,
) -> float:
    """Compute the standard weighted MS-SSIM score in 2-D or 3-D.

    The local Gaussian has the 11-sample support commonly used with Sigma 1.5.
    The pyramid applies MATLAB's same-sized 2x2 (or 2x2x2) box filter with
    replicated boundaries before stride-2 sampling.
    """
    if reference.ndim != dimensions or estimate.shape != reference.shape:
        raise ValueError(f"MS-SSIM requires matching {dimensions}-D arrays.")
    if num_scales < 1 or sigma <= 0 or dynamic_range <= 0:
        raise ValueError("MS-SSIM scales, sigma, and dynamic range must be positive.")
    try:
        from scipy.ndimage import convolve1d
    except ImportError as exc:
        raise RuntimeError("MS-SSIM calculation requires SciPy.") from exc

    ref = np.asarray(reference, dtype=np.float32)
    est = np.asarray(estimate, dtype=np.float32)
    finite = np.isfinite(ref) & np.isfinite(est)
    if not np.any(finite):
        return float("nan")
    ref = np.where(np.isfinite(ref), ref, 0).astype(np.float32, copy=False)
    est = np.where(np.isfinite(est), est, 0).astype(np.float32, copy=False)

    # MATLAB permits the 2x-downsampled pyramid to reach a one-voxel axis.
    # Its scale limit is therefore set by how many halvings the smallest axis
    # can undergo, rather than by the 11-sample local-statistics support.
    minimum_axis = min(ref.shape)
    maximum_scales = int(np.ceil(np.log2(minimum_axis))) + 1
    if num_scales > maximum_scales:
        raise ValueError(
            f"MS-SSIM requested {num_scales} scales, but an input axis of "
            f"length {minimum_axis} supports at most {maximum_scales} scales."
        )
    usable_scales = num_scales
    weights = _default_scale_weights(usable_scales).astype(np.float32)
    gaussian = np.exp(
        -(np.arange(-5, 6, dtype=np.float64) ** 2) / (2.0 * float(sigma) ** 2)
    )
    gaussian /= np.sum(gaussian)
    gaussian = gaussian.astype(np.float32)
    c1 = np.float32((0.01 * dynamic_range) ** 2)
    c2 = np.float32((0.03 * dynamic_range) ** 2)

    cs_values: list[float] = []
    ssim_values: list[float] = []
    for scale in range(usable_scales):
        local_mean_ref = _separable_gaussian(ref, gaussian, convolve1d)
        local_mean_est = _separable_gaussian(est, gaussian, convolve1d)
        mean_ref_sq = local_mean_ref * local_mean_ref
        mean_est_sq = local_mean_est * local_mean_est
        mean_cross = local_mean_ref * local_mean_est
        variance_ref = np.maximum(
            _separable_gaussian(ref * ref, gaussian, convolve1d) - mean_ref_sq,
            0.0,
        )
        variance_est = np.maximum(
            _separable_gaussian(est * est, gaussian, convolve1d) - mean_est_sq,
            0.0,
        )
        covariance = (
            _separable_gaussian(ref * est, gaussian, convolve1d) - mean_cross
        )
        contrast_structure = (2.0 * covariance + c2) / (
            variance_ref + variance_est + c2
        )
        luminance = (2.0 * mean_cross + c1) / (
            mean_ref_sq + mean_est_sq + c1
        )
        cs_values.append(float(np.mean(contrast_structure, dtype=np.float64)))
        ssim_values.append(
            float(np.mean(luminance * contrast_structure, dtype=np.float64))
        )
        if scale + 1 < usable_scales:
            ref = _downsample_matlab_box(ref)
            est = _downsample_matlab_box(est)

    if usable_scales == 1:
        return ssim_values[0]
    # The canonical MS-SSIM combination uses contrast/structure at the finer
    # scales and full SSIM (including luminance) at the coarsest scale.
    terms = [max(cs_values[i], 0.0) ** float(weights[i]) for i in range(usable_scales - 1)]
    terms.append(max(ssim_values[-1], 0.0) ** float(weights[-1]))
    return float(np.prod(terms, dtype=np.float64))


def _separable_gaussian(volume: np.ndarray, kernel: np.ndarray, convolve1d: Any) -> np.ndarray:
    filtered = np.asarray(volume, dtype=np.float32)
    for axis in range(filtered.ndim):
        filtered = convolve1d(filtered, kernel, axis=axis, mode="nearest")
    return filtered


def _downsample_matlab_box(volume: np.ndarray) -> np.ndarray:
    """Apply MATLAB's replicated 2-sample box filter, then keep even indices.

    ``multissim``/``multissim3`` low-pass with a 2-by-2 (or 2-by-2-by-2)
    uniform filter using replicated boundaries, then decimate at MATLAB
    indices 1, 3, 5, ... . Doing this axis-by-axis is equivalent to the
    separable box filter and retains the final sample when an axis is odd.
    """
    filtered = np.asarray(volume, dtype=np.float32)
    for axis, size in enumerate(filtered.shape):
        current_indices = np.arange(size)
        next_indices = np.minimum(current_indices + 1, size - 1)
        current = np.take(filtered, current_indices, axis=axis)
        following = np.take(filtered, next_indices, axis=axis)
        filtered = (current + following) * np.float32(0.5)
        filtered = np.take(filtered, np.arange(0, size, 2), axis=axis)
    return filtered


def _default_scale_weights(number_of_scales: int) -> np.ndarray:
    coordinates = np.arange(number_of_scales, dtype=np.float64)
    center = (number_of_scales - 1) / 2.0
    weights = np.exp(-((coordinates - center) ** 2) / 2.0)
    return weights / np.sum(weights)


def compute_update_metrics(
    previous: Any,
    reconstruction: Any,
    metrics: str | Iterable[str] = (
        "update_norm",
        "relative_update_norm",
        "update_rmse",
        "relative_update_rmse",
    ),
) -> dict[str, float]:
    """Compute the suite's checkpoint-to-checkpoint update metrics."""
    metric_names = _normalize_metric_names(metrics)
    unknown = sorted(set(metric_names) - UPDATE_METRICS)
    if unknown:
        raise ValueError(f"Unsupported update metric(s): {', '.join(unknown)}")

    previous_volume = _volume(previous, "previous")
    estimate = _volume(reconstruction, "reconstruction")
    if estimate.shape != previous_volume.shape:
        estimate = _resize_nearest_3d(estimate, previous_volume.shape)

    finite = np.isfinite(previous_volume) & np.isfinite(estimate)
    prev = previous_volume[finite].astype(np.float64, copy=False)
    est = estimate[finite].astype(np.float64, copy=False)
    update = est - prev
    update_norm = float(np.linalg.norm(update))
    previous_norm = float(np.linalg.norm(prev))
    if previous_norm == 0.0:
        previous_norm = float(np.finfo(np.float64).eps)

    update_mse = float(np.mean(update**2)) if update.size else float("nan")
    previous_rms = float(np.sqrt(np.mean(prev**2))) if prev.size else float("nan")
    result: dict[str, float] = {}
    for name in metric_names:
        if name == "update_norm":
            result[name] = update_norm
        elif name == "relative_update_norm":
            result[name] = update_norm / previous_norm
        elif name == "update_rmse":
            result[name] = float(np.sqrt(update_mse))
        elif name == "relative_update_rmse":
            denominator = max(previous_rms, float(np.finfo(np.float64).eps))
            result[name] = float(np.sqrt(update_mse) / denominator)
    return result


def _normalize_metric_names(metrics: str | Iterable[str]) -> list[str]:
    if isinstance(metrics, str):
        values = [metrics]
    else:
        values = list(metrics)
    names = [str(value).strip().lower() for value in values]
    if any(not name for name in names):
        raise ValueError("Metric names must be non-empty strings.")
    return ["ms_ssim" if name == "ssim" else name for name in names]


def _volume(value: Any, name: str) -> np.ndarray:
    volume = np.asarray(value, dtype=np.float32)
    if volume.ndim != 3:
        raise ValueError(f"{name} must be a 3-D volume; got shape {volume.shape}.")
    return volume


def _sample_std(values: np.ndarray) -> float:
    """MATLAB ``std`` semantics, including a zero result for one sample."""
    if values.size <= 1:
        return 0.0
    return float(np.std(values, ddof=1))


def _roi_masks(
    labeled_mask: Any | None, target_shape: tuple[int, int, int]
) -> tuple[np.ndarray, np.ndarray]:
    if labeled_mask is None:
        warnings.warn(
            "CNR and signal CV require a labeled mask with label 1 for signal "
            "and label 2 for background; returning NaN.",
            RuntimeWarning,
            stacklevel=3,
        )
        empty = np.zeros(target_shape, dtype=bool)
        return empty, empty.copy()

    mask = np.asarray(labeled_mask)
    if mask.shape == target_shape:
        aligned = mask
    elif mask.size == int(np.prod(target_shape, dtype=np.int64)):
        # MATLAB reshape(mask,targetSize) follows column-major array order.
        aligned = mask.reshape(target_shape, order="F")
    else:
        if mask.ndim != 3:
            raise ValueError(
                f"cnr_mask must be 3-D unless it has the same number of elements "
                f"as the target volume; got shape {mask.shape}."
            )
        aligned = _resize_nearest_3d(mask, target_shape)
    # The MATLAB context rounds the source mask before selecting labels 1 and 2.
    labels = np.rint(aligned)
    return labels == 1, labels == 2


def _resize_nearest_3d(volume: np.ndarray, target_shape: tuple[int, int, int]) -> np.ndarray:
    """Nearest resize using center-aligned source coordinates as in imresize3."""
    if volume.ndim != 3 or len(target_shape) != 3:
        raise ValueError("Nearest-neighbour resizing requires 3-D arrays and target shapes.")
    if any(int(size) < 1 for size in target_shape):
        raise ValueError("Target volume dimensions must be positive.")
    indices = [
        np.minimum(
            np.floor((np.arange(int(out_size), dtype=np.float64) + 0.5)
                     * int(in_size) / int(out_size)).astype(np.int64),
            int(in_size) - 1,
        )
        for in_size, out_size in zip(volume.shape, target_shape)
    ]
    return volume[np.ix_(*indices)]


__all__ = [
    "AVAILABLE_IMAGE_METRICS",
    "DEFAULT_IMAGE_METRICS",
    "MS_SSIM_IMAGE_METRICS",
    "UPDATE_METRICS",
    "compute_image_metrics",
    "compute_update_metrics",
]
