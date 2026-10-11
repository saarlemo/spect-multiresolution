#!/usr/bin/env python3
"""Calibrate and run the NEMA or XCAT OSEM comparison models.

The MATLAB suite remains the reference workflow. This Python runner reuses
OMEGA's Python multiresolution projector and emits a portable NPZ file per
factor, including same-checkpoint full-data Poisson log-likelihood values.
"""

from __future__ import annotations

import argparse
import csv
import contextlib
import ctypes
import inspect
import json
import os
import platform
import re
import sys
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np


DEFAULT_FACTORS = (1, 2, 4, 8)
IMAGE_REFERENCE_METRICS = (
    "rmse",
    "nrmse",
    "mae",
    "psnr",
    "corr",
    "cnr",
    "signal_cv",
    "ms_ssim",
)
SLICE_REFERENCE_METRICS = ("slice_ms_ssim",)
AVAILABLE_REFERENCE_METRICS = IMAGE_REFERENCE_METRICS + SLICE_REFERENCE_METRICS
UPDATE_METRICS = (
    "update_norm",
    "relative_update_norm",
    "update_rmse",
    "relative_update_rmse",
)
METRIC_CSV_FIELDS = [
    "referenceType",
    "model",
    "iteration",
    "voxelFactor",
    *IMAGE_REFERENCE_METRICS,
    "slice_ms_ssim",
    "sliceDimension",
    "sliceIndex",
    *UPDATE_METRICS,
    "log_likelihood",
]


@dataclass(frozen=True)
class CaseSpec:
    name: str
    slug: str
    pitch_mm: float
    roi_size: tuple[int, int, int]
    roi_offset_pitches: tuple[int, int, int]
    efov_size_voxels: tuple[int, int, int]
    efov_shift_pitches: tuple[int, int, int]
    normalization_correction: bool
    use_mask_fp: bool
    energy_peak: tuple[float, float]
    energy_lower: tuple[float, float]
    energy_upper: tuple[float, float] | None
    fixed_ellipse: tuple[float, float, float, float, float] | None = None


CASE_SPECS = {
    "nema": CaseSpec(
        name="NEMA Veriton SPECT",
        slug="nema",
        pitch_mm=2.46,
        roi_size=(32, 32, 24),
        roi_offset_pitches=(-12, -8, 7),
        efov_size_voxels=(256, 256, 256),
        efov_shift_pitches=(16, 8, -4),
        normalization_correction=True,
        use_mask_fp=True,
        energy_peak=(130, 151),
        energy_lower=(111, 130),
        energy_upper=(151, 168),
    ),
    "xcat": CaseSpec(
        name="XCAT Veriton SPECT",
        slug="xcat",
        pitch_mm=2.46,
        roi_size=(48, 48, 48),
        roi_offset_pitches=(8, -16, 14),
        efov_size_voxels=(256, 256, 256),
        efov_shift_pitches=(8, -8, -16),
        normalization_correction=False,
        use_mask_fp=False,
        energy_peak=(129.5924987793, 150.60751342773),
        energy_lower=(108.57749938965, 129.5924987793),
        energy_upper=None,
        fixed_ellipse=(-25.23, 0.78, 158.90, 221.62, 2.0),
    ),
}


def _case_spec(args: argparse.Namespace | None = None) -> CaseSpec:
    case = str(getattr(args, "case", "nema")).strip().lower()
    try:
        return CASE_SPECS[case]
    except KeyError as exc:
        raise ValueError(f"Unsupported suite case {case!r}; choose one of {tuple(CASE_SPECS)}.") from exc


def _positive_factor(value: Any) -> float:
    """Normalize a voxel factor and reject values OMEGA cannot use."""
    try:
        factor = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"Voxel factor must be a positive number; got {value!r}.") from exc
    if not np.isfinite(factor) or factor <= 0:
        raise ValueError(f"Voxel factor must be finite and greater than zero; got {value!r}.")
    return factor


def _factor_token(value: Any) -> str:
    """Return a filesystem- and MATLAB-field-safe representation of a factor."""
    factor = _positive_factor(value)
    decimal = repr(factor)
    if "e" in decimal:
        mantissa, exponent = decimal.split("e", 1)
        if mantissa.endswith(".0"):
            mantissa = mantissa[:-2]
        mantissa = mantissa.replace(".", "p")
        exponent = exponent.removeprefix("+")
        exponent = "m" + exponent[1:] if exponent.startswith("-") else exponent
        return f"{mantissa}e{exponent}"
    if decimal.endswith(".0"):
        decimal = decimal[:-2]
    return decimal.replace(".", "p")


def _factor_display(value: Any) -> str:
    """Format a factor for labels and messages without a redundant .0."""
    factor = _positive_factor(value)
    decimal = repr(factor)
    return decimal[:-2] if decimal.endswith(".0") else decimal


def _matlab_multires_field(value: Any) -> str:
    return f"multires_{_factor_token(value)}x"


def _path_value(cli_value: str | None, env_name: str) -> Path | None:
    value = cli_value or os.environ.get(env_name)
    return Path(value).expanduser().resolve() if value else None


def _configured_roots(args: argparse.Namespace) -> tuple[Path, Path]:
    omega_root = _path_value(args.omega_python_root, "OMEGA_PYTHON_ROOT")
    veriton_root = _path_value(args.veriton_project_root, "VERITON_PROJECT_ROOT")
    if omega_root is None:
        raise ValueError("Set --omega-python-root or OMEGA_PYTHON_ROOT to OMEGA/source/Python.")
    if veriton_root is None:
        raise ValueError("Set --veriton-project-root or VERITON_PROJECT_ROOT to the VeritonCT checkout.")
    if not (omega_root / "omegatomo").is_dir():
        raise FileNotFoundError(f"OMEGA Python package was not found under {omega_root}.")
    if not (veriton_root / "veriton" / "loadVeritonData.py").is_file():
        raise FileNotFoundError(f"Veriton Python loader was not found under {veriton_root}.")
    for path in (veriton_root, omega_root):
        if str(path) not in sys.path:
            sys.path.insert(0, str(path))
    return omega_root, veriton_root


def _case_paths(
    args: argparse.Namespace, *, require_ground_truth: bool = True
) -> tuple[Path, Path, Path | None]:
    spec = _case_spec(args)
    case = spec.slug.upper()
    spect = _path_value(args.spect_dir, f"OMEGA_{case}_SPECT_DIR")
    ct = _path_value(args.ct_dir, f"OMEGA_{case}_CT_DIR")
    ground_truth = _path_value(args.ground_truth, f"OMEGA_{case}_GROUND_TRUTH_FILE")
    if ground_truth is None:
        ground_truth = _path_value(args.ground_truth, f"OMEGA_{case}_GROUND_TRUTH")

    if spec.slug == "nema":
        data_root = _path_value(args.tomodata_root, "OMEGA_TOMODATA_ROOT")
        if data_root is not None:
            patient_root = data_root / "Veriton" / "240430_Patient_20240430"
            spect = spect or patient_root / "Study_1" / "Scan_7" / "Bed_1"
            ct = ct or patient_root / "Study_1" / "Scan_5" / "Bed_1" / "Report_1"
            ground_truth = ground_truth or patient_root / "NEMA_attenuation_map.mat"
    else:
        shared = _path_value(args.data_dir, "OMEGA_XCAT_DATA_DIR")
        spect = spect or shared
        ct = ct or shared

    missing = []
    if spect is None:
        missing.append(f"--spect-dir or OMEGA_{case}_SPECT_DIR")
    if ct is None:
        missing.append(f"--ct-dir or OMEGA_{case}_CT_DIR")
    if ground_truth is None and require_ground_truth:
        missing.append(f"--ground-truth or OMEGA_{case}_GROUND_TRUTH_FILE")
    if missing:
        raise ValueError("Set " + ", ".join(missing) + (" or the case data root." if spec.slug == "nema" else "."))
    if not spect.is_dir():
        raise FileNotFoundError(f"{spec.slug.upper()} SPECT directory does not exist: {spect}")
    if not ct.is_dir():
        raise FileNotFoundError(f"{spec.slug.upper()} CT directory does not exist: {ct}")
    if ground_truth is not None and not ground_truth.is_file():
        raise FileNotFoundError(f"{spec.slug.upper()} ground-truth MAT file does not exist: {ground_truth}")
    return spect, ct, ground_truth


def _case_ground_truth_path(args: argparse.Namespace) -> Path:
    spec = _case_spec(args)
    case = spec.slug.upper()
    path = _path_value(args.ground_truth, f"OMEGA_{case}_GROUND_TRUTH_FILE")
    if path is None:
        path = _path_value(args.ground_truth, f"OMEGA_{case}_GROUND_TRUTH")
    if path is None and spec.slug == "nema":
        data_root = _path_value(args.tomodata_root, "OMEGA_TOMODATA_ROOT")
        if data_root is not None:
            path = data_root / "Veriton" / "240430_Patient_20240430" / "NEMA_attenuation_map.mat"
    if path is None:
        env_name = f"OMEGA_{case}_GROUND_TRUTH_FILE"
        raise ValueError(f"Set --ground-truth or {env_name}.")
    if not path.is_file():
        raise FileNotFoundError(f"{spec.slug.upper()} ground-truth MAT file does not exist: {path}")
    return path


def _case_reference_grids(
    options: Any | None = None,
    args: argparse.Namespace | None = None,
) -> tuple[Any, Any]:
    """Return scanner and original high-resolution ROI grids in OMEGA mm."""
    from reference import GridSpec

    spec = _case_spec(args)
    roi_center_values = np.asarray(spec.roi_offset_pitches, dtype=np.float64) * spec.pitch_mm
    default_roi = GridSpec(
        shape=spec.roi_size,
        spacing_mm=(spec.pitch_mm,) * 3,
        center_omega_mm=tuple(float(value) for value in roi_center_values),
    )
    if options is None:
        shape = spec.efov_size_voxels
        spacing = (spec.pitch_mm,) * 3
        shift = np.asarray(spec.efov_shift_pitches, dtype=np.float64) * spec.pitch_mm
        scanner_center_values = roi_center_values + shift
        full_grid = GridSpec(
            shape=shape,
            spacing_mm=spacing,
            center_omega_mm=tuple(float(value) for value in scanner_center_values),
        )
        return full_grid, default_roi
    if not bool(getattr(options, "useEFOV", False)):
        return GridSpec.from_options(options), default_roi
    full_grid = GridSpec.from_options(options, full_extended_fov=True)
    roi_grid = GridSpec.from_options(options, original_roi=True)
    return full_grid, roi_grid


def _checkpoint_volume(volume: np.ndarray, iteration_index: int, iteration_count: int) -> np.ndarray:
    if volume.ndim == 3 and iteration_count == 1:
        return np.asarray(volume, dtype=np.float32)
    if volume.ndim != 4 or volume.shape[-1] != iteration_count:
        raise ValueError(
            f"Expected a 3D volume or {iteration_count} checkpoints; got shape {volume.shape}."
        )
    return np.asarray(volume[:, :, :, iteration_index], dtype=np.float32)


def _context_slice_geometry(
    full_grid: Any,
    roi_grid: Any,
    dimension: int,
    slice_index: int | None,
) -> dict[str, Any]:
    """Map an ROI slice and rectangle onto MATLAB's full-grid convention."""
    axis = int(dimension) - 1
    if axis not in (0, 1, 2):
        raise ValueError("Full-FOV context slice dimension must be 1, 2, or 3.")
    roi_size = np.asarray(roi_grid.shape, dtype=np.int64)
    high_index = (int(roi_size[axis]) - 1) // 2 if slice_index is None else int(slice_index)
    if high_index < 0 or high_index >= roi_size[axis]:
        raise ValueError(
            f"Context slice index {high_index} is outside ROI dimension {dimension} "
            f"with size {roi_size[axis]}."
        )

    full_spacing = np.asarray(full_grid.spacing_mm, dtype=np.float64)
    roi_spacing = np.asarray(roi_grid.spacing_mm, dtype=np.float64)
    full_min = np.asarray(full_grid.center_omega_mm, dtype=np.float64) - (
        np.asarray(full_grid.shape, dtype=np.float64) * full_spacing / 2.0
    )
    roi_min = np.asarray(roi_grid.center_omega_mm, dtype=np.float64) - (
        roi_size.astype(np.float64) * roi_spacing / 2.0
    )
    full_center0 = full_min + full_spacing / 2.0
    roi_center0 = roi_min + roi_spacing / 2.0
    starts = np.empty(3, dtype=np.int64)
    for dimension_axis in range(3):
        roi_centers = roi_center0[dimension_axis] + np.arange(
            roi_size[dimension_axis], dtype=np.float64
        ) * roi_spacing[dimension_axis]
        source_coordinates = (roi_centers - full_center0[dimension_axis]) / full_spacing[dimension_axis]
        nearest = np.floor(source_coordinates + 0.5).astype(np.int64)
        starts[dimension_axis] = nearest[0]
        if np.any(nearest != starts[dimension_axis] + np.arange(roi_size[dimension_axis])):
            raise ValueError("ROI and scanner grids do not map to a contiguous full-FOV rectangle.")
    stops = starts + roi_size
    if np.any(starts < 0) or np.any(stops > np.asarray(full_grid.shape, dtype=np.int64)):
        raise ValueError("The high-resolution ROI falls outside the scanner grid.")

    if axis == 0:
        row_axis, column_axis = 2, 1
    elif axis == 1:
        row_axis, column_axis = 2, 0
    else:
        row_axis, column_axis = 0, 1
    rectangle = np.asarray(
        [
            starts[column_axis] + 0.5,
            starts[row_axis] + 0.5,
            roi_size[column_axis],
            roi_size[row_axis],
        ],
        dtype=np.float64,
    )
    return {
        "axis": axis,
        "high_index": high_index,
        "full_index": int(starts[axis] + high_index),
        "starts": starts,
        "stops": stops,
        "row_axis": row_axis,
        "column_axis": column_axis,
        "rectangle": rectangle,
    }


def _oriented_slice(volume: np.ndarray, axis: int, index: int) -> np.ndarray:
    image = np.take(volume, index, axis=axis)
    return image.T if axis in (0, 1) else image


def _pad_roi_slice(
    roi_volume: np.ndarray,
    full_shape: tuple[int, int, int],
    geometry: dict[str, Any],
) -> np.ndarray:
    """Embed one ROI plane in a zero-filled full-grid context plane."""
    axis = int(geometry["axis"])
    roi_plane = _oriented_slice(roi_volume, axis, int(geometry["high_index"]))
    row_axis = int(geometry["row_axis"])
    column_axis = int(geometry["column_axis"])
    starts = np.asarray(geometry["starts"], dtype=np.int64)
    stops = np.asarray(geometry["stops"], dtype=np.int64)
    image = np.zeros((full_shape[row_axis], full_shape[column_axis]), dtype=np.float32)
    image[starts[row_axis]:stops[row_axis], starts[column_axis]:stops[column_axis]] = roi_plane
    return image


def _nearest_resize_volume(volume: np.ndarray, target_shape: tuple[int, int, int]) -> np.ndarray:
    if volume.shape == target_shape:
        return volume
    resized = volume
    for axis, target_size in enumerate(target_shape):
        if resized.shape[axis] == target_size:
            continue
        indices = np.floor(
            (np.arange(target_size, dtype=np.float64) + 0.5) * resized.shape[axis] / target_size
        ).astype(np.int64)
        indices = np.clip(indices, 0, resized.shape[axis] - 1)
        resized = np.take(resized, indices, axis=axis)
    return resized


def _assemble_multiresolution_slice(
    volumes: list[np.ndarray],
    options: Any,
    iteration_index: int,
    geometry: dict[str, Any],
) -> np.ndarray:
    """Assemble one context plane from physical OMEGA slabs."""
    n_volumes = len(volumes)
    if all(hasattr(options, key) for key in ("FOVxOrig", "FOVyOrig", "axialFOVOrig", "NxOrig", "NyOrig", "NzOrig")):
        voxel_size = np.asarray(
            [options.FOVxOrig, options.FOVyOrig, options.axialFOVOrig], dtype=np.float64
        ) / np.asarray([options.NxOrig, options.NyOrig, options.NzOrig], dtype=np.float64)
    else:
        voxel_size = np.asarray([options.dx[0], options.dy[0], options.dz[0]], dtype=np.float64)
    origins = np.column_stack(
        [np.asarray(getattr(options, axis), dtype=np.float64).reshape(-1)[:n_volumes]
         for axis in ("bx", "by", "bz")]
    )
    full_min = np.min(origins, axis=0)
    full_shape = tuple(
        max(int(np.asarray(getattr(options, name)).reshape(-1)[0]), 1)
        for name in ("NxFull", "NyFull", "NzFull")
    )
    axis = int(geometry["axis"])
    row_axis = int(geometry["row_axis"])
    column_axis = int(geometry["column_axis"])
    full_index = int(geometry["full_index"])
    image = np.zeros((full_shape[row_axis], full_shape[column_axis]), dtype=np.float32)
    fov_columns = [
        np.asarray(getattr(options, key), dtype=np.float64).reshape(-1)[:n_volumes]
        for key in ("FOVa_x", "FOVa_y", "axial_fov")
    ]
    for volume_index, volume in enumerate(volumes):
        target_shape = tuple(
            max(int(np.floor(fov[volume_index] / voxel_size[axis] + 0.5)), 1)
            for axis, fov in enumerate(fov_columns)
        )
        slab = _nearest_resize_volume(
            np.asarray(volume[:, :, :, iteration_index], dtype=np.float32), target_shape
        )
        first = np.floor((origins[volume_index] - full_min) / voxel_size + 0.5).astype(np.int64)
        last = first + np.asarray(target_shape, dtype=np.int64)
        if full_index < first[axis] or full_index >= last[axis]:
            continue
        plane = _oriented_slice(slab, axis, full_index - int(first[axis]))
        out_row_first = max(int(first[row_axis]), 0)
        out_row_last = min(int(last[row_axis]), full_shape[row_axis])
        out_column_first = max(int(first[column_axis]), 0)
        out_column_last = min(int(last[column_axis]), full_shape[column_axis])
        if out_row_first >= out_row_last or out_column_first >= out_column_last:
            continue
        in_row_first = out_row_first - int(first[row_axis])
        in_column_first = out_column_first - int(first[column_axis])
        image[out_row_first:out_row_last, out_column_first:out_column_last] = plane[
            in_row_first:in_row_first + out_row_last - out_row_first,
            in_column_first:in_column_first + out_column_last - out_column_first,
        ]
    return image


def _full_fov_slice_series(
    method: str,
    volumes: list[np.ndarray] | np.ndarray,
    options: Any,
    full_grid: Any,
    roi_grid: Any,
    dimension: int,
    slice_index: int | None,
) -> tuple[np.ndarray, dict[str, Any]]:
    geometry = _context_slice_geometry(full_grid, roi_grid, dimension, slice_index)
    if method == "full_fov":
        checkpoints = np.asarray(volumes, dtype=np.float32)
        full_shape = tuple(int(size) for size in full_grid.shape)
        if checkpoints.shape[:3] != full_shape:
            raise ValueError(
                f"Full-FOV checkpoints have shape {checkpoints.shape[:3]}, expected {full_shape}."
            )
        images = np.stack(
            [_oriented_slice(checkpoints[:, :, :, slot], geometry["axis"], geometry["full_index"])
             for slot in range(checkpoints.shape[-1])],
            axis=-1,
        )
    elif method == "truncated":
        checkpoints = np.asarray(volumes, dtype=np.float32)
        images = np.stack(
            [_pad_roi_slice(checkpoints[:, :, :, slot], tuple(full_grid.shape), geometry)
             for slot in range(checkpoints.shape[-1])],
            axis=-1,
        )
    else:
        multiresolution_volumes = [np.asarray(volume) for volume in volumes]
        iteration_count = int(multiresolution_volumes[0].shape[-1])
        image_frames = []
        for slot in range(iteration_count):
            image_frames.append(
                _assemble_multiresolution_slice(multiresolution_volumes, options, slot, geometry)
            )
        images = np.stack(image_frames, axis=-1)
        if images.shape[:2] != tuple(full_grid.shape[axis] for axis in (geometry["row_axis"], geometry["column_axis"])):
            raise ValueError("Assembled multiresolution grid does not match the requested context slice.")
    metadata = {
        "iterations": list(range(1, images.shape[-1] + 1)),
        "slice_dimension": int(dimension),
        "high_resolution_slice_index": int(geometry["high_index"] + 1),
        "full_fov_slice_index": int(geometry["full_index"] + 1),
        "high_resolution_rectangle": geometry["rectangle"].tolist(),
    }
    return np.asarray(images, dtype=np.float32), metadata


def _multiresolution_volume_names(options: Any) -> list[str]:
    axial = bool(getattr(options, "axialEFOV", False))
    transaxial = bool(getattr(options, "transaxialEFOV", False))
    if axial and transaxial:
        names = ["high_resolution", "low_z", "high_z", "low_x", "high_x", "low_y", "high_y"]
    elif transaxial:
        names = ["high_resolution", "low_x", "high_x", "low_y", "high_y"]
    elif axial:
        names = ["high_resolution", "low_z", "high_z"]
    else:
        names = ["high_resolution"]
    expected = int(getattr(options, "nMultiVolumes", 0)) + 1
    if len(names) != expected:
        raise ValueError(
            f"OMEGA resolved {expected} multiresolution volumes, but the geometry implies {len(names)}."
        )
    return names


def _image_metric_records(
    reference_volume: np.ndarray,
    labeled_mask: np.ndarray,
    reconstruction_volumes: np.ndarray,
    model: str,
    factor: int | float,
    iteration_count: int,
    slice_dimension: int = 3,
    metrics: tuple[str, ...] | list[str] | None = None,
) -> tuple[list[dict[str, Any]], dict[str, np.ndarray]]:
    from image_metrics import compute_image_metrics

    selected_metrics = tuple(metrics or AVAILABLE_REFERENCE_METRICS)
    scalar_metrics = tuple(name for name in selected_metrics if name in IMAGE_REFERENCE_METRICS)
    include_slice_metric = "slice_ms_ssim" in selected_metrics
    records: list[dict[str, Any]] = []
    metric_values = {
        name: np.empty(iteration_count, dtype=np.float64)
        for name in scalar_metrics
    }
    for slot in range(iteration_count):
        estimate = _checkpoint_volume(reconstruction_volumes, slot, iteration_count)
        values = compute_image_metrics(
            reference_volume,
            estimate,
            labeled_mask,
            metrics=selected_metrics,
            slice_dimension=slice_dimension,
        )
        iteration = slot + 1
        for name in scalar_metrics:
            metric_values[name][slot] = float(values[name])
        if scalar_metrics:
            record = {
                "referenceType": "true_ground_truth",
                "model": model,
                "iteration": iteration,
                "voxelFactor": factor,
            }
            record.update({name: metric_values[name][slot] for name in scalar_metrics})
            records.append(record)
        if include_slice_metric:
            for slice_index, value in enumerate(values["slice_ms_ssim"], start=1):
                records.append({
                    "referenceType": "true_ground_truth",
                    "model": model,
                    "iteration": iteration,
                    "voxelFactor": factor,
                    "sliceDimension": slice_dimension,
                    "sliceIndex": slice_index,
                    "slice_ms_ssim": float(value),
                })
    return records, metric_values


def _selected_image_metrics(args: argparse.Namespace) -> tuple[str, ...]:
    requested = getattr(args, "image_metrics", None)
    if requested is None:
        return AVAILABLE_REFERENCE_METRICS
    selected = tuple(dict.fromkeys(str(name).strip().lower() for name in requested))
    unknown = sorted(set(selected) - set(AVAILABLE_REFERENCE_METRICS))
    if unknown:
        raise ValueError(f"Unsupported image metric(s): {', '.join(unknown)}")
    if not selected:
        raise ValueError("Select at least one image metric, or use --skip-image-metrics.")
    return selected


def _initial_roi_value(options: Any) -> float:
    """Return MATLAB suite's scalar initial value (1 for nonuniform x0)."""
    initial = np.asarray(getattr(options, "x0", []))
    if initial.size and np.all(initial == initial.reshape(-1)[0]):
        return float(initial.reshape(-1)[0])
    return 1.0


def _update_metric_records(
    reconstruction_volumes: np.ndarray,
    model: str,
    factor: int | float,
    iteration_count: int,
    metric_names: list[str] | tuple[str, ...],
    initial_volume: np.ndarray,
) -> tuple[list[dict[str, Any]], dict[str, np.ndarray]]:
    """Compute optional checkpoint-to-checkpoint metrics on the ROI series."""
    from image_metrics import compute_update_metrics

    records: list[dict[str, Any]] = []
    metric_values = {
        name: np.empty(iteration_count, dtype=np.float64) for name in metric_names
    }
    for slot in range(iteration_count):
        estimate = _checkpoint_volume(reconstruction_volumes, slot, iteration_count)
        previous = (
            initial_volume
            if slot == 0
            else _checkpoint_volume(reconstruction_volumes, slot - 1, iteration_count)
        )
        values = compute_update_metrics(previous, estimate, metrics=metric_names)
        record = {
            "referenceType": "previous_iteration",
            "model": model,
            "iteration": slot + 1,
            "voxelFactor": factor,
        }
        for name in metric_names:
            metric_values[name][slot] = float(values[name])
            record[name] = metric_values[name][slot]
        records.append(record)
    return records, metric_values


def _active_unknown_records(
    options: Any, model: str, factor: int | float
) -> list[dict[str, Any]]:
    """Count finalized OMEGA reconstruction unknowns in each image volume."""
    # Python OMEGA keeps finalized grid arrays on the options object; its
    # ``param`` member is a ctypes structure containing scalar ABI fields.
    param = options

    def option_value(name: str, default: Any = None) -> Any:
        if isinstance(param, dict):
            return param.get(name, default)
        return getattr(param, name, default)

    dimensions: list[np.ndarray] = []
    dimension_names = ("Nx", "Ny", "Nz")
    for name in dimension_names:
        value = option_value(name)
        if value is None or np.asarray(value).size == 0:
            raise ValueError(f"Active-unknown reporting requires finalized OMEGA {name} dimensions.")
        dimensions.append(np.asarray(value, dtype=np.int64).reshape(-1))
    volume_count = max(values.size for values in dimensions)
    expanded_dimensions = []
    for name, values in zip(dimension_names, dimensions):
        if values.size == 1:
            values = np.repeat(values, volume_count)
        elif values.size != volume_count:
            raise ValueError(
                f"Finalized OMEGA {name} has {values.size} entries for {volume_count} volumes."
            )
        if np.any(values < 1):
            raise ValueError(f"Finalized OMEGA {name} dimensions must be positive.")
        expanded_dimensions.append(values)
    nx, ny, nz = expanded_dimensions
    volume_sizes = nx * ny * nz
    n_multi = int(option_value("nMultiVolumes", volume_count - 1))
    if n_multi + 1 != volume_count:
        raise ValueError(
            f"OMEGA reports {n_multi} additional volumes but finalized dimensions contain {volume_count}."
        )

    raw_partitions = np.asarray(option_value("partitions", 1)).reshape(-1)
    if raw_partitions.size == 0:
        partitions = 1
    elif raw_partitions.size > 1:
        partitions = int(raw_partitions.size)
    else:
        partitions = max(1, int(raw_partitions[0]))
    use_mask = bool(option_value("useMaskBP", False))
    raw_mask = option_value("maskBP", None)
    if not use_mask:
        partition_masks = [None] * partitions
    else:
        if raw_mask is None:
            raise ValueError("OMEGA enables useMaskBP but exposes no finalized maskBP.")
        if isinstance(raw_mask, (list, tuple)) and len(raw_mask) == partitions:
            partition_masks = [np.asarray(mask).ravel(order="F") for mask in raw_mask]
        else:
            mask = np.asarray(raw_mask).ravel(order="F")
            if mask.size == 1:
                partition_masks = [mask] * partitions
            else:
                allowed = {int(np.sum(volume_sizes))}
                if volume_count == 1:
                    allowed.add(int(nx[0] * ny[0]))
                per_partition = mask.size // partitions if mask.size % partitions == 0 else -1
                if per_partition not in allowed:
                    raise ValueError(
                        f"Finalized maskBP contains {mask.size} values; expected one of "
                        f"{sorted(allowed)} per partition across {partitions} partitions."
                    )
                partition_masks = [
                    mask[index * per_partition : (index + 1) * per_partition]
                    for index in range(partitions)
                ]

    if n_multi == 0:
        roles = ["main"]
    elif n_multi == 2:
        roles = ["main", "axial_negative", "axial_positive"]
    elif n_multi == 4:
        roles = [
            "main",
            "transaxial_x_negative",
            "transaxial_x_positive",
            "transaxial_y_negative",
            "transaxial_y_positive",
        ]
    elif n_multi == 6:
        roles = [
            "main",
            "axial_negative",
            "axial_positive",
            "transaxial_x_negative",
            "transaxial_x_positive",
            "transaxial_y_negative",
            "transaxial_y_positive",
        ]
    else:
        roles = [f"volume_{index}" for index in range(volume_count)]

    records: list[dict[str, Any]] = []
    for partition_index, mask in enumerate(partition_masks, start=1):
        if mask is None:
            active_counts = volume_sizes.copy()
        elif mask.size == 1:
            active_counts = volume_sizes * mask[0]
        elif volume_count == 1 and mask.size == int(nx[0] * ny[0]):
            active_counts = np.asarray([np.sum(mask) * nz[0]], dtype=np.float64)
        else:
            if mask.size != int(np.sum(volume_sizes)):
                raise ValueError(
                    f"Finalized BP mask has {mask.size} values, but finalized volumes require "
                    f"{int(np.sum(volume_sizes))}."
                )
            active_counts = np.asarray(
                [np.sum(mask[int(np.sum(volume_sizes[:i])) : int(np.sum(volume_sizes[: i + 1]))])
                 for i in range(volume_count)],
                dtype=np.float64,
            )
        total_active = float(np.sum(active_counts))
        total_voxels = int(np.sum(volume_sizes))
        for index in range(volume_count):
            records.append({
                "model": model,
                "voxelFactor": factor,
                "partition": partition_index,
                "volumeIndex": index,
                "volumeRole": roles[index],
                "activeVoxels": float(active_counts[index]),
                "totalVoxels": int(volume_sizes[index]),
                "activeFraction": float(active_counts[index] / volume_sizes[index]),
                "methodActiveVoxels": total_active,
                "methodTotalVoxels": total_voxels,
            })
    return records


ACTIVE_UNKNOWN_CSV_FIELDS = [
    "model",
    "voxelFactor",
    "partition",
    "volumeIndex",
    "volumeRole",
    "activeVoxels",
    "totalVoxels",
    "activeFraction",
    "methodActiveVoxels",
    "methodTotalVoxels",
]


def _add_likelihood_metric_records(
    records: list[dict[str, Any]],
    likelihood: dict[str, Any] | None,
    model: str,
    factor: int | float,
) -> None:
    if likelihood is None:
        return
    for iteration, value in zip(likelihood["iterations"], likelihood["values"]):
        records.append({
            "referenceType": "measurements",
            "model": model,
            "iteration": int(iteration),
            "voxelFactor": factor,
            "log_likelihood": float(value),
        })


def recompute_metrics(args: argparse.Namespace) -> Path:
    """Rebuild reference and likelihood rows from a saved factor NPZ."""
    input_path = Path(args.input).expanduser().resolve()
    if not input_path.is_file():
        raise FileNotFoundError(f"Reconstruction NPZ does not exist: {input_path}")
    with np.load(input_path, allow_pickle=False) as saved:
        metadata = json.loads(str(saved["metadata_json"].item()))
        model = str(metadata.get("model", "multiresolution"))
        factor = float(metadata["factor"]) if "factor" in metadata else float("nan")
        iteration_count = int(metadata["iterations"])
        high_resolution = np.asarray(saved["high_resolution"], dtype=np.float32)
        likelihood = None
        if "log_likelihood_values" in saved.files:
            likelihood = {
                "iterations": np.asarray(saved["log_likelihood_iterations"], dtype=np.int32),
                "values": np.asarray(saved["log_likelihood_values"], dtype=np.float64),
            }

    ground_truth_path = _case_ground_truth_path(args)
    from reference import load_cnr_mask, load_ground_truth

    selected_image_metrics = _selected_image_metrics(args)
    full_grid, roi_grid = _case_reference_grids(args=args)
    reference = load_ground_truth(ground_truth_path, full_grid, roi_grid)
    if reference.high_resolution_volume is None:
        raise ValueError("Ground-truth MAT file did not provide a high-resolution ROI volume.")
    cnr_context = None
    if any(name in selected_image_metrics for name in ("cnr", "signal_cv")):
        cnr_context = load_cnr_mask(
            ground_truth_path,
            full_grid,
            roi_grid,
            require_background="cnr" in selected_image_metrics,
        )
    records, values = _image_metric_records(
        reference.high_resolution_volume,
        cnr_context.high_resolution_mask if cnr_context is not None else None,
        high_resolution,
        model,
        factor,
        iteration_count,
        slice_dimension=int(getattr(args, "slice_metric_dimension", 3)),
        metrics=selected_image_metrics,
    )
    update_values: dict[str, np.ndarray] = {}
    if args.update_metrics:
        initial_volume = np.full(
            tuple(high_resolution.shape[:3]),
            float(metadata.get("initial_value", 1.0)),
            dtype=np.float32,
        )
        update_records, update_values = _update_metric_records(
            high_resolution,
            model,
            factor,
            iteration_count,
            args.update_metrics,
            initial_volume,
        )
        records.extend(update_records)
    _add_likelihood_metric_records(records, likelihood, model, factor)

    output_path = (
        Path(args.output_csv).expanduser().resolve()
        if args.output_csv
        else input_path.parent / "metrics.csv"
    )
    _write_csv(
        output_path,
        records,
        METRIC_CSV_FIELDS,
    )
    metadata_path = output_path.with_name(output_path.stem + "_metadata.json")
    _write_json(metadata_path, {
        "source_npz": str(input_path),
        "ground_truth": str(ground_truth_path),
        "metrics_csv": str(output_path),
        "image_metrics": {key: value.tolist() for key, value in values.items()},
        "update_metrics": {key: value.tolist() for key, value in update_values.items()},
        "recomputed_metrics": list(selected_image_metrics) + list(update_values) + (["log_likelihood"] if likelihood is not None else []),
        "slice_metric_dimension": int(getattr(args, "slice_metric_dimension", 3)),
        "ms_ssim_implementation": "MathWorks defaults with replicated 2-sample box-filter pyramid; seeded MATLAB R2026a fixtures differed by <= 5e-6 volumetrically and <= 9e-6 per slice",
    })
    return output_path


def _load_mat_variable(path: Path, variable: str) -> np.ndarray:
    """Read a named MAT variable from v7 or v7.3 files in MATLAB axis order."""
    try:
        from scipy.io import loadmat

        try:
            data = loadmat(path, variable_names=[variable])
            if variable in data:
                return np.asarray(data[variable])
        except (NotImplementedError, ValueError):
            pass
    except ImportError as exc:
        raise RuntimeError("SciPy is required to read the Veriton PSF and reference MAT files.") from exc

    try:
        import h5py
    except ImportError as exc:
        raise RuntimeError(
            f"{path} is a MATLAB v7.3 file; install h5py to read its '{variable}' variable."
        ) from exc
    with h5py.File(path, "r") as handle:
        if variable not in handle:
            raise KeyError(f"Variable '{variable}' was not found in {path}.")
        value = np.asarray(handle[variable])
    if value.ndim > 1:
        value = value.transpose(tuple(reversed(range(value.ndim))))
    return value


def _load_psf(options: Any, veriton_root: Path) -> None:
    from scipy.io import loadmat

    psf_path = Path(os.environ.get("VERITON_PSF_PATH", veriton_root / "psf" / "99mTc.mat"))
    if not psf_path.is_file():
        raise FileNotFoundError(f"Veriton type-2 PSF calibration was not found: {psf_path}")
    try:
        psf = loadmat(psf_path, variable_names=["gFilter", "gFilterSpacing"])
        options.gFilter = np.asfortranarray(psf["gFilter"], dtype=np.float32)
        options.gFilterSpacing = np.asarray(psf["gFilterSpacing"], dtype=np.float32).reshape(-1)
    except (NotImplementedError, ValueError):
        options.gFilter = np.asfortranarray(_load_mat_variable(psf_path, "gFilter"), dtype=np.float32)
        options.gFilterSpacing = np.asarray(
            _load_mat_variable(psf_path, "gFilterSpacing"), dtype=np.float32
        ).reshape(-1)
    if options.gFilter.size == 0 or options.gFilterSpacing.size != 3:
        raise ValueError(f"Invalid gFilter/gFilterSpacing in {psf_path}.")
    options.veritonPSFPath = str(psf_path)


def _load_data_loader() -> Any:
    from veriton.loadVeritonData import loadVeritonData

    return loadVeritonData


def _set_extended_grid_geometry(options: Any, spec: CaseSpec) -> None:
    """Match the suite's configured EFOV size while retaining the ROI grid."""
    original_counts = np.asarray(
        [options.NxOrig, options.NyOrig, options.NzOrig], dtype=np.float64
    ).reshape(-1)
    original_fov = np.asarray(
        [options.FOVxOrig, options.FOVyOrig, options.axialFOVOrig], dtype=np.float64
    ).reshape(-1)
    extended_fov = np.asarray(options.eFOVSize, dtype=np.float64).reshape(-1)
    if original_counts.size != 3 or original_fov.size != 3 or extended_fov.size != 3:
        raise ValueError("OMEGA did not retain the original ROI and extended-FOV geometry.")
    if np.any(original_counts < 1) or np.any(original_fov <= 0) or np.any(extended_fov <= 0):
        raise ValueError("OMEGA returned invalid original or extended-FOV dimensions.")
    spacing = original_fov / original_counts
    counts = np.floor(extended_fov / spacing + 0.5).astype(np.int64)
    expected_counts = np.asarray(spec.efov_size_voxels, dtype=np.int64)
    if not np.array_equal(counts, expected_counts):
        raise ValueError(
            f"The configured extended FOV resolves to {tuple(counts)}, expected {tuple(expected_counts)}."
        )
    options.FOVa_x, options.FOVa_y, options.axial_fov = extended_fov.tolist()
    options.Nx, options.Ny, options.Nz = (int(value) for value in counts)
    shift = np.asarray(options.eFOVShift, dtype=np.float64).reshape(3)
    if all(hasattr(options, name) for name in ("eFOVShift_Nx", "eFOVShift_Ny", "eFOVShift_Nz")):
        shift_voxels = shift / spacing
        shift_indices = np.sign(shift_voxels) * np.floor(np.abs(shift_voxels) + 0.5)
        options.eFOVShift_Nx, options.eFOVShift_Ny, options.eFOVShift_Nz = (
            int(value) for value in shift_indices
        )


def _forward_projector(options: Any) -> Any:
    """Adapt to OMEGA versions with and without the ``timestep`` argument."""
    forward_project = options.forwardProject
    try:
        parameters = inspect.signature(forward_project).parameters
    except (TypeError, ValueError):
        parameters = {}
    if "timestep" in parameters:
        return lambda image, subset: forward_project(image, subset=subset, timestep=0)
    return lambda image, subset: forward_project(image, subset=subset)


def _base_options(
    args: argparse.Namespace,
    factor: int | float | None,
    full_fov: bool = False,
    *,
    require_ground_truth: bool = True,
) -> Any:
    omega_root, veriton_root = _configured_roots(args)
    spec = _case_spec(args)
    from omegatomo.projector import proj
    from omegatomo.util import CTEFOVCorrection

    spect_dir, ct_dir, _ = _case_paths(
        args, require_ground_truth=require_ground_truth
    )
    options = proj.projectorClass()
    options.SPECT = True
    options.machine_name = "Veriton-CT"
    options.fpath = str(spect_dir)
    options.fpathCT = str(ct_dir)
    options.nHeads = 12
    options.CORtoDetectorSurface = 10.56
    options.cr_p = 9.525
    options.dPitchX = spec.pitch_mm
    options.dPitchY = spec.pitch_mm
    options.nRowsD = 16
    options.nColsD = 128

    options.Nx, options.Ny, options.Nz = spec.roi_size
    options.FOVa_x = spec.roi_size[0] * spec.pitch_mm
    options.FOVa_y = spec.roi_size[1] * spec.pitch_mm
    options.axial_fov = spec.roi_size[2] * spec.pitch_mm
    options.oOffsetX = spec.roi_offset_pitches[0] * spec.pitch_mm
    options.oOffsetY = spec.roi_offset_pitches[1] * spec.pitch_mm
    options.oOffsetZ = spec.roi_offset_pitches[2] * spec.pitch_mm
    options.flipImageX = False
    options.flipImageY = False
    options.flipImageZ = False
    options.useTotLength = True

    options.eFOVSize = np.asarray(spec.efov_size_voxels, dtype=np.float32) * spec.pitch_mm
    options.eFOVShift = np.asarray(spec.efov_shift_pitches, dtype=np.float32) * spec.pitch_mm
    options.transaxialEFOV = True
    options.axialEFOV = True
    if full_fov:
        options.useEFOV = False
        options.useMultiResolutionVolumes = False
        options.storeMultiResolution = False
        options.Nx, options.Ny, options.Nz = spec.efov_size_voxels
        options.FOVa_x, options.FOVa_y, options.axial_fov = options.eFOVSize.tolist()
        options.oOffsetX += float(options.eFOVShift[0])
        options.oOffsetY += float(options.eFOVShift[1])
        options.oOffsetZ += float(options.eFOVShift[2])
    else:
        factor = _positive_factor(factor)
        options.useEFOV = True
        options.useMultiResolutionVolumes = True
        options.storeMultiResolution = True
        options.multiResolutionScale = 1.0 / factor

    options.attenuation_correction = True
    options.CT_attenuation = True
    options.normalization_correction = spec.normalization_correction
    options.useMaskFP = spec.use_mask_fp
    options.scatter_correction = True
    options.eWin = np.asarray(spec.energy_peak, dtype=np.float32)
    options.eWinL = np.asarray(spec.energy_lower, dtype=np.float32)
    options.eWinU = (
        np.asarray(spec.energy_upper, dtype=np.float32)
        if spec.energy_upper is not None
        else np.empty(0, dtype=np.float32)
    )
    options.corrections_during_reconstruction = True

    options.colL = 14.05
    options.colR = 1.03 / 2
    options.colD = 0.1
    options.iR = 3.8
    options.colFxy = np.inf
    options.colFz = np.inf
    options.nRays = 1
    options.projector_type = 2
    options.partitions = 1

    options.name = "veriton_ct_multires_comparison"
    options.verbose = 1
    options.implementation = 2
    options.useCUDA = True
    # The Python CUDA/HIP projector uses CuPy; useCUDA selects the native
    # reconstruction library but does not enable this Python array backend.
    options.useCuPy = True
    options.useCPU = False
    options.deviceNum = 0
    options.Niter = int(args.iterations)
    options.save_iter = False
    # OMEGA uses zero-based saveNIter entries and reserves a final output slot.
    # Request every iteration; OMEGA removes the final index from saveNIter and
    # still saves that last iteration into the reserved slot.
    options.saveNIter = np.arange(options.Niter, dtype=np.uint32)
    options.subsets = 12
    options.subsetType = 9
    options.useMAD = True
    options.useImages = True
    options.OSEM = True
    options.enforcePositivity = True
    options.use_64bit_atomics = False
    options.useMaskBP = not full_fov
    options.maskBPType = "ellipse"
    options.global_factor = 1.0
    options.loadTOF = False
    options.gatedMode = "none"

    if not full_fov:
        corrected_options = CTEFOVCorrection(options)
        if corrected_options is not None:
            options = corrected_options
        _set_extended_grid_geometry(options, spec)
        if np.any(np.asarray(options.eFOVShift, dtype=np.float64) != 0) and not hasattr(
            options, "eFOVShift_Nx"
        ):
            raise RuntimeError(
                "This comparison uses a shifted extended FOV, but the configured OMEGA Python "
                "projector does not expose eFOVShift_Nx. Use an OMEGA version with eFOVShift support."
            )
    load_veriton_data = _load_data_loader()
    load_veriton_data(options)
    _load_psf(options, veriton_root)
    if spec.fixed_ellipse is not None:
        center_x, center_y, radius_x, radius_y, power = spec.fixed_ellipse
        options.ellipseCenterX = center_x
        options.ellipseCenterY = center_y
        options.ellipseCenterZ = 0.0
        options.ellipseRadiusX = radius_x
        options.ellipseRadiusY = radius_y
        options.ellipseRadiusZ = float(options.axial_fov) / 2.0
        options.ellipsePower = power
    if not full_fov:
        _make_ellipse_backprojection_mask(options)

    _validate_loaded_options(options, full_fov=full_fov, args=args)
    options.omegaPythonRoot = str(omega_root)
    options.veritonProjectRoot = str(veriton_root)
    return options


def _make_ellipse_backprojection_mask(options: Any) -> None:
    """Port VeritonCT's voxel-center ellipse BP mask builder for Python."""
    # CTEFOVCorrection stores the primary high-resolution grid in entry 0,
    # followed by the lower-resolution side slabs. The MATLAB helper samples
    # the mask on that primary grid before OMEGA packs it across the volumes.
    counts = np.asarray(
        [np.asarray(options.Nx).reshape(-1)[0],
         np.asarray(options.Ny).reshape(-1)[0],
         np.asarray(options.Nz).reshape(-1)[0]],
        dtype=np.int64,
    )
    fov = np.asarray(
        [np.asarray(options.FOVa_x).reshape(-1)[0],
         np.asarray(options.FOVa_y).reshape(-1)[0],
         np.asarray(options.axial_fov).reshape(-1)[0]],
        dtype=np.float64,
    )
    center = np.asarray(
        [options.ellipseCenterX, options.ellipseCenterY, options.ellipseCenterZ], dtype=np.float64
    )
    radii = np.asarray(
        [options.ellipseRadiusX, options.ellipseRadiusY, options.ellipseRadiusZ], dtype=np.float64
    )
    if counts.size != 3 or np.any(counts < 1):
        raise ValueError("The ellipse mask requires positive full-grid Nx, Ny, and Nz values.")
    if fov.size != 3 or np.any(~np.isfinite(fov)) or np.any(fov <= 0):
        raise ValueError("The ellipse mask requires finite positive FOV dimensions.")
    if np.any(~np.isfinite(center)) or np.any(~np.isfinite(radii)) or np.any(radii <= 0):
        raise ValueError(
            "Veriton loader did not provide finite scanner ellipse geometry; check its reconstruction metadata."
        )
    if float(options.ellipsePower) != 2.0:
        raise ValueError("The suite's scanner ellipse BP mask requires ellipsePower=2.")

    grid_center = np.asarray([options.oOffsetX, options.oOffsetY, options.oOffsetZ], dtype=np.float64)
    grid_center += np.asarray(options.eFOVShift, dtype=np.float64).reshape(3)
    spacing = fov / counts
    x = (np.arange(counts[0], dtype=np.float64) + 0.5) * spacing[0] - fov[0] / 2 + grid_center[0]
    y = (np.arange(counts[1], dtype=np.float64) + 0.5) * spacing[1] - fov[1] / 2 + grid_center[1]
    z = (np.arange(counts[2], dtype=np.float64) + 0.5) * spacing[2] - fov[2] / 2 + grid_center[2]
    xx, yy = np.meshgrid((x - center[0]) / radii[0], (y - center[1]) / radii[1], indexing="ij")
    transverse = xx * xx + yy * yy <= 1.0
    axial = np.abs(z - center[2]) <= radii[2]
    options.maskBP = np.asfortranarray(transverse[:, :, None] & axial[None, None, :], dtype=np.uint8)
    options.useMaskBP = True
    options.maskBPZ = int(counts[2])


def _validate_loaded_options(
    options: Any, full_fov: bool, args: argparse.Namespace | None = None
) -> None:
    spec = _case_spec(args)
    expected = spec.efov_size_voxels
    primary_grid = tuple(
        int(np.asarray(axis).reshape(-1)[0])
        for axis in (options.Nx, options.Ny, options.Nz)
    )
    if primary_grid != expected:
        raise ValueError(
            f"The {spec.slug.upper()} extended-FOV grid did not resolve to {expected} voxels."
        )
    attenuation = np.asarray(options.vaimennus)
    if not options.attenuation_correction or not options.CT_attenuation or attenuation.size == 0:
        raise ValueError("The Veriton loader did not provide image-domain CT attenuation.")
    if bool(options.normalization_correction) != spec.normalization_correction:
        raise ValueError(
            f"The {spec.slug.upper()} detector normalization setting changed during data loading."
        )
    if bool(options.useMaskFP) != spec.use_mask_fp:
        raise ValueError(f"The {spec.slug.upper()} FP mask setting changed during data loading.")
    if spec.normalization_correction:
        normalization = np.asarray(options.normalization)
        if normalization.size != 16 * 128 * 12 or int(options.normZ) != 12:
            raise ValueError("The Veriton loader must provide one normalization plane per detector head.")
    if spec.use_mask_fp:
        if not options.useMaskFP:
            raise ValueError(f"{spec.slug.upper()} reconstruction requires the FP sensitivity mask.")
        if np.asarray(options.maskFP).size != 16 * 128 * 12:
            raise ValueError("The Veriton FP sensitivity mask must contain one detector plane per head.")
    if not options.corrections_during_reconstruction:
        raise ValueError(f"{spec.slug.upper()} reconstruction requires in-model corrections.")
    if not hasattr(options, "gFilter") or np.asarray(options.gFilter).size == 0:
        raise ValueError("The Veriton type-2 PSF calibration is missing.")
    if np.asarray(getattr(options, "gFilterSpacing", [])).size != 3:
        raise ValueError("The Veriton PSF calibration must define three gFilterSpacing values.")
    if not full_fov:
        expected_mask = spec.efov_size_voxels
        if tuple(np.asarray(options.maskBP).shape) != expected_mask or not np.any(options.maskBP):
            raise ValueError(
                f"The {spec.slug.upper()} ellipse BP mask must be nonempty with shape {expected_mask}."
            )


def _baseline_options(args: argparse.Namespace, method: str, gain: float) -> tuple[Any, Any, Any]:
    """Build full-FOV or truncated-FOV OSEM options from the shared NEMA setup."""
    if method not in {"full_fov", "truncated"}:
        raise ValueError("Baseline method must be 'full_fov' or 'truncated'.")
    spec = _case_spec(args)
    options = _base_options(args, factor=2)
    from reference import sample_to_grid

    full_grid, roi_grid = _case_reference_grids(options, args)
    full_mask = np.asarray(options.maskBP, dtype=np.uint8)
    options.useEFOV = False
    options.useMultiResolutionVolumes = False
    options.storeMultiResolution = False
    options.global_factor = gain
    options.multiResolutionScale = 1.0
    if method == "full_fov":
        options.Nx, options.Ny, options.Nz = full_grid.shape
        full_fov = tuple(full_grid.spacing_mm[i] * full_grid.shape[i] for i in range(3))
        options.FOVa_x, options.FOVa_y, options.axial_fov = full_fov
        options.oOffsetX, options.oOffsetY, options.oOffsetZ = full_grid.center_omega_mm
        options.maskBP = np.asfortranarray(full_mask)
        options.maskBPZ = int(full_grid.shape[2])
    else:
        options.Nx, options.Ny, options.Nz = spec.roi_size
        options.FOVa_x = spec.roi_size[0] * spec.pitch_mm
        options.FOVa_y = spec.roi_size[1] * spec.pitch_mm
        options.axial_fov = spec.roi_size[2] * spec.pitch_mm
        options.oOffsetX, options.oOffsetY, options.oOffsetZ = roi_grid.center_omega_mm
        full_attenuation = np.asarray(options.vaimennus, dtype=np.float32)
        if full_attenuation.shape != full_grid.shape:
            if full_attenuation.size != int(np.prod(full_grid.shape)):
                raise ValueError(
                    "The image-domain attenuation map does not match the full scanner grid; "
                    f"got {full_attenuation.shape}, expected {full_grid.shape}."
                )
            full_attenuation = full_attenuation.reshape(full_grid.shape, order="F")
        options.vaimennus = np.asfortranarray(
            sample_to_grid(
                full_attenuation,
                full_grid,
                roi_grid,
                interpolation="linear",
                fill_value=0.0,
            ),
            dtype=np.float32,
        )
        cropped_mask = sample_to_grid(
            full_mask, full_grid, roi_grid, interpolation="nearest", fill_value=0
        )
        options.maskBP = np.asfortranarray(cropped_mask != 0, dtype=np.uint8)
        options.maskBPZ = int(roi_grid.shape[2])
        if not np.any(options.maskBP):
            raise ValueError("The truncated-FOV ellipse BP mask is empty after cropping.")
    options.useMaskBP = True
    options.Niter = int(args.iterations)
    options.save_iter = False
    options.saveNIter = np.arange(options.Niter, dtype=np.uint32)
    return options, full_grid, roi_grid


def prepare_attenuation_template(args: argparse.Namespace) -> Path:
    """Save the loader-aligned scanner-grid CT map as an editable MAT template."""
    try:
        from scipy.io import savemat
    except ImportError as exc:
        raise RuntimeError("Attenuation-template export requires SciPy.") from exc

    options = _base_options(
        args,
        factor=2,
        require_ground_truth=False,
    )
    full_grid, _ = _case_reference_grids(options, args)
    attenuation = np.asarray(options.vaimennus, dtype=np.float32)
    if attenuation.shape != full_grid.shape:
        if attenuation.size != int(np.prod(full_grid.shape, dtype=np.int64)):
            raise ValueError(
                "The loader attenuation map does not match the scanner grid: "
                f"got {attenuation.shape}, expected {full_grid.shape}."
            )
        attenuation = attenuation.reshape(full_grid.shape, order="F")
    if np.any(~np.isfinite(attenuation)):
        raise ValueError("The loader attenuation map contains nonfinite values.")

    fov = np.asarray(full_grid.spacing_mm) * np.asarray(full_grid.shape)
    grid = {
        "size": np.asarray(full_grid.shape, dtype=np.float64),
        "FOVa_x": float(fov[0]),
        "FOVa_y": float(fov[1]),
        "axial_fov": float(fov[2]),
        "spacingMm": np.asarray(full_grid.spacing_mm, dtype=np.float64),
        "centerOmegaMm": np.asarray(full_grid.center_omega_mm, dtype=np.float64),
        "coordinateSystem": "OMEGA scanner coordinates",
    }
    metadata = {
        "case": _case_spec(args).name,
        "mapVariable": "alignedCtMuMap",
        "sourceField": "vaimennus",
        "muUnits": "1/mm",
        "mapGrid": grid,
        "fullFovSize": np.asarray(full_grid.shape, dtype=np.float64),
        "templateUse": (
            "Edit alignedCtMuMap or a copy of it into activity values, then "
            "use the MAT file as the ground-truth input."
        ),
    }
    output_path = Path(args.output).expanduser().resolve()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    savemat(
        output_path,
        {
            "alignedCtMuMap": np.asarray(attenuation, dtype=np.float32),
            "grid": grid,
            "metadata": metadata,
        },
        do_compression=True,
        long_field_names=True,
        oned_as="row",
    )
    return output_path


def _as_numpy(value: Any) -> np.ndarray:
    if hasattr(value, "detach"):
        value = value.detach().cpu().numpy()
    elif hasattr(value, "get"):
        value = value.get()
    return np.asarray(value)


def _flatten_frames(value: Any) -> np.ndarray:
    if isinstance(value, (list, tuple)):
        if not value:
            return np.empty(0, dtype=np.float64)
        return np.concatenate([_as_numpy(frame).ravel(order="F") for frame in value])
    return _as_numpy(value).ravel(order="F")


def _device_vector(options: Any, values: np.ndarray) -> Any:
    values = np.asarray(values, dtype=np.float32).reshape(-1, order="F")
    if options.useCUDA and options.useCuPy:
        import cupy as cp

        return cp.asarray(values)
    return values


def _uses_additive_correction(options: Any) -> bool:
    ordinary_poisson = bool(getattr(options, "ordinaryPoisson", True))
    corrections_during_reconstruction = bool(
        getattr(options, "corrections_during_reconstruction", True)
    )
    randoms_correction = bool(getattr(options, "randoms_correction", False))
    scatter_correction = bool(getattr(options, "scatter_correction", False)) and bool(
        getattr(options, "subtract_scatter", False)
    )
    return (
        (randoms_correction or scatter_correction)
        and ordinary_poisson
        and corrections_during_reconstruction
        and not bool(getattr(options, "reconstruct_trues", False))
        and not bool(getattr(options, "reconstruct_scatter", False))
    )


def _uses_calibration_additive_correction(options: Any) -> bool:
    """Match MATLAB's projection-calibration correction selection."""
    return (
        (bool(getattr(options, "randoms_correction", False))
         or bool(getattr(options, "scatter_correction", False)))
        and bool(getattr(options, "ordinaryPoisson", True))
        and bool(getattr(options, "corrections_during_reconstruction", True))
        and not bool(getattr(options, "reconstruct_trues", False))
        and not bool(getattr(options, "reconstruct_scatter", False))
    )


def _preprocessed_projection_mask(
    options: Any, raw_detector_mask: np.ndarray, detector_vector: np.ndarray
) -> np.ndarray:
    rows = int(options.nRowsD)
    columns = int(options.nColsD)
    projections = int(options.nProjections)
    per_image = rows * columns
    if raw_detector_mask.size == 0 or not options.useMaskFP:
        return np.ones(per_image * projections, dtype=bool)
    if raw_detector_mask.size == per_image:
        by_projection = np.repeat(raw_detector_mask.reshape(per_image, 1), projections, axis=1)
    elif raw_detector_mask.size == per_image * projections:
        by_projection = raw_detector_mask.reshape((per_image, projections), order="F")
    elif raw_detector_mask.size == per_image * int(options.nHeads):
        detector_map = raw_detector_mask.reshape((rows, columns, int(options.nHeads)), order="F")
        detector_vector = np.asarray(detector_vector, dtype=np.int64).reshape(-1)
        if detector_vector.size != projections:
            raise ValueError("DetectorVector does not match the static NEMA projection count.")
        by_projection = detector_map[:, :, detector_vector].reshape((per_image, projections), order="F")
    else:
        raise ValueError("maskFP cannot be expanded to the NEMA measurement domain.")
    index = getattr(options, "index", np.arange(projections))
    if isinstance(index, (list, tuple)):
        index = index[0] if index else np.arange(projections)
    index = np.asarray(index, dtype=np.int64).reshape(-1)
    if index.size != projections or np.any(index < 0) or np.any(index >= projections):
        raise ValueError("OMEGA's subset index is not a full projection permutation.")
    return np.asarray(by_projection[:, index], dtype=bool).ravel(order="F")


def calibrate(args: argparse.Namespace) -> dict[str, Any]:
    """Reproduce the suite's full-FOV projection-space gain calculation."""
    spec = _case_spec(args)
    ground_truth_path = _case_ground_truth_path(args)
    options = _base_options(args, factor=None, full_fov=True)
    from reference import load_ground_truth

    full_grid, _ = _case_reference_grids(options, args)
    reference = load_ground_truth(ground_truth_path, full_grid)
    ground_truth = reference.full_volume
    if ground_truth is None:
        raise ValueError(
            "Projection calibration requires ground_truth on the full scanner grid; "
            "an ROI-only reference cannot be used."
        )
    ground_truth = np.asarray(ground_truth, dtype=np.float32)
    if np.any(~np.isfinite(ground_truth)) or np.any(ground_truth < 0) or not np.any(ground_truth > 0):
        raise ValueError("Ground truth must contain finite, nonnegative, nonzero kBq/mL activity.")

    options.useMaskBP = False
    options.maskBP = np.empty(0, dtype=np.uint8)
    options.global_factor = 1.0
    raw_detector_mask = np.asarray(getattr(options, "maskFP", [])).copy()
    detector_vector = np.asarray(getattr(options, "DetectorVector", [])).copy()
    options.addProjector()
    # initProj performs OMEGA's correction loading, subset parsing, prepass,
    # and device setup before its public forwardProject API is used.
    options.initProj()
    forward_project = _forward_projector(options)

    measured = _flatten_frames(options.SinM).astype(np.float64, copy=False)
    additive = (
        _flatten_frames(options.SinDelayed).astype(np.float64, copy=False)
        if _uses_calibration_additive_correction(options)
        and getattr(options, "SinDelayed", None) is not None
        else np.empty(0, dtype=np.float64)
    )
    if additive.size == 0 or (additive.size == 1 and additive[0] == 0):
        additive = np.zeros_like(measured)
    if additive.size != measured.size:
        raise ValueError(f"SinDelayed has {additive.size} values but SinM has {measured.size}.")
    included = _preprocessed_projection_mask(options, raw_detector_mask, detector_vector)
    if included.size != measured.size:
        raise ValueError(f"maskFP expands to {included.size} values but SinM has {measured.size}.")

    projected_parts = []
    device_ground_truth = _device_vector(options, ground_truth)
    for subset in range(int(options.subsets)):
        projected_parts.append(
            _flatten_frames(forward_project(device_ground_truth, subset)).astype(
                np.float64, copy=False
            )
        )
    projected = np.concatenate(projected_parts)
    if projected.size != measured.size:
        raise ValueError(f"Forward projection has {projected.size} bins but SinM has {measured.size}.")

    finite = np.isfinite(measured) & np.isfinite(additive) & np.isfinite(projected)
    if np.any(included & ~finite) or np.any(measured[included] < 0) or np.any(additive[included] < 0):
        raise ValueError("Calibration measurements, additive corrections, and projection must be finite and nonnegative.")
    projected = np.maximum(projected, 0.0)
    measured_counts = float(np.sum(measured[included], dtype=np.float64))
    additive_counts = float(np.sum(additive[included], dtype=np.float64))
    projected_counts = float(np.sum(projected[included], dtype=np.float64))
    if measured_counts <= additive_counts or projected_counts <= 0:
        raise ValueError("Projection calibration has nonpositive net counts or forward-projection sum.")
    gain = (measured_counts - additive_counts) / projected_counts

    spacing = np.asarray(options.eFOVSize, dtype=np.float64) / np.asarray(spec.efov_size_voxels)
    activity_mbq = float(np.sum(ground_truth, dtype=np.float64) * np.prod(spacing) / 1_000_000.0)
    return {
        "gain": float(gain),
        "ground_truth": str(ground_truth_path),
        "ground_truth_variable": reference.variable_name,
        "ground_truth_source_grid": None if reference.source_grid is None else {
            "shape": reference.source_grid.shape,
            "spacing_mm": reference.source_grid.spacing_mm,
            "center_omega_mm": reference.source_grid.center_omega_mm,
        },
        "case": spec.name,
        "ground_truth_units": "kBq/mL",
        "reconstruction_units": "kBq/mL",
        "formula": "(sum(measured)-sum(additive))/sum(A*ground_truth)",
        "measured_counts": measured_counts,
        "additive_counts": additive_counts,
        "net_measured_counts": measured_counts - additive_counts,
        "uncalibrated_projected_counts": projected_counts,
        "included_bins": int(np.count_nonzero(included)),
        "total_bins": int(included.size),
        "ground_truth_total_activity_mbq": activity_mbq,
        "omega_python_root": str(options.omegaPythonRoot),
        "veriton_project_root": str(options.veritonProjectRoot),
        "created_utc_epoch": time.time(),
    }


def _write_json(path: Path, contents: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile("w", encoding="utf-8", dir=path.parent, delete=False) as handle:
        json.dump(contents, handle, indent=2, sort_keys=True)
        handle.write("\n")
        temporary = Path(handle.name)
    temporary.replace(path)


@contextlib.contextmanager
def _capture_process_output(path: Path):
    """Capture Python and native OMEGA stdout/stderr to a raw run log."""
    path.parent.mkdir(parents=True, exist_ok=True)
    sys.stdout.flush()
    sys.stderr.flush()
    try:
        ctypes.CDLL(None).fflush(None)
    except (AttributeError, OSError):
        pass
    saved_stdout = os.dup(1)
    saved_stderr = os.dup(2)
    try:
        with path.open("w", encoding="utf-8", buffering=1) as log:
            os.dup2(log.fileno(), 1)
            os.dup2(log.fileno(), 2)
            try:
                yield
            finally:
                sys.stdout.flush()
                sys.stderr.flush()
                try:
                    ctypes.CDLL(None).fflush(None)
                except (AttributeError, OSError):
                    pass
    finally:
        os.dup2(saved_stdout, 1)
        os.dup2(saved_stderr, 2)
        os.close(saved_stdout)
        os.close(saved_stderr)


_ITERATION_TIME_RE = re.compile(
    r"Iteration\s+(\d+)\s+complete in\s+([0-9.eE+-]+)\s+seconds?",
    flags=re.IGNORECASE,
)


def _parse_iteration_timing(
    log_path: Path, method: str, factor: int | float
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    cumulative = 0.0
    for line in log_path.read_text(encoding="utf-8", errors="replace").splitlines():
        match = _ITERATION_TIME_RE.search(line)
        if not match:
            continue
        iteration = int(match.group(1))
        elapsed = float(match.group(2))
        cumulative += elapsed
        rows.append({
            "method": method,
            "iteration": iteration,
            "elapsedSeconds": elapsed,
            "cumulativeSeconds": cumulative,
            "rawLogFile": str(log_path),
            "source": "OMEGA verbose log",
            "voxelFactor": factor,
        })
    summary = {
        "method": method,
        "voxelFactor": factor,
        "expectedIterationCount": None,
        "parsedIterationCount": len(rows),
        "timingParsed": bool(rows),
        "wallClockSeconds": None,
        "verbosity": 2,
        "rawLogFile": str(log_path),
    }
    return rows, summary


def _write_csv(path: Path, rows: list[dict[str, Any]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        "w", encoding="utf-8", newline="", dir=path.parent, delete=False
    ) as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
        temporary = Path(handle.name)
    temporary.replace(path)


def _export_iteration_volumes_mat(
    output_root: Path, spec: CaseSpec, npz_paths: list[Path]
) -> Path:
    """Write MATLAB's top-level ``iterationVolumes`` checkpoint structure."""
    try:
        from scipy.io import savemat
    except ImportError as exc:
        raise RuntimeError("MAT checkpoint export requires SciPy.") from exc

    reference_comparisons = {
        "trueGroundTruth": False,
        "previousIteration": False,
        "measurements": False,
    }
    iteration_volumes: dict[str, Any] = {"referenceIteration": "true_ground_truth"}
    context_slice_images: dict[str, Any] = {}
    context_case_count = 0
    for path in npz_paths:
        with np.load(path, allow_pickle=False) as saved:
            metadata = json.loads(str(saved["metadata_json"].item()))
            model = str(metadata["model"])
            if model == "multiresolution":
                field_name = _matlab_multires_field(metadata["factor"])
            else:
                field_name = model
            volumes = np.asarray(saved["high_resolution"], dtype=np.float32)
            if volumes.ndim != 4:
                raise ValueError(
                    f"{path} stores high_resolution with shape {volumes.shape}; expected [x,y,z,iterations]."
                )
            case_data: dict[str, Any] = {
                "iterations": np.arange(1, volumes.shape[-1] + 1, dtype=np.float64),
                "volumes": volumes,
                "initialVolume": np.full(
                    volumes.shape[:3],
                    float(metadata.get("initial_value", 1.0)),
                    dtype=np.float32,
                ),
            }
            if "log_likelihood_values" in saved.files:
                case_data["logLikelihoodIterations"] = np.asarray(
                    saved["log_likelihood_iterations"], dtype=np.float64
                )
                case_data["logLikelihoodValues"] = np.asarray(
                    saved["log_likelihood_values"], dtype=np.float64
                )
                reference_comparisons["measurements"] = True
            reference_comparisons["trueGroundTruth"] |= bool(metadata.get("image_metrics"))
            reference_comparisons["previousIteration"] |= bool(metadata.get("update_metrics"))
            iteration_volumes[field_name] = case_data
            if "full_fov_slices" in saved.files and metadata.get("full_fov_slice"):
                context_case_count += 1
                slice_metadata = metadata["full_fov_slice"]
                if not context_slice_images:
                    context_slice_images = {
                        "iterations": np.asarray(slice_metadata["iterations"], dtype=np.float64),
                        "sliceDimension": float(slice_metadata["slice_dimension"]),
                        "highResolutionRectangle": np.asarray(
                            slice_metadata["high_resolution_rectangle"], dtype=np.float64
                        ),
                        "highResolutionSliceIndex": float(
                            slice_metadata["high_resolution_slice_index"]
                        ),
                        "fullFovSliceIndex": float(slice_metadata["full_fov_slice_index"]),
                    }
                elif (
                    int(context_slice_images["sliceDimension"]) != int(slice_metadata["slice_dimension"])
                    or int(context_slice_images["highResolutionSliceIndex"])
                    != int(slice_metadata["high_resolution_slice_index"])
                    or int(context_slice_images["fullFovSliceIndex"])
                    != int(slice_metadata["full_fov_slice_index"])
                    or not np.array_equal(
                        context_slice_images["highResolutionRectangle"],
                        np.asarray(slice_metadata["high_resolution_rectangle"], dtype=np.float64),
                    )
                ):
                    raise ValueError("Model NPZ files use different full-FOV context slice selections.")
                slice_series = np.asarray(saved["full_fov_slices"], dtype=np.float32)
                expected_context_iterations = len(slice_metadata["iterations"])
                if slice_series.ndim != 3 or slice_series.shape[-1] != expected_context_iterations:
                    raise ValueError(f"{path} has malformed full-FOV context slice checkpoints.")
                if any(
                    isinstance(existing, np.ndarray)
                    and existing.ndim == 3
                    and existing.shape != slice_series.shape
                    for existing in context_slice_images.values()
                ):
                    raise ValueError("Model NPZ files have different full-FOV context slice shapes.")
                context_slice_images[field_name] = slice_series

    if context_case_count not in (0, len(npz_paths)):
        raise ValueError("MAT checkpoint export found only a partial set of full-FOV context slices.")
    iteration_volumes["referenceComparisons"] = reference_comparisons
    if context_slice_images:
        iteration_volumes["fullFovSliceImages"] = context_slice_images
    output_path = output_root / f"{spec.slug}_python_iteration_volumes.mat"
    savemat(
        output_path,
        {"iterationVolumes": iteration_volumes},
        do_compression=True,
        long_field_names=True,
        oned_as="column",
    )
    return output_path


def _export_matlab_results_mat(
    output_root: Path,
    spec: CaseSpec,
    npz_paths: list[Path],
    iteration_volumes_path: Path,
) -> Path:
    """Write a minimal MATLAB ``results`` wrapper for metric recomputation."""
    try:
        from scipy.io import savemat
    except ImportError as exc:
        raise RuntimeError("MAT results export requires SciPy.") from exc

    case_arrays: dict[str, np.ndarray] = {}
    saved_metadata: list[dict[str, Any]] = []
    reference_volume: np.ndarray | None = None
    signal_mask: np.ndarray | None = None
    background_mask: np.ndarray | None = None
    context_slice_arrays: dict[str, np.ndarray] = {}
    context_slice_metadata: dict[str, dict[str, Any]] = {}
    counts: list[int] = []
    for path in npz_paths:
        with np.load(path, allow_pickle=False) as saved:
            metadata = json.loads(str(saved["metadata_json"].item()))
            model = str(metadata["model"])
            if model == "multiresolution":
                case_name = _matlab_multires_field(metadata["factor"])
                volume_key = "high_resolution"
            else:
                case_name = model
                volume_key = "high_resolution"
            volumes = np.asarray(saved[volume_key], dtype=np.float32)
            if volumes.ndim != 4:
                raise ValueError(
                    f"{path} stores {volume_key} with shape {volumes.shape}; expected [x,y,z,iterations]."
                )
            case_arrays[case_name] = volumes
            counts.append(int(volumes.shape[-1]))
            saved_metadata.append(metadata)
            if reference_volume is None and "reference_high_resolution" in saved.files:
                reference_volume = np.asarray(saved["reference_high_resolution"], dtype=np.float32)
            if signal_mask is None and "cnr_signal_mask" in saved.files:
                signal_mask = np.asarray(saved["cnr_signal_mask"], dtype=bool)
            if background_mask is None and "cnr_background_mask" in saved.files:
                background_mask = np.asarray(saved["cnr_background_mask"], dtype=bool)
            if "full_fov_slices" in saved.files and metadata.get("full_fov_slice"):
                context_slice_arrays[case_name] = np.asarray(
                    saved["full_fov_slices"], dtype=np.float32
                )
                context_slice_metadata[case_name] = metadata["full_fov_slice"]

    if (
        not case_arrays
        or len(set(counts)) != 1
        or len({tuple(volumes.shape[:3]) for volumes in case_arrays.values()}) != 1
    ):
        raise ValueError("MAT results export requires matching checkpoint counts and ROI shapes.")
    iteration_count = counts[0]
    roi_shape = next(iter(case_arrays.values())).shape[:3]
    if reference_volume is not None and reference_volume.shape != roi_shape:
        raise ValueError(
            f"Saved reference shape {reference_volume.shape} does not match checkpoint ROI {roi_shape}."
        )
    if signal_mask is not None and signal_mask.shape != roi_shape:
        raise ValueError(f"Saved CNR signal mask shape {signal_mask.shape} does not match ROI {roi_shape}.")
    if background_mask is not None and background_mask.shape != roi_shape:
        raise ValueError(
            f"Saved CNR background mask shape {background_mask.shape} does not match ROI {roi_shape}."
        )
    if context_slice_arrays and len(context_slice_arrays) != len(npz_paths):
        raise ValueError("MAT results export found only a partial set of full-FOV context slices.")
    plot_iteration = min(4, iteration_count)
    comparison_iterations = [
        iteration for iteration in (1, 2, 4, 8, 16, 32) if iteration <= iteration_count
    ]
    slice_volumes = {
        name: np.asarray(volumes[:, :, :, plot_iteration - 1], dtype=np.float32)
        for name, volumes in case_arrays.items()
    }

    metrics: list[str] = []
    if reference_volume is not None:
        metrics = [
            "ms_ssim",
            "slice_ms_ssim",
            "nrmse",
            "rmse",
            "mae",
            "psnr",
            "corr",
        ]
        if signal_mask is not None and background_mask is not None:
            metrics.extend(["cnr", "signal_cv"])
    if all("log_likelihood" in item for item in saved_metadata):
        metrics.append("log_likelihood")
    update_metrics = sorted({
        name
        for item in saved_metadata
        for name in item.get("update_metrics", [])
    })
    metrics.extend(name for name in update_metrics if name not in metrics)
    slice_metric_dimensions = {
        int(item.get("slice_metric_dimension", 3))
        for item in saved_metadata
    }
    if len(slice_metric_dimensions) != 1:
        raise ValueError(
            "MAT results export requires every worker to use the same slice-metric dimension."
        )
    slice_metric_dimension = next(iter(slice_metric_dimensions))

    config: dict[str, Any] = {
        "metrics": np.asarray(metrics, dtype=object),
        "comparisonIterations": np.asarray(comparison_iterations, dtype=np.float64),
        "reconstructionIterations": float(iteration_count),
        "experimentName": f"{spec.slug}_python",
        "outputDir": str(output_root / "matlab_plots"),
        "slicePlotIteration": float(plot_iteration),
        "sliceDimension": 3.0,
        "sliceIndex": np.empty((0, 0), dtype=np.float64),
        "sliceMetricDimension": float(slice_metric_dimension),
        "shareSliceColorScale": True,
        "sliceFigureSize": np.asarray([[1000.0, 1000.0]]),
        "metricTimingFigureSize": np.asarray([[600.0, 400.0]]),
        "colormap": "gray",
        "showPlotTitles": False,
        "useLatexInterpreter": True,
        "logIterationTiming": False,
        "plotIterationTiming": False,
    }
    results: dict[str, Any] = {
        "config": config,
        "iterationVolumeFile": str(iteration_volumes_path.resolve()),
        "resultsFile": str((output_root / f"{spec.slug}_python_results.mat").resolve()),
        "metricsFile": "",
        # MATLAB's plot entry point expects this field. It remains empty until
        # mr_compare_recompute_metrics constructs a MATLAB table from checkpoints.
        "metrics": np.empty((0, 0), dtype=np.float64),
        "sliceVolumes": slice_volumes,
        "runMode": "python_export",
    }
    if reference_volume is not None:
        results["groundTruth"] = {
            "enabled": True,
            "highResolutionVolume": reference_volume,
        }
    else:
        results["groundTruth"] = {"enabled": False}
    if context_slice_arrays:
        first_context_metadata = next(iter(context_slice_metadata.values()))
        expected_signature = (
            int(first_context_metadata["slice_dimension"]),
            int(first_context_metadata["high_resolution_slice_index"]),
            int(first_context_metadata["full_fov_slice_index"]),
            tuple(float(value) for value in first_context_metadata["high_resolution_rectangle"]),
        )
        for context_name, metadata in context_slice_metadata.items():
            signature = (
                int(metadata["slice_dimension"]),
                int(metadata["high_resolution_slice_index"]),
                int(metadata["full_fov_slice_index"]),
                tuple(float(value) for value in metadata["high_resolution_rectangle"]),
            )
            if signature != expected_signature:
                raise ValueError("Model NPZ files use different full-FOV context slice selections.")
            if context_slice_arrays[context_name].shape[-1] < plot_iteration:
                raise ValueError("Saved full-FOV context slices do not contain the MATLAB plot iteration.")

        def matlab_context_slice(case_name: str) -> dict[str, Any]:
            metadata = context_slice_metadata[case_name]
            return {
                "image": context_slice_arrays[case_name][:, :, plot_iteration - 1],
                "highResolutionRectangle": np.asarray(
                    metadata["high_resolution_rectangle"], dtype=np.float64
                ),
                "sliceDimension": float(metadata["slice_dimension"]),
                "highResolutionSliceIndex": float(metadata["high_resolution_slice_index"]),
                "fullFovSliceIndex": float(metadata["full_fov_slice_index"]),
                "reconstructionIteration": float(plot_iteration),
            }

        if "full_fov" in context_slice_arrays:
            results["fullFovReconSlice"] = matlab_context_slice("full_fov")
        if "truncated" in context_slice_arrays:
            results["fullTruncatedReconSlice"] = matlab_context_slice("truncated")
        multires_context = {
            name: matlab_context_slice(name)
            for name in context_slice_arrays
            if name.startswith("multires_")
        }
        if multires_context:
            results["fullMultiresReconSlices"] = multires_context
    if signal_mask is not None and background_mask is not None:
        results["cnr"] = {
            "metricConfig": {
                "cnrSignalMask": signal_mask,
                "cnrBackgroundMask": background_mask,
            }
        }

    output_path = output_root / f"{spec.slug}_python_results.mat"
    savemat(
        output_path,
        {"results": results},
        do_compression=True,
        long_field_names=True,
        oned_as="column",
    )
    return output_path


def _discover_run_outputs(
    output_root: Path, spec: CaseSpec
) -> list[tuple[tuple[str, float | None], Path]]:
    """Find and validate the reconstruction NPZs available in a run directory."""
    candidates = [
        output_root / f"baseline_{method}" / f"{spec.slug}_{method}.npz"
        for method in ("full_fov", "truncated")
    ]
    candidates.extend(
        sorted(output_root.glob(f"factor_*x/{spec.slug}_multires_*x.npz"))
    )

    discovered: dict[tuple[str, float | None], Path] = {}
    for path in candidates:
        if not path.is_file():
            continue
        try:
            with np.load(path, allow_pickle=False) as saved:
                if "metadata_json" not in saved.files:
                    raise ValueError("missing metadata_json")
                metadata = json.loads(str(saved["metadata_json"].item()))
                model = str(metadata.get("model", ""))
                if model == "multiresolution":
                    factor_value = _positive_factor(metadata["factor"])
                    key = (model, factor_value)
                    factor_token = _factor_token(factor_value)
                    expected_name = f"{spec.slug}_multires_{factor_token}x.npz"
                    if path.name != expected_name or path.parent.name != f"factor_{factor_token}x":
                        raise ValueError(
                            f"path does not match factor metadata {_factor_display(factor_value)}x"
                        )
                elif model in {"full_fov", "truncated"}:
                    key = (model, None)
                    if path.name != f"{spec.slug}_{model}.npz" or path.parent.name != f"baseline_{model}":
                        raise ValueError(f"path does not match {model} metadata")
                else:
                    raise ValueError(f"unsupported model metadata {model!r}")
                case_name = metadata.get("case")
                if case_name is not None and case_name != spec.name:
                    raise ValueError(
                        f"case metadata {case_name!r} does not match {spec.name!r}"
                    )
                if "high_resolution" not in saved.files:
                    raise ValueError("missing high_resolution checkpoints")
                checkpoints = np.asarray(saved["high_resolution"])
                if checkpoints.ndim != 4 or checkpoints.shape[-1] < 1:
                    raise ValueError(
                        f"high_resolution has invalid shape {checkpoints.shape}; expected [x,y,z,iterations]"
                    )
                if int(metadata.get("iterations", checkpoints.shape[-1])) != checkpoints.shape[-1]:
                    raise ValueError("metadata iteration count does not match saved checkpoints")
        except Exception as exc:
            raise ValueError(f"Invalid reconstruction output {path}: {exc}") from exc
        if key in discovered:
            raise ValueError(
                f"Multiple NPZ outputs were found for {key}: {discovered[key]} and {path}."
            )
        discovered[key] = path

    if not discovered:
        raise FileNotFoundError(
            f"No valid {spec.slug.upper()} reconstruction NPZ outputs were found in {output_root}. "
            "Run at least one multiresolution factor or a baseline reconstruction first."
        )

    ordered_keys: list[tuple[str, float | None]] = [
        key for key in (("full_fov", None), ("truncated", None)) if key in discovered
    ]
    ordered_keys.extend(
        sorted(
            (key for key in discovered if key[0] == "multiresolution"),
            key=lambda key: key[1] if key[1] is not None else -1,
        )
    )
    return [(key, discovered[key]) for key in ordered_keys]


def _rows_for_discovered_outputs(
    output_root: Path,
    filename: str,
    discovered: list[tuple[tuple[str, float | None], Path]],
) -> list[dict[str, str]]:
    """Read aggregate CSV rows or collect the corresponding worker CSVs."""
    aggregate = output_root / filename
    if aggregate.is_file():
        return _read_csv_rows(aggregate)
    rows: list[dict[str, str]] = []
    for _, output_path in discovered:
        worker_csv = output_path.parent / filename
        if worker_csv.is_file():
            rows.extend(_read_csv_rows(worker_csv))
    return rows


def summarize(args: argparse.Namespace) -> dict[str, str]:
    """Combine CSVs and MAT checkpoints for the reconstruction outputs found."""
    spec = _case_spec(args)
    output_root = Path(args.output_dir).expanduser().resolve()
    discovered = _discover_run_outputs(output_root, spec)
    available_outputs = [path for _, path in discovered]

    timing_rows: list[dict[str, Any]] = []
    timing_summaries: list[dict[str, Any]] = []
    metric_rows: list[dict[str, Any]] = []
    active_unknown_rows: list[dict[str, Any]] = []
    for _, output_path in discovered:
        factor_dir = output_path.parent
        iteration_file = factor_dir / "iteration_timing.csv"
        summary_file = factor_dir / "reconstruction_timing.csv"
        metrics_file = factor_dir / "metrics.csv"
        active_unknowns_file = factor_dir / "active_unknowns.csv"
        if iteration_file.is_file():
            with iteration_file.open(encoding="utf-8", newline="") as handle:
                timing_rows.extend(csv.DictReader(handle))
        if summary_file.is_file():
            with summary_file.open(encoding="utf-8", newline="") as handle:
                timing_summaries.extend(csv.DictReader(handle))
        if metrics_file.is_file():
            with metrics_file.open(encoding="utf-8", newline="") as handle:
                metric_rows.extend(csv.DictReader(handle))
        if active_unknowns_file.is_file():
            with active_unknowns_file.open(encoding="utf-8", newline="") as handle:
                active_unknown_rows.extend(csv.DictReader(handle))

    outputs: dict[str, str] = {}
    if timing_rows:
        fields = list(dict.fromkeys(key for row in timing_rows for key in row))
        destination = output_root / "iteration_timing.csv"
        _write_csv(destination, timing_rows, fields)
        outputs["iteration_timing"] = str(destination)
    if timing_summaries:
        fields = list(dict.fromkeys(key for row in timing_summaries for key in row))
        destination = output_root / "reconstruction_timing.csv"
        _write_csv(destination, timing_summaries, fields)
        outputs["reconstruction_timing"] = str(destination)
    if metric_rows:
        fields = list(dict.fromkeys(key for row in metric_rows for key in row))
        destination = output_root / "metrics.csv"
        _write_csv(destination, metric_rows, fields)
        outputs["metrics"] = str(destination)
    if active_unknown_rows:
        fields = list(dict.fromkeys(key for row in active_unknown_rows for key in row))
        destination = output_root / "active_unknowns.csv"
        _write_csv(destination, active_unknown_rows, fields)
        outputs["active_unknowns"] = str(destination)
    iteration_volumes_mat = _export_iteration_volumes_mat(output_root, spec, available_outputs)
    outputs["iteration_volumes_mat"] = str(iteration_volumes_mat)
    results_mat = _export_matlab_results_mat(
        output_root, spec, available_outputs, iteration_volumes_mat
    )
    outputs["matlab_results_mat"] = str(results_mat)
    _write_json(output_root / "summary.json", {
        "case": spec.name,
        "output_root": str(output_root),
        "method_count": len(available_outputs),
        "models": [str(path.relative_to(output_root)) for path in available_outputs],
        "files": outputs,
    })
    return outputs


def _plot_model_order() -> list[tuple[str, float | None]]:
    return [("full_fov", None), ("truncated", None)] + [
        ("multiresolution", factor) for factor in DEFAULT_FACTORS
    ]


def _plot_model_label(model: str, factor: float | None) -> str:
    if model == "full_fov":
        return "Full FOV"
    if model == "truncated":
        return "Truncated FOV"
    return f"{_factor_display(factor)}× multiresolution"


def _csv_model_key(row: dict[str, str]) -> tuple[str, float | None]:
    model = row.get("model", row.get("method", ""))
    factor_text = row.get("voxelFactor", "")
    try:
        factor_value = float(factor_text)
    except (TypeError, ValueError):
        factor_value = float("nan")
    factor = factor_value if np.isfinite(factor_value) else None
    return model, factor


def _read_csv_rows(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"Required plot input CSV does not exist: {path}")
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def plot_results(args: argparse.Namespace) -> dict[str, str]:
    """Create metric, timing, and representative-slice PDFs from a run root."""
    spec = _case_spec(args)
    input_root = Path(args.input_dir).expanduser().resolve()
    output_dir = (
        Path(args.output_dir).expanduser().resolve()
        if args.output_dir
        else input_root / "plots"
    )
    discovered = _discover_run_outputs(input_root, spec)

    metrics_rows = _rows_for_discovered_outputs(input_root, "metrics.csv", discovered)
    iteration_rows = _rows_for_discovered_outputs(
        input_root, "iteration_timing.csv", discovered
    )
    reconstruction_rows = _rows_for_discovered_outputs(
        input_root, "reconstruction_timing.csv", discovered
    )
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.patches import Rectangle
    except ImportError as exc:
        raise RuntimeError("Plot generation requires Matplotlib in the Python environment.") from exc

    def plot_size(value: Any, name: str) -> tuple[float, float] | None:
        if value is None:
            return None
        dimensions = np.asarray(value, dtype=np.float64).reshape(-1)
        if dimensions.size != 2 or np.any(~np.isfinite(dimensions)) or np.any(dimensions <= 0):
            raise ValueError(f"{name} must contain two finite positive inch values.")
        return float(dimensions[0]), float(dimensions[1])

    def color_limits(values: np.ndarray) -> tuple[float, float]:
        low, high = np.percentile(values, [1, 99])
        if not np.isfinite(low) or not np.isfinite(high) or low == high:
            low = float(np.min(values))
            high = float(np.max(values))
            if low == high:
                high = low + 1.0
        return float(low), float(high)

    requested_slice_clim = getattr(args, "slice_clim", None)
    if requested_slice_clim is not None:
        requested_slice_clim = np.asarray(requested_slice_clim, dtype=np.float64).reshape(-1)
        if (
            requested_slice_clim.size != 2
            or np.any(~np.isfinite(requested_slice_clim))
            or requested_slice_clim[0] >= requested_slice_clim[1]
        ):
            raise ValueError("slice_clim must contain finite limits in strictly increasing order.")
        requested_slice_clim = [float(value) for value in requested_slice_clim]
    independent_slice_scales_requested = bool(
        getattr(args, "independent_slice_color_scales", False)
    )
    independent_slice_scales = (
        independent_slice_scales_requested and requested_slice_clim is None
    )
    colormap = str(getattr(args, "colormap", "gray"))
    try:
        plt.get_cmap(colormap)
    except ValueError as exc:
        raise ValueError(f"Unknown Matplotlib colormap {colormap!r}.") from exc
    show_titles = bool(getattr(args, "show_titles", False))
    plot_timing = bool(getattr(args, "plot_timing", True))
    requested_slice_size = plot_size(getattr(args, "slice_figure_size", None), "slice_figure_size")
    requested_metric_timing_size = plot_size(
        getattr(args, "metric_timing_figure_size", None), "metric_timing_figure_size"
    )

    output_dir.mkdir(parents=True, exist_ok=True)
    model_order = [key for key, _ in discovered]
    labels = {key: _plot_model_label(*key) for key in model_order}
    colors = plt.get_cmap("tab10")
    metric_specs = [
        ("ms_ssim", "MS-SSIM", "true_ground_truth"),
        ("rmse", "RMSE (kBq/mL)", "true_ground_truth"),
        ("nrmse", "NRMSE", "true_ground_truth"),
        ("mae", "MAE (kBq/mL)", "true_ground_truth"),
        ("psnr", "PSNR (dB)", "true_ground_truth"),
        ("corr", "Correlation", "true_ground_truth"),
        ("cnr", "CNR", "true_ground_truth"),
        ("signal_cv", "Signal CV", "true_ground_truth"),
        ("log_likelihood", "Poisson log-likelihood", "measurements"),
    ]
    update_titles = {
        "update_norm": "Update norm",
        "relative_update_norm": "Relative update norm",
        "update_rmse": "Update RMSE",
        "relative_update_rmse": "Relative update RMSE",
    }
    metric_specs.extend(
        (name, title, "previous_iteration")
        for name, title in update_titles.items()
        if any(row.get("referenceType") == "previous_iteration" and row.get(name) for row in metrics_rows)
    )
    metric_specs = [
        metric_spec
        for metric_spec in metric_specs
        if any(
            row.get("referenceType") == metric_spec[2]
            and not (metric_spec[0] == "log_likelihood" and _csv_model_key(row)[0] == "truncated")
            and _csv_model_key(row) in model_order
            and row.get(metric_spec[0]) not in (None, "")
            for row in metrics_rows
        )
    ]
    metric_rows_count = max(1, (len(metric_specs) + 2) // 3)
    metric_figure_size = requested_metric_timing_size or (13.0, 3.4 * metric_rows_count)
    metric_figure, metric_axes = plt.subplots(
        metric_rows_count,
        3,
        figsize=metric_figure_size,
        constrained_layout=True,
    )
    metric_axes = np.asarray(metric_axes).reshape(-1)
    for axis, (metric, title, reference_type) in zip(metric_axes.flat, metric_specs):
        for model_index, model_key in enumerate(model_order):
            points = []
            for row in metrics_rows:
                if row.get("referenceType") != reference_type or _csv_model_key(row) != model_key:
                    continue
                if metric == "log_likelihood" and model_key[0] == "truncated":
                    continue
                try:
                    iteration = int(float(row["iteration"]))
                    value = float(row[metric])
                except (KeyError, TypeError, ValueError):
                    continue
                if np.isfinite(value):
                    points.append((iteration, value))
            if points:
                points.sort(key=lambda point: point[0])
                axis.plot(
                    [point[0] for point in points],
                    [point[1] for point in points],
                    marker="o",
                    markersize=3,
                    linewidth=1.3,
                    color=colors(model_index % 10),
                    label=labels[model_key],
                )
        axis.set_title(title if show_titles else "")
        axis.set_xlabel("Iteration")
        axis.set_ylabel("Value" if show_titles else title)
        if metric == "ms_ssim":
            axis.set_ylim(0.0, 1.0)
        elif metric in {
            "rmse",
            "nrmse",
            "update_norm",
            "relative_update_norm",
            "update_rmse",
            "relative_update_rmse",
        }:
            axis.set_yscale("log")
        axis.grid(True, alpha=0.25)
    for axis in metric_axes.flat[len(metric_specs):]:
        axis.set_visible(False)
    if not metric_specs:
        metric_figure.text(
            0.5,
            0.5,
            "No scalar image, update, or likelihood metrics were saved for this run.",
            ha="center",
            va="center",
            fontsize=12,
        )
    handles, legend_labels = metric_axes[0].get_legend_handles_labels()
    if handles:
        metric_figure.legend(
            handles, legend_labels, loc="lower center", bbox_to_anchor=(0.5, -0.01), ncol=3
        )
    metric_path = output_dir / f"{spec.slug}_metrics.pdf"
    metric_figure.savefig(metric_path, bbox_inches="tight")
    plt.close(metric_figure)

    slice_metric_rows = [
        row
        for row in metrics_rows
        if row.get("referenceType") == "true_ground_truth"
        and row.get("slice_ms_ssim") not in (None, "")
        and _csv_model_key(row) in model_order
    ]
    slice_dimensions = {
        int(float(row["sliceDimension"]))
        for row in slice_metric_rows
        if row.get("sliceDimension") not in (None, "")
    }
    selected_metric_dimension = getattr(args, "slice_metric_dimension", None)
    if selected_metric_dimension is None and len(slice_dimensions) > 1:
        raise ValueError(
            f"The run has slice MS-SSIM for multiple dimensions {sorted(slice_dimensions)}; "
            "select one with --slice-metric-dimension."
        )
    if selected_metric_dimension is None:
        selected_metric_dimension = next(iter(slice_dimensions), 3)
    slice_metric_rows = [
        row
        for row in slice_metric_rows
        if not row.get("sliceDimension")
        or int(float(row["sliceDimension"])) == int(selected_metric_dimension)
    ]
    slice_plot_path = output_dir / f"{spec.slug}_slice_ms_ssim.pdf"
    slice_figure, slice_axis = plt.subplots(figsize=(8, 5), constrained_layout=True)
    series_count = max(1, len(model_order))
    model_offsets = np.linspace(-0.25, 0.25, series_count) if series_count > 1 else np.asarray([0.0])
    markers = ["o", "s", "^", "D", "v", "P", "X", "<", ">"]
    for model_index, model_key in enumerate(model_order):
        points = []
        for row in slice_metric_rows:
            if _csv_model_key(row) != model_key:
                continue
            try:
                iteration = int(float(row["iteration"]))
                slice_index_value = int(float(row.get("sliceIndex", 0) or 0))
                value = float(row["slice_ms_ssim"])
            except (KeyError, TypeError, ValueError):
                continue
            if np.isfinite(value):
                points.append((iteration, slice_index_value, value))
        if not points:
            continue
        iterations = sorted({point[0] for point in points})
        for iteration in iterations:
            iteration_points = sorted(
                (point for point in points if point[0] == iteration),
                key=lambda point: point[1],
            )
            jitter = np.linspace(-0.018, 0.018, len(iteration_points)) if len(iteration_points) > 1 else [0.0]
            slice_axis.scatter(
                [iteration + model_offsets[model_index] + offset for offset in jitter],
                [point[2] for point in iteration_points],
                s=22,
                marker=markers[model_index % len(markers)],
                color=colors(model_index % 10),
                label=labels[model_key] if iteration == iterations[0] else None,
            )
    metric_iterations = sorted({
        int(float(row["iteration"]))
        for row in slice_metric_rows
        if row.get("iteration") not in (None, "")
    })
    slice_axis.set_xlim(
        0.5,
        (max(metric_iterations) + 0.5) if metric_iterations else 1.5,
    )
    slice_axis.set_ylim(0.0, 1.0)
    slice_axis.set_xlabel("Iteration")
    slice_axis.set_ylabel("Slice-wise MS-SSIM")
    if show_titles:
        slice_axis.set_title(
            f"Slice-wise MS-SSIM by iteration (dimension {selected_metric_dimension})"
        )
    slice_axis.set_xticks(metric_iterations)
    slice_axis.grid(True, alpha=0.25)
    if slice_axis.get_legend_handles_labels()[0]:
        slice_axis.legend(loc="best")
    slice_figure.savefig(slice_plot_path, bbox_inches="tight")
    plt.close(slice_figure)

    timing_figure_size = requested_metric_timing_size or (12.0, 4.5)
    timing_path: Path | None = None
    if plot_timing:
        timing_figure, timing_axes = plt.subplots(
            1, 2, figsize=timing_figure_size, constrained_layout=True
        )
        for model_index, model_key in enumerate(model_order):
            points = []
            for row in iteration_rows:
                if _csv_model_key(row) != model_key:
                    continue
                try:
                    iteration = int(float(row["iteration"]))
                    elapsed = float(row["elapsedSeconds"])
                except (KeyError, TypeError, ValueError):
                    continue
                if np.isfinite(elapsed):
                    points.append((iteration, elapsed))
            if points:
                points.sort(key=lambda point: point[0])
                timing_axes[0].plot(
                    [point[0] for point in points],
                    [point[1] for point in points],
                    marker="o",
                    markersize=3,
                    linewidth=1.3,
                    color=colors(model_index % 10),
                    label=labels[model_key],
                )
        timing_axes[0].set_title("Iteration time" if show_titles else "")
        timing_axes[0].set_xlabel("Iteration")
        timing_axes[0].set_ylabel("Seconds")
        timing_axes[0].grid(True, alpha=0.25)
        total_seconds: list[float] = []
        total_labels: list[str] = []
        total_colors: list[Any] = []
        for model_index, model_key in enumerate(model_order):
            matching = [row for row in reconstruction_rows if _csv_model_key(row) == model_key]
            if not matching:
                continue
            try:
                elapsed = float(matching[0]["wallClockSeconds"])
            except (KeyError, TypeError, ValueError):
                continue
            if np.isfinite(elapsed):
                total_seconds.append(elapsed)
                total_labels.append(labels[model_key])
                total_colors.append(colors(model_index % 10))
        timing_axes[1].bar(total_labels, total_seconds, color=total_colors)
        timing_axes[1].set_title("Reconstruction wall time" if show_titles else "")
        timing_axes[1].set_ylabel("Seconds")
        timing_axes[1].tick_params(axis="x", rotation=35)
        timing_axes[1].grid(True, axis="y", alpha=0.25)
        handles, legend_labels = timing_axes[0].get_legend_handles_labels()
        if handles:
            timing_figure.legend(
                handles, legend_labels, loc="lower center", bbox_to_anchor=(0.5, -0.02), ncol=3
            )
        timing_path = output_dir / f"{spec.slug}_timing.pdf"
        timing_figure.savefig(timing_path, bbox_inches="tight")
        plt.close(timing_figure)

    slice_volumes: list[tuple[tuple[str, float | None], np.ndarray, int]] = []
    context_slice_volumes: list[tuple[tuple[str, float | None], np.ndarray, dict[str, Any]]] = []
    reference_volume: np.ndarray | None = None
    available_iterations: list[int] = []
    for model_key, path in discovered:
        with np.load(path, allow_pickle=False) as saved:
            metadata = json.loads(str(saved["metadata_json"].item()))
            iteration_count = int(metadata["iterations"])
            if "high_resolution" not in saved:
                raise ValueError(f"{path} has no saved high_resolution checkpoint volume.")
            volumes = np.asarray(saved["high_resolution"], dtype=np.float32)
            if reference_volume is None and "reference_high_resolution" in saved.files:
                reference_volume = np.asarray(
                    saved["reference_high_resolution"], dtype=np.float32
                )
            if "full_fov_slices" in saved.files and metadata.get("full_fov_slice"):
                context_slice_volumes.append((
                    model_key,
                    np.asarray(saved["full_fov_slices"], dtype=np.float32),
                    metadata["full_fov_slice"],
                ))
        available_iterations.append(iteration_count)
        slice_volumes.append((model_key, volumes, iteration_count))
    selected_iteration = args.iteration or min(4, min(available_iterations))
    if selected_iteration < 1 or any(selected_iteration > count for count in available_iterations):
        raise ValueError(
            f"Requested iteration {selected_iteration} is not present in every model; "
            f"available counts are {available_iterations}."
        )
    axis_index = int(args.slice_dimension) - 1
    center_index = (slice_volumes[0][1].shape[axis_index] - 1) // 2
    slice_index = center_index if args.slice_index is None else int(args.slice_index)
    if slice_index < 0 or any(
        slice_index >= volume.shape[axis_index] for _, volume, _ in slice_volumes
    ):
        raise ValueError(f"Slice index {slice_index} is outside the selected image dimension.")
    images: list[tuple[tuple[str, float | None], np.ndarray]] = []
    finite_values = []
    ground_truth_key = ("ground_truth", None)
    if reference_volume is not None:
        expected_shape = tuple(slice_volumes[0][1].shape[:3])
        if reference_volume.ndim != 3 or reference_volume.shape != expected_shape:
            raise ValueError(
                "Saved ground-truth reference has shape "
                f"{reference_volume.shape}; expected ROI shape {expected_shape}."
            )
        reference_image = _oriented_slice(reference_volume, axis_index, slice_index)
        images.append((ground_truth_key, reference_image))
        labels[ground_truth_key] = "Ground truth"
        finite_values.append(reference_image[np.isfinite(reference_image)])
    for model_key, checkpoints, iteration_count in slice_volumes:
        volume = _checkpoint_volume(checkpoints, selected_iteration - 1, iteration_count)
        image = _oriented_slice(volume, axis_index, slice_index)
        images.append((model_key, image))
        finite_values.append(image[np.isfinite(image)])
    finite_values = [values for values in finite_values if values.size]
    if not finite_values:
        raise ValueError("The requested checkpoint slices contain no finite values.")
    all_values = np.concatenate(finite_values)
    if requested_slice_clim is not None:
        roi_shared_clim = tuple(requested_slice_clim)
    else:
        roi_shared_clim = color_limits(all_values)
    slice_columns = min(3, len(images))
    slice_rows = int(np.ceil(len(images) / slice_columns))
    slice_figure_size = requested_slice_size or (4.0 * slice_columns, 4.0 * slice_rows)
    slice_figure, slice_axes = plt.subplots(
        slice_rows,
        slice_columns,
        figsize=slice_figure_size,
        squeeze=False,
        constrained_layout=True,
    )
    flat_slice_axes = slice_axes.flat
    image_artist = None
    roi_panel_clims: list[dict[str, Any]] = []
    for model_index, ((model_key, image), axis) in enumerate(zip(images, flat_slice_axes)):
        if independent_slice_scales:
            finite_image = image[np.isfinite(image)]
            panel_clim = color_limits(finite_image) if finite_image.size else roi_shared_clim
        else:
            panel_clim = roi_shared_clim
        roi_panel_clims.append({
            "model": model_key[0],
            "factor": model_key[1],
            "label": labels[model_key],
            "limits": [float(panel_clim[0]), float(panel_clim[1])],
        })
        image_artist = axis.imshow(
            image, origin="lower", cmap=colormap, vmin=panel_clim[0], vmax=panel_clim[1]
        )
        axis.set_title(labels[model_key] if show_titles else "")
        axis.set_axis_off()
        if independent_slice_scales:
            slice_figure.colorbar(image_artist, ax=axis, shrink=0.8, label="kBq/mL")
    for axis in list(slice_axes.flat)[len(images):]:
        axis.set_visible(False)
    if show_titles:
        slice_figure.suptitle(
            f"{spec.name}: iteration {selected_iteration}, dimension {args.slice_dimension}, index {slice_index}"
        )
    if image_artist is not None and not independent_slice_scales:
        slice_figure.colorbar(
            image_artist, ax=list(slice_axes.flat)[:len(images)], shrink=0.8, label="kBq/mL"
        )
    slice_path = output_dir / f"{spec.slug}_slices_iteration_{selected_iteration}.pdf"
    slice_figure.savefig(slice_path)
    plt.close(slice_figure)

    outputs = {
        "metrics": str(metric_path),
        "slice_ms_ssim": str(slice_plot_path),
        "timing": str(timing_path) if timing_path is not None else "",
        "slices": str(slice_path),
    }
    context_selection: dict[str, Any] = {}
    context_color_limits: list[float] | None = None
    context_panel_clims: list[dict[str, Any]] = []
    if len(context_slice_volumes) not in (0, len(discovered)):
        raise ValueError("Run contains only a partial set of full-FOV context slice checkpoints.")
    if len(context_slice_volumes) == len(discovered):
        context_metadata = context_slice_volumes[0][2]
        metadata_signature = (
            int(context_metadata["slice_dimension"]),
            int(context_metadata["high_resolution_slice_index"]),
            int(context_metadata["full_fov_slice_index"]),
            tuple(float(value) for value in context_metadata["high_resolution_rectangle"]),
        )
        context_shape = context_slice_volumes[0][1].shape
        for _, images, metadata in context_slice_volumes:
            candidate_signature = (
                int(metadata["slice_dimension"]),
                int(metadata["high_resolution_slice_index"]),
                int(metadata["full_fov_slice_index"]),
                tuple(float(value) for value in metadata["high_resolution_rectangle"]),
            )
            if candidate_signature != metadata_signature:
                raise ValueError("Model NPZ files use different full-FOV context slice selections.")
            if images.ndim != 3 or images.shape != context_shape or images.shape[-1] < selected_iteration:
                raise ValueError("Saved full-FOV context slices do not contain the selected iteration.")
        context_images = [
            (model_key, images[:, :, selected_iteration - 1])
            for model_key, images, _ in context_slice_volumes
        ]
        finite_context = [image[np.isfinite(image)] for _, image in context_images]
        finite_context = [values for values in finite_context if values.size]
        if finite_context:
            context_values = np.concatenate(finite_context)
            if requested_slice_clim is not None:
                context_shared_clim = tuple(requested_slice_clim)
            else:
                context_shared_clim = color_limits(context_values)
            if not independent_slice_scales:
                context_color_limits = [
                    float(context_shared_clim[0]), float(context_shared_clim[1])
                ]
            context_columns = min(3, len(context_images))
            context_rows = int(np.ceil(len(context_images) / context_columns))
            context_figure_size = requested_slice_size or (
                4.0 * context_columns, 4.0 * context_rows
            )
            context_figure, context_axes = plt.subplots(
                context_rows,
                context_columns,
                figsize=context_figure_size,
                squeeze=False,
                constrained_layout=True,
            )
            context_artist = None
            rectangle = np.asarray(context_metadata["high_resolution_rectangle"], dtype=np.float64)
            for model_index, ((model_key, image), axis) in enumerate(
                zip(context_images, context_axes.flat)
            ):
                if independent_slice_scales:
                    finite_image = image[np.isfinite(image)]
                    panel_clim = (
                        color_limits(finite_image) if finite_image.size else context_shared_clim
                    )
                else:
                    panel_clim = context_shared_clim
                context_panel_clims.append({
                    "model": model_key[0],
                    "factor": model_key[1],
                    "label": labels[model_key],
                    "limits": [float(panel_clim[0]), float(panel_clim[1])],
                })
                context_artist = axis.imshow(
                    image,
                    origin="lower",
                    cmap=colormap,
                    vmin=panel_clim[0],
                    vmax=panel_clim[1],
                )
                axis.add_patch(Rectangle(
                    (rectangle[0] - 1.0, rectangle[1] - 1.0),
                    rectangle[2],
                    rectangle[3],
                    fill=False,
                    edgecolor="red",
                    linewidth=1.2,
                ))
                axis.set_title(labels[model_key] if show_titles else "")
                axis.set_axis_off()
                if independent_slice_scales:
                    context_figure.colorbar(context_artist, ax=axis, shrink=0.8, label="kBq/mL")
            for axis in list(context_axes.flat)[len(context_images):]:
                axis.set_visible(False)
            if show_titles:
                context_figure.suptitle(
                    f"{spec.name}: full-FOV context, iteration {selected_iteration}, "
                    f"dimension {context_metadata['slice_dimension']}, "
                    f"ROI slice {context_metadata['high_resolution_slice_index']}"
                )
            if context_artist is not None and not independent_slice_scales:
                context_figure.colorbar(
                    context_artist,
                    ax=list(context_axes.flat)[:len(context_images)],
                    shrink=0.8,
                    label="kBq/mL",
                )
            context_path = output_dir / f"{spec.slug}_full_fov_context_iteration_{selected_iteration}.pdf"
            context_figure.savefig(context_path)
            plt.close(context_figure)
            outputs["full_fov_context_slices"] = str(context_path)
            context_selection = {
                "slice_dimension": int(context_metadata["slice_dimension"]),
                "high_resolution_slice_index_one_based": int(
                    context_metadata["high_resolution_slice_index"]
                ),
                "full_fov_slice_index_one_based": int(context_metadata["full_fov_slice_index"]),
                "high_resolution_rectangle": rectangle.tolist(),
            }

    _write_json(output_dir / "plot_metadata.json", {
        "case": spec.name,
        "input_root": str(input_root),
        "output_dir": str(output_dir),
        "selected_iteration": selected_iteration,
        "slice_dimension": int(args.slice_dimension),
        "slice_index_zero_based": slice_index,
        "plot_options": {
            "requested_slice_clim": requested_slice_clim,
            "independent_slice_color_scales_requested": independent_slice_scales_requested,
            "independent_slice_color_scales_effective": independent_slice_scales,
            "applied_roi_slice_clim": (
                None if independent_slice_scales else list(roi_shared_clim)
            ),
            "applied_roi_slice_clim_by_panel": roi_panel_clims,
            "applied_context_slice_clim": context_color_limits,
            "applied_context_slice_clim_by_panel": context_panel_clims,
            "colormap": colormap,
            "show_titles": show_titles,
            "plot_timing": plot_timing,
            "slice_figure_size_inches": list(slice_figure_size),
            "context_figure_size_inches": (
                list(context_figure_size) if context_panel_clims else None
            ),
            "metric_figure_size_inches": list(metric_figure_size),
            "timing_figure_size_inches": (
                list(timing_figure_size) if plot_timing else None
            ),
        },
        "full_fov_context_slice": context_selection,
        "files": outputs,
    })
    return outputs


def _saved_checkpoint_slab(volume: np.ndarray, slot: int, slot_count: int) -> np.ndarray:
    if volume.ndim == 3 and slot_count == 1:
        return np.asarray(volume, dtype=np.float32).ravel(order="F")
    if volume.ndim != 4 or volume.shape[-1] != slot_count:
        raise ValueError(
            f"Expected a 3D volume with {slot_count} saved iterations; got shape {volume.shape}."
        )
    return np.asarray(volume[:, :, :, slot], dtype=np.float32).ravel(order="F")


def _full_data_log_likelihood(
    args: argparse.Namespace,
    factor: int | float | None,
    gain: float,
    reconstruction_volumes: list[np.ndarray],
    *,
    method: str = "multiresolution",
) -> dict[str, Any]:
    """Score each saved image by reprojecting that one image through every subset."""
    if method == "multiresolution":
        factor = _positive_factor(factor)
        options = _base_options(args, factor=factor)
    else:
        options, _, _ = _baseline_options(args, method, gain)
    options.global_factor = gain
    options.verbose = 0
    raw_detector_mask = np.asarray(getattr(options, "maskFP", [])).copy()
    detector_vector = np.asarray(getattr(options, "DetectorVector", [])).copy()
    # This scorer only forward-projects saved images. A BP mask is unused here,
    # and OMEGA's CuPy initializer cannot reshape the packed multiresolution BP
    # mask as one Nx[0] x Ny[0] image. Clear it before addProjector(), which
    # otherwise re-enables useMaskBP when it sees a nonempty mask.
    options.useMaskBP = False
    options.maskBP = np.empty(0, dtype=np.uint8)
    options.addProjector()
    options.initProj()
    forward_project = _forward_projector(options)

    iterations = int(args.iterations)
    slot_count = int(np.asarray(options.saveNIter).size) + 1
    if slot_count != iterations:
        raise ValueError(
            f"OMEGA prepared {slot_count} saved slots for {iterations} requested iterations."
        )
    expected_volumes = int(options.nMultiVolumes) + 1 if options.useMultiResolutionVolumes else 1
    if len(reconstruction_volumes) != expected_volumes:
        raise ValueError(
            f"{method} projector expects {expected_volumes} image volume(s), "
            f"but {len(reconstruction_volumes)} were supplied."
        )
    if any(volume.ndim != 4 or volume.shape[-1] != slot_count for volume in reconstruction_volumes):
        shapes = [list(volume.shape) for volume in reconstruction_volumes]
        raise ValueError(f"Reconstruction checkpoints do not match saved iteration slots: {shapes}.")

    measured = _flatten_frames(options.SinM).astype(np.float64, copy=False)
    if _uses_additive_correction(options) and getattr(options, "SinDelayed", None) is not None:
        additive = _flatten_frames(options.SinDelayed).astype(np.float64, copy=False)
        if additive.size == 0 or (additive.size == 1 and additive[0] == 0):
            additive = np.zeros_like(measured)
    else:
        additive = np.zeros_like(measured)
    if additive.size != measured.size:
        raise ValueError(f"SinDelayed has {additive.size} values but SinM has {measured.size}.")
    included = _preprocessed_projection_mask(options, raw_detector_mask, detector_vector)
    if included.size != measured.size:
        raise ValueError(f"maskFP expands to {included.size} bins but SinM has {measured.size}.")

    subset_count = int(options.subsets)
    log_likelihoods = np.empty(slot_count, dtype=np.float64)
    valid_bin_counts = np.empty(slot_count, dtype=np.int64)
    for slot in range(slot_count):
        checkpoint = [
            _device_vector(options, _saved_checkpoint_slab(volume, slot, slot_count))
            for volume in reconstruction_volumes
        ]
        value = 0.0
        valid_count = 0
        offset = 0
        for subset in range(subset_count):
            projection = _flatten_frames(
                forward_project(
                    checkpoint if options.useMultiResolutionVolumes else checkpoint[0], subset
                )
            ).astype(np.float64, copy=False)
            stop = offset + projection.size
            if stop > measured.size:
                raise ValueError("Subset forward projections exceed the measurement data length.")
            y = measured[offset:stop]
            expected = projection + additive[offset:stop]
            keep = included[offset:stop] & np.isfinite(y) & np.isfinite(expected)
            if np.any(y[keep] < 0) or np.any(additive[offset:stop][keep] < 0):
                raise ValueError("Poisson likelihood requires nonnegative measured and additive counts.")
            y = y[keep]
            expected = np.maximum(expected[keep], np.finfo(np.float64).tiny)
            value += float(np.sum(y * np.log(expected) - expected, dtype=np.float64))
            valid_count += int(np.count_nonzero(keep))
            offset = stop
        if offset != measured.size:
            raise ValueError(f"Subset projections cover {offset} bins but SinM contains {measured.size}.")
        log_likelihoods[slot] = value
        valid_bin_counts[slot] = valid_count

    return {
        "iterations": np.arange(1, slot_count + 1, dtype=np.int32),
        "values": log_likelihoods,
        "valid_bins_per_iteration": valid_bin_counts,
        "definition": "sum(y*log(A*x + additive) - (A*x + additive)) over finite bins selected by maskFP; each subset projection uses the same checkpoint image",
        "constant_factorial_term": "omitted",
        "subset_count": subset_count,
    }


def run_factor(args: argparse.Namespace) -> Path:
    spec = _case_spec(args)
    factor = _positive_factor(args.factor)
    selected_image_metrics = _selected_image_metrics(args)
    factor_token = _factor_token(factor)
    calibration_path = Path(args.calibration_file).expanduser().resolve()
    if not calibration_path.is_file():
        raise FileNotFoundError(f"Calibration file does not exist: {calibration_path}")
    calibration = json.loads(calibration_path.read_text(encoding="utf-8"))
    gain = float(calibration["gain"])
    if not np.isfinite(gain) or gain <= 0:
        raise ValueError(f"Invalid projection calibration gain in {calibration_path}: {gain}")

    options = _base_options(args, factor=factor)
    full_grid, roi_grid = _case_reference_grids(options, args)
    initial_value = _initial_roi_value(options)
    options.global_factor = gain
    options.verbose = 2
    from omegatomo.reconstruction import reconstructions_mainSPECT

    output_dir = Path(args.output_dir).expanduser().resolve() / f"factor_{factor_token}x"
    output_dir.mkdir(parents=True, exist_ok=True)
    log_path = output_dir / "reconstruction.log"
    started = time.perf_counter()
    with _capture_process_output(log_path):
        volumes, _ = reconstructions_mainSPECT(options)
    elapsed = time.perf_counter() - started
    if not isinstance(volumes, (list, tuple)):
        raise ValueError("Expected OMEGA to return its multiresolution volumes as a list.")
    volume_names = _multiresolution_volume_names(options)
    if len(volumes) != len(volume_names):
        raise ValueError(
            f"Expected {len(volume_names)} multiresolution volumes {volume_names}; got {len(volumes)}."
        )

    arrays = [_as_numpy(volume) for volume in volumes]
    if any(np.any(~np.isfinite(volume)) for volume in arrays):
        raise ValueError("OMEGA returned a nonfinite multiresolution output.")
    context_dimension = int(getattr(args, "context_slice_dimension", 3))
    context_slice_index = getattr(args, "context_slice_index", None)
    full_fov_slices, full_fov_slice_metadata = _full_fov_slice_series(
        "multiresolution",
        arrays,
        options,
        full_grid,
        roi_grid,
        context_dimension,
        context_slice_index,
    )
    likelihood = None
    likelihood_elapsed = 0.0
    if not args.skip_log_likelihood:
        metric_started = time.perf_counter()
        likelihood = _full_data_log_likelihood(args, factor, gain, arrays)
        likelihood_elapsed = time.perf_counter() - metric_started

    image_records: list[dict[str, Any]] = []
    image_metric_arrays: dict[str, np.ndarray] = {}
    matlab_context_arrays: dict[str, np.ndarray] = {}
    image_metrics_elapsed = 0.0
    if not args.skip_image_metrics:
        metric_started = time.perf_counter()
        ground_truth_path = _case_ground_truth_path(args)
        from reference import load_cnr_mask, load_ground_truth

        reference = load_ground_truth(ground_truth_path, full_grid, roi_grid)
        if reference.high_resolution_volume is None:
            raise ValueError("Ground-truth MAT file did not provide a high-resolution ROI volume.")
        matlab_context_arrays = {
            "reference_high_resolution": np.asarray(
                reference.high_resolution_volume, dtype=np.float32
            ),
        }
        cnr_context = None
        if any(name in selected_image_metrics for name in ("cnr", "signal_cv")):
            cnr_context = load_cnr_mask(
                ground_truth_path,
                full_grid,
                roi_grid,
                require_background="cnr" in selected_image_metrics,
            )
            matlab_context_arrays.update({
                "cnr_signal_mask": np.asarray(cnr_context.signal_mask, dtype=bool),
                "cnr_background_mask": np.asarray(cnr_context.background_mask, dtype=bool),
            })
        image_records, image_metric_arrays = _image_metric_records(
            reference.high_resolution_volume,
            cnr_context.high_resolution_mask if cnr_context is not None else None,
            arrays[0],
            "multiresolution",
            factor,
            int(args.iterations),
            slice_dimension=int(args.slice_metric_dimension),
            metrics=selected_image_metrics,
        )
        image_metrics_elapsed = time.perf_counter() - metric_started
    update_metric_arrays: dict[str, np.ndarray] = {}
    if args.update_metrics:
        initial_volume = np.full(tuple(arrays[0].shape[:3]), initial_value, dtype=np.float32)
        update_records, update_metric_arrays = _update_metric_records(
            arrays[0],
            "multiresolution",
            factor,
            int(args.iterations),
            args.update_metrics,
            initial_volume,
        )
        image_records.extend(update_records)
    active_unknowns = _active_unknown_records(options, "multiresolution", factor)
    _add_likelihood_metric_records(image_records, likelihood, "multiresolution", factor)

    output_file = output_dir / f"{spec.slug}_multires_{factor_token}x.npz"
    timing_rows, timing_summary = _parse_iteration_timing(log_path, "multiresolution", factor)
    timing_summary["expectedIterationCount"] = int(args.iterations)
    timing_summary["wallClockSeconds"] = elapsed
    timing_rows_path = output_dir / "iteration_timing.csv"
    timing_summary_path = output_dir / "reconstruction_timing.csv"
    _write_csv(
        timing_rows_path,
        timing_rows,
        ["method", "iteration", "elapsedSeconds", "cumulativeSeconds", "rawLogFile", "source", "voxelFactor"],
    )
    _write_csv(
        timing_summary_path,
        [timing_summary],
        ["method", "voxelFactor", "expectedIterationCount", "parsedIterationCount", "timingParsed", "wallClockSeconds", "verbosity", "rawLogFile"],
    )
    metadata = {
        "case": spec.name,
        "model": "multiresolution",
        "factor": factor,
        "iterations": int(args.iterations),
        "saved_slots": "one volume per reconstruction iteration, numbered 1 through Niter",
        "volume_order": volume_names,
        "global_factor": gain,
        "calibration_file": str(calibration_path),
        "elapsed_seconds": elapsed,
        "iteration_timing_file": str(timing_rows_path),
        "reconstruction_timing_file": str(timing_summary_path),
        "raw_log_file": str(log_path),
        "iteration_timing_parsed": bool(timing_rows),
        "parsed_iteration_count": len(timing_rows),
        "log_likelihood_elapsed_seconds": likelihood_elapsed,
        "image_metrics_elapsed_seconds": image_metrics_elapsed,
        "image_metrics": list(selected_image_metrics) if not args.skip_image_metrics else [],
        "update_metrics": list(update_metric_arrays),
        "update_metric_values": {
            name: values.tolist() for name, values in update_metric_arrays.items()
        },
        "initial_value": initial_value,
        "active_unknowns": [
            {
                **row,
                "voxelFactor": row["voxelFactor"]
                if np.isfinite(row["voxelFactor"])
                else None,
            }
            for row in active_unknowns
        ],
        "slice_metric_dimension": int(args.slice_metric_dimension),
        "ms_ssim_implementation": "MathWorks defaults with replicated 2-sample box-filter pyramid; seeded MATLAB R2026a fixtures differed by <= 5e-6 volumetrically and <= 9e-6 per slice",
        "omega_python_root": str(options.omegaPythonRoot),
        "veriton_project_root": str(options.veritonProjectRoot),
        "python_version": platform.python_version(),
        "shapes": [list(volume.shape) for volume in arrays],
        "dtype": [str(volume.dtype) for volume in arrays],
        "full_fov_slice": full_fov_slice_metadata,
    }
    npz_metrics = {}
    if likelihood is not None:
        metadata["log_likelihood"] = {
            "iterations": likelihood["iterations"].tolist(),
            "values": likelihood["values"].tolist(),
            "valid_bins_per_iteration": likelihood["valid_bins_per_iteration"].tolist(),
            "definition": likelihood["definition"],
            "constant_factorial_term": likelihood["constant_factorial_term"],
            "subset_count": likelihood["subset_count"],
        }
        npz_metrics = {
            "log_likelihood_iterations": likelihood["iterations"],
            "log_likelihood_values": likelihood["values"],
            "log_likelihood_valid_bins": likelihood["valid_bins_per_iteration"],
        }
    for name, values in image_metric_arrays.items():
        npz_metrics[f"{name}_values"] = values
        npz_metrics[f"{name}_iterations"] = np.arange(1, values.size + 1, dtype=np.int32)
    for name, values in update_metric_arrays.items():
        npz_metrics[f"{name}_values"] = values
        npz_metrics[f"{name}_iterations"] = np.arange(1, values.size + 1, dtype=np.int32)
    if image_metric_arrays:
        metadata["image_metric_values"] = {
            name: values.tolist() for name, values in image_metric_arrays.items()
        }
    if image_records:
        metrics_path = output_dir / "metrics.csv"
        _write_csv(
            metrics_path,
            image_records,
            METRIC_CSV_FIELDS,
        )
        metadata["metrics_file"] = str(metrics_path)
    active_unknowns_path = output_dir / "active_unknowns.csv"
    _write_csv(active_unknowns_path, active_unknowns, ACTIVE_UNKNOWN_CSV_FIELDS)
    metadata["active_unknowns_file"] = str(active_unknowns_path)
    np.savez_compressed(
        output_file,
        **dict(zip(volume_names, arrays)),
        metadata_json=np.asarray(json.dumps(metadata, sort_keys=True)),
        full_fov_slices=full_fov_slices,
        **matlab_context_arrays,
        **npz_metrics,
    )
    _write_json(output_dir / "run_metadata.json", metadata)
    print(f"Saved {_factor_display(factor)}x reconstruction to {output_file} ({elapsed:.3f} s)")
    return output_file


def run_baseline(args: argparse.Namespace) -> Path:
    """Run a conventional full-FOV or truncated-FOV case OSEM reconstruction."""
    spec = _case_spec(args)
    selected_image_metrics = _selected_image_metrics(args)
    calibration_path = Path(args.calibration_file).expanduser().resolve()
    if not calibration_path.is_file():
        raise FileNotFoundError(f"Calibration file does not exist: {calibration_path}")
    calibration = json.loads(calibration_path.read_text(encoding="utf-8"))
    gain = float(calibration["gain"])
    if not np.isfinite(gain) or gain <= 0:
        raise ValueError(f"Invalid projection calibration gain in {calibration_path}: {gain}")

    method = str(args.method)
    options, full_grid, roi_grid = _baseline_options(args, method, gain)
    initial_value = _initial_roi_value(options)
    options.verbose = 2
    from omegatomo.reconstruction import reconstructions_mainSPECT

    output_dir = Path(args.output_dir).expanduser().resolve() / f"baseline_{method}"
    output_dir.mkdir(parents=True, exist_ok=True)
    log_path = output_dir / "reconstruction.log"
    started = time.perf_counter()
    with _capture_process_output(log_path):
        volume, _ = reconstructions_mainSPECT(options)
    elapsed = time.perf_counter() - started
    full_checkpoints = _as_numpy(volume).astype(np.float32, copy=False)
    if full_checkpoints.ndim != 4 or full_checkpoints.shape[-1] != int(args.iterations):
        raise ValueError(
            f"Expected {args.iterations} saved {method} checkpoints; got {full_checkpoints.shape}."
        )

    likelihood = None
    likelihood_elapsed = 0.0
    if not args.skip_log_likelihood:
        metric_started = time.perf_counter()
        likelihood = _full_data_log_likelihood(
            args,
            None,
            gain,
            [full_checkpoints],
            method=method,
        )
        likelihood_elapsed = time.perf_counter() - metric_started

    if method == "full_fov":
        from reference import sample_to_grid

        high_resolution = np.empty((*roi_grid.shape, int(args.iterations)), dtype=np.float32)
        for slot in range(int(args.iterations)):
            high_resolution[:, :, :, slot] = sample_to_grid(
                full_checkpoints[:, :, :, slot],
                full_grid,
                roi_grid,
                interpolation="linear",
                fill_value=0.0,
            )
    else:
        high_resolution = full_checkpoints

    context_dimension = int(getattr(args, "context_slice_dimension", 3))
    context_slice_index = getattr(args, "context_slice_index", None)
    full_fov_slices, full_fov_slice_metadata = _full_fov_slice_series(
        method,
        full_checkpoints,
        options,
        full_grid,
        roi_grid,
        context_dimension,
        context_slice_index,
    )

    image_records: list[dict[str, Any]] = []
    image_metric_arrays: dict[str, np.ndarray] = {}
    matlab_context_arrays: dict[str, np.ndarray] = {}
    image_metrics_elapsed = 0.0
    if not args.skip_image_metrics:
        metric_started = time.perf_counter()
        ground_truth_path = _case_ground_truth_path(args)
        from reference import load_cnr_mask, load_ground_truth

        reference = load_ground_truth(ground_truth_path, full_grid, roi_grid)
        if reference.high_resolution_volume is None:
            raise ValueError("Ground-truth MAT file did not provide a high-resolution ROI volume.")
        matlab_context_arrays = {
            "reference_high_resolution": np.asarray(
                reference.high_resolution_volume, dtype=np.float32
            ),
        }
        cnr_context = None
        if any(name in selected_image_metrics for name in ("cnr", "signal_cv")):
            cnr_context = load_cnr_mask(
                ground_truth_path,
                full_grid,
                roi_grid,
                require_background="cnr" in selected_image_metrics,
            )
            matlab_context_arrays.update({
                "cnr_signal_mask": np.asarray(cnr_context.signal_mask, dtype=bool),
                "cnr_background_mask": np.asarray(cnr_context.background_mask, dtype=bool),
            })
        image_records, image_metric_arrays = _image_metric_records(
            reference.high_resolution_volume,
            cnr_context.high_resolution_mask if cnr_context is not None else None,
            high_resolution,
            method,
            float("nan"),
            int(args.iterations),
            slice_dimension=int(args.slice_metric_dimension),
            metrics=selected_image_metrics,
        )
        image_metrics_elapsed = time.perf_counter() - metric_started
    update_metric_arrays: dict[str, np.ndarray] = {}
    if args.update_metrics:
        initial_volume = np.full(tuple(high_resolution.shape[:3]), initial_value, dtype=np.float32)
        update_records, update_metric_arrays = _update_metric_records(
            high_resolution,
            method,
            float("nan"),
            int(args.iterations),
            args.update_metrics,
            initial_volume,
        )
        image_records.extend(update_records)
    active_unknowns = _active_unknown_records(options, method, float("nan"))
    _add_likelihood_metric_records(image_records, likelihood, method, float("nan"))

    timing_rows, timing_summary = _parse_iteration_timing(log_path, method, float("nan"))
    timing_summary["expectedIterationCount"] = int(args.iterations)
    timing_summary["wallClockSeconds"] = elapsed
    timing_rows_path = output_dir / "iteration_timing.csv"
    timing_summary_path = output_dir / "reconstruction_timing.csv"
    _write_csv(
        timing_rows_path,
        timing_rows,
        ["method", "iteration", "elapsedSeconds", "cumulativeSeconds", "rawLogFile", "source", "voxelFactor"],
    )
    _write_csv(
        timing_summary_path,
        [timing_summary],
        ["method", "voxelFactor", "expectedIterationCount", "parsedIterationCount", "timingParsed", "wallClockSeconds", "verbosity", "rawLogFile"],
    )
    output_file = output_dir / f"{spec.slug}_{method}.npz"
    metadata = {
        "case": spec.name,
        "model": method,
        "iterations": int(args.iterations),
        "global_factor": gain,
        "calibration_file": str(calibration_path),
        "elapsed_seconds": elapsed,
        "log_likelihood_elapsed_seconds": likelihood_elapsed,
        "image_metrics_elapsed_seconds": image_metrics_elapsed,
        "raw_log_file": str(log_path),
        "iteration_timing_file": str(timing_rows_path),
        "reconstruction_timing_file": str(timing_summary_path),
        "iteration_timing_parsed": bool(timing_rows),
        "parsed_iteration_count": len(timing_rows),
        "full_grid_shape": list(full_grid.shape),
        "saved_metric_grid_shape": list(roi_grid.shape),
        "saved_volume": "high-resolution ROI checkpoint series",
        "full_fov_slice": full_fov_slice_metadata,
        "image_metrics": list(selected_image_metrics) if not args.skip_image_metrics else [],
        "update_metrics": list(update_metric_arrays),
        "update_metric_values": {
            name: values.tolist() for name, values in update_metric_arrays.items()
        },
        "initial_value": initial_value,
        "active_unknowns": [
            {
                **row,
                "voxelFactor": row["voxelFactor"]
                if np.isfinite(row["voxelFactor"])
                else None,
            }
            for row in active_unknowns
        ],
        "slice_metric_dimension": int(args.slice_metric_dimension),
        "ms_ssim_implementation": "MathWorks defaults with replicated 2-sample box-filter pyramid; seeded MATLAB R2026a fixtures differed by <= 5e-6 volumetrically and <= 9e-6 per slice",
    }
    npz_metrics: dict[str, np.ndarray] = {}
    if likelihood is not None:
        metadata["log_likelihood"] = {
            "iterations": likelihood["iterations"].tolist(),
            "values": likelihood["values"].tolist(),
            "valid_bins_per_iteration": likelihood["valid_bins_per_iteration"].tolist(),
            "definition": likelihood["definition"],
            "constant_factorial_term": likelihood["constant_factorial_term"],
            "subset_count": likelihood["subset_count"],
        }
        npz_metrics.update({
            "log_likelihood_iterations": likelihood["iterations"],
            "log_likelihood_values": likelihood["values"],
            "log_likelihood_valid_bins": likelihood["valid_bins_per_iteration"],
        })
    for name, values in image_metric_arrays.items():
        npz_metrics[f"{name}_values"] = values
        npz_metrics[f"{name}_iterations"] = np.arange(1, values.size + 1, dtype=np.int32)
    for name, values in update_metric_arrays.items():
        npz_metrics[f"{name}_values"] = values
        npz_metrics[f"{name}_iterations"] = np.arange(1, values.size + 1, dtype=np.int32)
    if image_records:
        metrics_path = output_dir / "metrics.csv"
        _write_csv(
            metrics_path,
            image_records,
            METRIC_CSV_FIELDS,
        )
        metadata["metrics_file"] = str(metrics_path)
    active_unknowns_path = output_dir / "active_unknowns.csv"
    _write_csv(active_unknowns_path, active_unknowns, ACTIVE_UNKNOWN_CSV_FIELDS)
    metadata["active_unknowns_file"] = str(active_unknowns_path)
    metadata["image_metric_values"] = {
        name: values.tolist() for name, values in image_metric_arrays.items()
    }
    np.savez_compressed(
        output_file,
        high_resolution=high_resolution,
        metadata_json=np.asarray(json.dumps(metadata, sort_keys=True)),
        full_fov_slices=full_fov_slices,
        **matlab_context_arrays,
        **npz_metrics,
    )
    _write_json(output_dir / "run_metadata.json", metadata)
    print(f"Saved {method} reconstruction checkpoints to {output_file} ({elapsed:.3f} s)")
    return output_file


def _common_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--omega-python-root", help="OMEGA source/Python path; defaults to OMEGA_PYTHON_ROOT.")
    parser.add_argument("--veriton-project-root", help="VeritonCT checkout; defaults to VERITON_PROJECT_ROOT.")
    parser.add_argument("--case", choices=tuple(CASE_SPECS), default="nema", help="comparison case (default: nema).")
    parser.add_argument("--tomodata-root", help="tomodata root; defaults to OMEGA_TOMODATA_ROOT.")
    parser.add_argument("--data-dir", help="Shared case input root; for XCAT defaults to OMEGA_XCAT_DATA_DIR.")
    parser.add_argument("--spect-dir", help="Override SPECT input; defaults to the selected case's environment variable.")
    parser.add_argument("--ct-dir", help="Override CT input; defaults to the selected case's environment variable.")
    parser.add_argument("--ground-truth", help="Override ground-truth MAT file; defaults to the selected case's environment variable.")
    parser.add_argument("--iterations", type=int, default=8)
    parser.add_argument(
        "--slice-metric-dimension",
        type=int,
        choices=(1, 2, 3),
        default=3,
        help="dimension normal to Python's per-slice MS-SSIM planes (default: 3).",
    )


def _add_image_metric_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--image-metrics",
        nargs="+",
        choices=AVAILABLE_REFERENCE_METRICS,
        default=None,
        help="reference image metrics to compute (default: all; use --skip-image-metrics to skip them).",
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    calibration_parser = commands.add_parser("calibrate", help="calibrate once from full-FOV ground truth")
    _common_arguments(calibration_parser)
    calibration_parser.add_argument("--output", required=True, help="JSON output path for the gain and metadata.")
    template_parser = commands.add_parser(
        "prepare-attenuation-template",
        help="save the loader-aligned scanner CT attenuation map as an editable MAT template",
    )
    _common_arguments(template_parser)
    template_parser.add_argument("--output", required=True, help="MAT output path for the attenuation template.")
    factor_parser = commands.add_parser("reconstruct", help="run one multiresolution factor")
    _common_arguments(factor_parser)
    _add_image_metric_arguments(factor_parser)
    factor_parser.add_argument(
        "--factor",
        type=_positive_factor,
        required=True,
        help="positive voxel-size factor (defaults used by the LUMI launcher are 1, 2, 4, and 8).",
    )
    factor_parser.add_argument("--calibration-file", required=True)
    factor_parser.add_argument("--output-dir", required=True)
    factor_parser.add_argument(
        "--context-slice-dimension",
        type=int,
        choices=(1, 2, 3),
        default=3,
        help="full-FOV context plane dimension saved with every checkpoint (default: 3).",
    )
    factor_parser.add_argument(
        "--context-slice-index",
        type=int,
        help="zero-based ROI slice index for context planes; defaults to MATLAB's center slice.",
    )
    factor_parser.add_argument(
        "--skip-log-likelihood",
        action="store_true",
        help="skip the per-iteration full-data forward projections and likelihood calculation.",
    )
    factor_parser.add_argument(
        "--skip-image-metrics",
        action="store_true",
        help="skip all reference image metrics computed from the activity reference and ROI mask.",
    )
    factor_parser.add_argument(
        "--update-metrics",
        nargs="+",
        choices=UPDATE_METRICS,
        default=[],
        help="optionally compute checkpoint-to-checkpoint metrics (default: none).",
    )
    baseline_parser = commands.add_parser(
        "reconstruct-baseline", help="run the selected case's full-FOV or truncated-FOV model"
    )
    _common_arguments(baseline_parser)
    _add_image_metric_arguments(baseline_parser)
    baseline_parser.add_argument("--method", choices=("full_fov", "truncated"), required=True)
    baseline_parser.add_argument("--calibration-file", required=True)
    baseline_parser.add_argument("--output-dir", required=True)
    baseline_parser.add_argument(
        "--context-slice-dimension", type=int, choices=(1, 2, 3), default=3,
        help="full-FOV context plane dimension saved with every checkpoint (default: 3).",
    )
    baseline_parser.add_argument(
        "--context-slice-index", type=int,
        help="zero-based ROI slice index for context planes; defaults to MATLAB's center slice.",
    )
    baseline_parser.add_argument("--skip-log-likelihood", action="store_true")
    baseline_parser.add_argument("--skip-image-metrics", action="store_true")
    baseline_parser.add_argument(
        "--update-metrics",
        nargs="+",
        choices=UPDATE_METRICS,
        default=[],
        help="optionally compute checkpoint-to-checkpoint metrics (default: none).",
    )
    summarize_parser = commands.add_parser(
        "summarize", help="combine per-factor metrics and timing CSVs after parallel runs"
    )
    _common_arguments(summarize_parser)
    summarize_parser.add_argument("--output-dir", required=True)
    plot_parser = commands.add_parser(
        "plot-results", help="create metric, timing, and checkpoint-slice PDFs from a run root"
    )
    plot_parser.add_argument("--input-dir", required=True, help="results root created by the reconstruction workers")
    plot_parser.add_argument("--output-dir", help="plot output directory; defaults to <input-dir>/plots")
    plot_parser.add_argument("--case", choices=tuple(CASE_SPECS), default="nema")
    plot_parser.add_argument("--iteration", type=int, help="one-based checkpoint iteration (default: 4, or the latest available if fewer than 4)")
    plot_parser.add_argument("--slice-dimension", type=int, choices=(1, 2, 3), default=3)
    plot_parser.add_argument("--slice-index", type=int, help="zero-based index; defaults to MATLAB's center-slice convention")
    plot_parser.add_argument(
        "--slice-clim",
        nargs=2,
        type=float,
        metavar=("LOW", "HIGH"),
        help="slice image color limits; overrides automatic shared or per-panel limits.",
    )
    plot_parser.add_argument(
        "--independent-slice-color-scales",
        action="store_true",
        help="choose automatic color limits per ROI/context panel; --slice-clim overrides this.",
    )
    plot_parser.add_argument(
        "--colormap",
        default="gray",
        help="Matplotlib colormap for slice images (default: gray).",
    )
    plot_parser.add_argument(
        "--titles",
        dest="show_titles",
        action="store_true",
        help="include figure and panel titles (titles are omitted by default).",
    )
    plot_parser.add_argument(
        "--no-titles",
        dest="show_titles",
        action="store_false",
        help="omit figure and panel titles (the default).",
    )
    plot_parser.set_defaults(show_titles=False)
    plot_parser.add_argument(
        "--no-timing-plot",
        dest="plot_timing",
        action="store_false",
        default=True,
        help="skip the timing PDF while keeping timing data in the run outputs.",
    )
    plot_parser.add_argument(
        "--slice-figure-size",
        nargs=2,
        type=float,
        metavar=("WIDTH", "HEIGHT"),
        help="slice figure size in inches (width height); defaults to 4 inches per subplot.",
    )
    plot_parser.add_argument(
        "--metric-timing-figure-size",
        nargs=2,
        type=float,
        metavar=("WIDTH", "HEIGHT"),
        help="metric and timing figure size in inches; defaults to the current layout sizes.",
    )
    plot_parser.add_argument(
        "--slice-metric-dimension",
        type=int,
        choices=(1, 2, 3),
        help="dimension used for slice-wise MS-SSIM plots; defaults to the saved metric dimension.",
    )
    recompute_parser = commands.add_parser(
        "recompute-metrics", help="recompute reference metrics from a saved reconstruction NPZ"
    )
    _common_arguments(recompute_parser)
    _add_image_metric_arguments(recompute_parser)
    recompute_parser.add_argument("--input", required=True, help="factor NPZ checkpoint file")
    recompute_parser.add_argument("--output-csv", help="optional metrics CSV path")
    recompute_parser.add_argument(
        "--update-metrics",
        nargs="+",
        choices=UPDATE_METRICS,
        default=[],
        help="also recompute selected checkpoint-to-checkpoint metrics.",
    )
    args = parser.parse_args()
    if hasattr(args, "iterations") and args.iterations < 1:
        parser.error("--iterations must be positive")
    if getattr(args, "iteration", None) is not None and args.iteration < 1:
        parser.error("--iteration must be positive")
    if getattr(args, "slice_index", None) is not None and args.slice_index < 0:
        parser.error("--slice-index must be nonnegative")
    if getattr(args, "context_slice_index", None) is not None and args.context_slice_index < 0:
        parser.error("--context-slice-index must be nonnegative")
    try:
        if args.command == "calibrate":
            result = calibrate(args)
            _write_json(Path(args.output).expanduser().resolve(), result)
            print(f"Saved projection calibration gain {result['gain']:.9g} to {args.output}")
        elif args.command == "prepare-attenuation-template":
            result = prepare_attenuation_template(args)
            print(f"Saved aligned CT attenuation template to {result}")
        elif args.command == "summarize":
            result = summarize(args)
            print(json.dumps(result, indent=2, sort_keys=True))
        elif args.command == "plot-results":
            result = plot_results(args)
            print(json.dumps(result, indent=2, sort_keys=True))
        elif args.command == "recompute-metrics":
            result = recompute_metrics(args)
            print(f"Saved recomputed metrics to {result}")
        elif args.command == "reconstruct-baseline":
            run_baseline(args)
        else:
            run_factor(args)
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise


if __name__ == "__main__":
    main()
