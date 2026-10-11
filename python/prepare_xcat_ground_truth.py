#!/usr/bin/env python3
"""Convert the XCAT activity binary into the comparison suite's MAT reference.

This ports ``data_prep/XCAT_ground_truth.m``. The conversion scale is a
required argument because the binary's activity units must be validated by
the user; the utility never guesses or supplies a scale.

The input is a native-endian float32 binary containing exactly 256 x 256 x
192 values. Output arrays use MATLAB's (x, y, z) axis order. The MAT file
contains ``ground_truth`` in kBq/mL, ``CNR_mask`` (1=signal, 2=background,
0=ignored), and a full-scanner ``grid`` structure with the physical geometry.
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path
from typing import Any

import numpy as np


SOURCE_SHAPE = (256, 256, 192)
TARGET_SHAPE = (256, 256, 256)
PITCH_MM = 2.46
GRID_CENTER_OMEGA_MM = (39.36, -59.04, -4.92)
SCANNER_COORDINATE_SYSTEM = "OMEGA scanner coordinates"
RAW_SENTINEL_SIGNAL = 75.0


def _convert_activity(raw_path: Path, scale_kbq_per_ml: float) -> tuple[np.ndarray, np.ndarray]:
    """Read and orient the binary, pad/crop it, then form activity and mask."""
    expected_values = math.prod(SOURCE_SHAPE)
    expected_bytes = expected_values * np.dtype(np.float32).itemsize
    actual_bytes = raw_path.stat().st_size
    if actual_bytes != expected_bytes:
        raise ValueError(
            f"Expected {expected_values:,} float32 values ({expected_bytes:,} bytes) "
            f"in {raw_path}, found {actual_bytes:,} bytes."
        )

    # MATLAB fread uses the host's native byte order. The intended LUMI and
    # Veriton environments are little-endian, as is the usual source binary.
    source = np.fromfile(raw_path, dtype=np.dtype("=f4"))
    if source.size != expected_values:
        raise ValueError(
            f"Expected {expected_values:,} float32 values in {raw_path}, "
            f"read {source.size:,}."
        )
    source = source.reshape(SOURCE_SHAPE, order="F")
    if np.any(~np.isfinite(source)):
        raise ValueError("The XCAT activity binary contains NaN or infinite values.")
    if np.any(source < 0):
        raise ValueError("The XCAT activity binary contains negative activity values.")

    # Match MATLAB in order: flipud, rot90 in the x/y plane, then flip in z.
    oriented = np.flip(source, axis=0)
    oriented = np.rot90(oriented, k=1, axes=(0, 1))
    oriented = np.flip(oriented, axis=2)

    # MATLAB pads 64 slices on each side and takes the centered 256-slice
    # window. With axialShift=0 this leaves 32 zero slices at either end of
    # the original 192-slice activity volume.
    padded = np.pad(oriented, ((0, 0), (0, 0), (64, 64)), mode="constant")
    first_z = (padded.shape[2] - TARGET_SHAPE[2]) // 2
    stop_z = first_z + TARGET_SHAPE[2]
    raw_full_grid = np.asarray(padded[:, :, first_z:stop_z], dtype=np.float32)
    if raw_full_grid.shape != TARGET_SHAPE:
        raise RuntimeError(
            f"Internal XCAT grid conversion produced {raw_full_grid.shape}, "
            f"expected {TARGET_SHAPE}."
        )

    # Preserve the MATLAB data-preparation rule: classify raw value 75 before
    # applying the physical activity scale.
    cnr_mask = np.zeros(TARGET_SHAPE, dtype=np.uint8, order="F")
    cnr_mask[raw_full_grid > 0] = 2
    cnr_mask[raw_full_grid == RAW_SENTINEL_SIGNAL] = 1

    scale_float32 = np.float32(scale_kbq_per_ml)
    if not np.isfinite(scale_float32) or scale_float32 <= 0:
        raise ValueError("The activity scale must be representable as a positive float32 value.")
    ground_truth = np.asarray(raw_full_grid * scale_float32, dtype=np.float32)
    if np.any(~np.isfinite(ground_truth)):
        raise ValueError("The scaled XCAT activity exceeds the finite float32 range.")
    return np.asfortranarray(ground_truth), cnr_mask


def _grid_metadata() -> dict[str, Any]:
    """Return the full XCAT scanner grid in MATLAB-compatible field names."""
    return {
        "size": np.asarray(TARGET_SHAPE, dtype=np.float64),
        "spacingMm": np.full(3, PITCH_MM, dtype=np.float64),
        "centerOmegaMm": np.asarray(GRID_CENTER_OMEGA_MM, dtype=np.float64),
        "coordinateSystem": SCANNER_COORDINATE_SYSTEM,
    }


def prepare_xcat_ground_truth(
    input_path: str | Path,
    output_path: str | Path,
    scale_kbq_per_ml: float,
) -> Path:
    """Create the XCAT ground-truth MAT file and return its resolved path."""
    raw_path = Path(input_path).expanduser().resolve()
    destination = Path(output_path).expanduser().resolve()
    if not raw_path.is_file():
        raise FileNotFoundError(f"XCAT activity binary does not exist: {raw_path}")
    if not math.isfinite(scale_kbq_per_ml) or scale_kbq_per_ml <= 0:
        raise ValueError("The activity scale must be finite and greater than zero.")
    if destination.suffix.lower() != ".mat":
        raise ValueError(f"Output path must end in .mat: {destination}")

    try:
        from scipy.io import savemat
    except ImportError as exc:
        raise RuntimeError("Writing the XCAT MAT file requires SciPy.") from exc

    ground_truth, cnr_mask = _convert_activity(raw_path, scale_kbq_per_ml)
    grid = _grid_metadata()
    metadata = {
        "mapGrid": grid,
        "groundTruthUnits": "kBq/mL",
        "activityScaleKBqPerMl": float(scale_kbq_per_ml),
        "cnrMaskLabels": "1=raw value 75 signal; 2=other positive raw values; 0=ignored",
        "sourceBinary": str(raw_path),
    }

    destination.parent.mkdir(parents=True, exist_ok=True)
    savemat(
        str(destination),
        {
            "ground_truth": ground_truth,
            "CNR_mask": cnr_mask,
            "grid": grid,
            "metadata": metadata,
        },
        appendmat=False,
        do_compression=True,
        long_field_names=True,
    )
    return destination


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="XCAT 256x256x192 float32 activity binary.")
    parser.add_argument("--output", required=True, help="Destination MAT file (must end in .mat).")
    parser.add_argument(
        "--scale-kbq-per-ml",
        required=True,
        type=float,
        help=(
            "Validated physical conversion factor from a raw XCAT value to kBq/mL; "
            "the scale is never inferred."
        ),
    )
    return parser


def main() -> None:
    args = _build_parser().parse_args()
    try:
        output = prepare_xcat_ground_truth(args.input, args.output, args.scale_kbq_per_ml)
    except Exception as exc:
        raise SystemExit(f"ERROR: {exc}") from exc
    print(f"Saved XCAT ground truth and CNR mask to {output}")


if __name__ == "__main__":
    main()
