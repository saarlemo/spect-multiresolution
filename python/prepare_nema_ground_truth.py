#!/usr/bin/env python3
"""Create the NEMA ground-truth and CNR-mask variables from ``L3D``.

This ports the deterministic label-to-value lookups in
``data_prep/NEMA_segmented_to_ground_truth.m`` and
``data_prep/NEMA_segmented_to_CNRmask.m``. It does not create or modify the
segmentation itself. The source MAT file is copied to the destination, with
``ground_truth`` and ``CNR_mask`` added or replaced while retaining its other
variables. Both output arrays follow MATLAB's original ``(x, y, z)`` axis
order and use double precision, matching the MATLAB lookup tables.

Example::

    python python/prepare_nema_ground_truth.py \
        --input MultiResResults_NEMA_256fov_8i12s_normalized/NEMA_attenuation_map.mat \
        --output /path/to/NEMA_attenuation_map_prepared.mat

MATLAB v7.3 files are handled through h5py. Older MAT files are read and
rewritten through SciPy; the variables and array shapes are retained, though
the container is rewritten in MAT v5 format.
"""

from __future__ import annotations

import argparse
import os
import shutil
import tempfile
from pathlib import Path
from typing import Any

import numpy as np


CNR_LABELS = (0, 1, 3, 6, 9, 8, 16, 18, 19)
CNR_VALUES = (0.0, 2.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0)
ACTIVITY_LABELS = (0, 1, 3, 6, 9, 8, 16, 18, 19)
ACTIVITY_VALUES_KBQ_PER_ML = (0.0, 19.9, 0.0, 0.0, 0.0, 160.6, 160.6, 160.6, 160.6)


def _label_volume(value: Any) -> np.ndarray:
    """Validate and return the MATLAB-oriented label volume."""
    labels = np.asarray(value)
    if labels.ndim != 3 or any(length < 1 for length in labels.shape):
        raise ValueError(f"L3D must be a nonempty 3D volume; found shape {labels.shape}.")
    if labels.dtype.kind not in "biuf":
        raise ValueError(f"L3D must contain numeric labels; found dtype {labels.dtype}.")
    if not np.all(np.isfinite(labels)):
        raise ValueError("L3D contains NaN or infinite labels.")
    if np.any(labels < 0):
        raise ValueError("L3D contains negative labels, which cannot index the MATLAB LUT.")
    if np.any(labels != np.floor(labels)):
        raise ValueError("L3D contains non-integer labels, which cannot index the MATLAB LUT.")
    return labels


def _map_labels(labels: np.ndarray, label_ids: tuple[int, ...], values: tuple[float, ...]) -> np.ndarray:
    """Apply the MATLAB lookup semantics without allocating a label-sized LUT."""
    output = np.zeros(labels.shape, dtype=np.float64, order="F")
    for label_id, mapped_value in zip(label_ids, values):
        output[labels == label_id] = mapped_value
    return output


def convert_nema_labels(label_volume: Any) -> tuple[np.ndarray, np.ndarray]:
    """Return ``ground_truth`` (kBq/mL) and ``CNR_mask`` from ``L3D``.

    Labels absent from the MATLAB lookup tables map to zero, including
    segmentation classes added by a later segmentation version.
    """
    labels = _label_volume(label_volume)
    cnr_mask = _map_labels(labels, CNR_LABELS, CNR_VALUES)
    ground_truth = _map_labels(labels, ACTIVITY_LABELS, ACTIVITY_VALUES_KBQ_PER_ML)
    return ground_truth, cnr_mask


def _temporary_path(destination: Path) -> Path:
    """Reserve a temporary MAT path beside the destination for atomic replace."""
    fd, raw_path = tempfile.mkstemp(
        prefix=f".{destination.stem}.", suffix=".mat", dir=destination.parent
    )
    os.close(fd)
    return Path(raw_path)


def _is_hdf5_file(path: Path) -> bool:
    """Detect HDF5 containers, including MATLAB v7.3 files with a user block."""
    try:
        import h5py
    except ImportError:
        # HDF5 permits its signature at offset zero or at powers of two
        # starting at 512 bytes. MATLAB v7.3 files commonly use a 512-byte
        # user block containing the MATLAB header before that signature.
        size = path.stat().st_size
        offsets = [0]
        offset = 512
        while offset + 8 <= size:
            offsets.append(offset)
            offset *= 2
        with path.open("rb") as stream:
            for offset in offsets:
                stream.seek(offset)
                if stream.read(8) == b"\x89HDF\r\n\x1a\n":
                    return True
        return False
    return bool(h5py.is_hdf5(path))


def _read_hdf5_l3d(source: Path) -> np.ndarray:
    try:
        import h5py
    except ImportError as exc:
        raise RuntimeError("Reading MATLAB v7.3 files requires h5py.") from exc

    with h5py.File(source, "r") as handle:
        if "L3D" not in handle or not isinstance(handle["L3D"], h5py.Dataset):
            raise KeyError(f"MAT file does not contain a top-level numeric L3D variable: {source}")
        dataset = handle["L3D"]
        if h5py.check_dtype(ref=dataset.dtype) is not None:
            raise ValueError("L3D is a MATLAB object-reference array, not a numeric label volume.")
        raw = np.asarray(dataset[()])
        # MATLAB v7.3 stores each array with reversed dimension order.
        matlab_axes = tuple(reversed(range(raw.ndim))) if raw.ndim > 1 else tuple(range(raw.ndim))
        return _label_volume(raw.transpose(matlab_axes) if raw.ndim > 1 else raw)


def _write_hdf5_output(source: Path, temporary: Path, ground_truth: np.ndarray, cnr_mask: np.ndarray) -> None:
    try:
        import h5py
    except ImportError as exc:
        raise RuntimeError("Writing MATLAB v7.3 files requires h5py.") from exc

    shutil.copy2(source, temporary)
    with h5py.File(temporary, "r+") as handle:
        for name, matlab_array in (("ground_truth", ground_truth), ("CNR_mask", cnr_mask)):
            if name in handle:
                del handle[name]
            matlab_axes = tuple(reversed(range(matlab_array.ndim)))
            dataset = handle.create_dataset(
                name,
                data=matlab_array.transpose(matlab_axes),
                compression="gzip",
                compression_opts=4,
                shuffle=True,
            )
            dataset.attrs["MATLAB_class"] = np.bytes_("double")


def _read_classic_l3d(source: Path) -> tuple[dict[str, Any], np.ndarray]:
    try:
        from scipy.io import loadmat
    except ImportError as exc:
        raise RuntimeError("Reading and writing MAT files requires SciPy.") from exc

    try:
        variables = loadmat(source, struct_as_record=True, squeeze_me=False)
    except NotImplementedError as exc:
        raise RuntimeError(
            "This MAT version is not supported by SciPy; MATLAB v7.3 files require h5py."
        ) from exc
    if "L3D" not in variables:
        raise KeyError(f"MAT file does not contain a top-level L3D variable: {source}")
    label_volume = _label_volume(variables["L3D"])
    preserved = {name: value for name, value in variables.items() if not name.startswith("__")}
    return preserved, label_volume


def prepare_nema_ground_truth(input_path: str | Path, output_path: str | Path) -> Path:
    """Copy a NEMA attenuation-map MAT file and populate its lookup variables."""
    source = Path(input_path).expanduser().resolve()
    destination = Path(output_path).expanduser().resolve()
    if not source.is_file():
        raise FileNotFoundError(f"Input MAT file does not exist: {source}")
    if source.suffix.lower() != ".mat" or destination.suffix.lower() != ".mat":
        raise ValueError("Input and output paths must end in .mat.")

    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = _temporary_path(destination)
    try:
        if _is_hdf5_file(source):
            labels = _read_hdf5_l3d(source)
            ground_truth, cnr_mask = convert_nema_labels(labels)
            _write_hdf5_output(source, temporary, ground_truth, cnr_mask)
        else:
            variables, labels = _read_classic_l3d(source)
            ground_truth, cnr_mask = convert_nema_labels(labels)
            variables["ground_truth"] = ground_truth
            variables["CNR_mask"] = cnr_mask
            try:
                from scipy.io import savemat
            except ImportError as exc:
                raise RuntimeError("Writing MAT files requires SciPy.") from exc
            savemat(
                str(temporary),
                variables,
                appendmat=False,
                do_compression=True,
                long_field_names=True,
                format="5",
            )
        temporary.replace(destination)
    finally:
        temporary.unlink(missing_ok=True)
    return destination


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="NEMA attenuation-map MAT file containing L3D.")
    parser.add_argument(
        "--output",
        required=True,
        help="Destination MAT file. It may equal --input to replace variables in place.",
    )
    return parser


def main() -> None:
    args = _build_parser().parse_args()
    try:
        output = prepare_nema_ground_truth(args.input, args.output)
    except Exception as exc:
        raise SystemExit(f"ERROR: {exc}") from exc
    print(f"Saved NEMA ground truth and CNR mask to {output}")


if __name__ == "__main__":
    main()
