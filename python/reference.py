"""MATLAB-compatible placement of activity references and CNR masks.

The helpers in this module port ``mr_compare_load_ground_truth`` and
``mr_compare_prepare_cnr_context``. Arrays use MATLAB's ``(x, y, z)`` axis
order. For the NEMA runner, build the scanner grid from full-FOV options and
the original ROI grid from multiresolution options::

    full_grid = GridSpec.from_options(full_fov_options)
    roi_grid = GridSpec.from_options(mr_options, original_roi=True)
    reference = load_ground_truth(path, full_grid, roi_grid)
    masks = load_cnr_mask(path, full_grid, roi_grid)

``full_volume`` is ``None`` only when the file contains an unannotated
ROI-sized array. Such a reference is sufficient for image metrics, but not
for the suite's full-FOV projection calibration.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any, Literal

import numpy as np


Interpolation = Literal["linear", "nearest"]


def _first_scalar(value: Any, name: str) -> float:
    array = np.asarray(value)
    if array.size == 0:
        raise ValueError(f"OMEGA option {name} is empty.")
    result = float(array.reshape(-1, order="F")[0])
    if not np.isfinite(result):
        raise ValueError(f"OMEGA option {name} must be finite.")
    return result


def _first_dimension(value: Any, name: str) -> int:
    result = int(round(_first_scalar(value, name)))
    if result < 1:
        raise ValueError(f"OMEGA option {name} must be positive.")
    return result


@dataclass(frozen=True)
class GridSpec:
    """A regular ``(x, y, z)`` voxel grid in OMEGA millimetres.

    ``center_omega_mm`` is the physical center of the grid. ``spacing_mm``
    is positive voxel spacing and ``shape`` is ordered x, y, z.
    """

    shape: tuple[int, int, int]
    spacing_mm: tuple[float, float, float]
    center_omega_mm: tuple[float, float, float]

    def __post_init__(self) -> None:
        if len(self.shape) != 3 or any(int(n) < 1 for n in self.shape):
            raise ValueError("GridSpec.shape must contain three positive dimensions.")
        if len(self.spacing_mm) != 3 or any(
            not np.isfinite(d) or d <= 0 for d in self.spacing_mm
        ):
            raise ValueError("GridSpec.spacing_mm must contain three finite positive values.")
        if len(self.center_omega_mm) != 3 or any(
            not np.isfinite(c) for c in self.center_omega_mm
        ):
            raise ValueError("GridSpec.center_omega_mm must contain three finite values.")

    @classmethod
    def from_options(
        cls,
        options: Any,
        *,
        original_roi: bool = False,
        full_extended_fov: bool = False,
    ) -> "GridSpec":
        """Build a grid from OMEGA options.

        For full-FOV options, use the default. For multiresolution options,
        ``original_roi=True`` uses ``NxOrig`` / ``FOVxOrig`` and their y/z
        counterparts, retaining the options' ``oOffset*`` center. To derive
        the extended scanner grid directly from multiresolution options, use
        ``full_extended_fov=True``; it adds ``eFOVShift`` to the center and
        uses ``eFOVSize`` at the original ROI voxel spacing.
        """
        if original_roi and full_extended_fov:
            raise ValueError("Choose either original_roi or full_extended_fov.")
        if full_extended_fov:
            original_shape = tuple(
                _first_dimension(getattr(options, key), key)
                for key in ("NxOrig", "NyOrig", "NzOrig")
            )
            original_fov = tuple(
                _first_scalar(getattr(options, key), key)
                for key in ("FOVxOrig", "FOVyOrig", "axialFOVOrig")
            )
            fov = tuple(
                _first_scalar(value, name)
                for value, name in zip(options.eFOVSize, ("eFOVSize[0]", "eFOVSize[1]", "eFOVSize[2]"))
            )
            spacing = tuple(original_fov[i] / original_shape[i] for i in range(3))
            shape = tuple(int(round(fov[i] / spacing[i])) for i in range(3))
            base_center = tuple(
                _first_scalar(getattr(options, key), key)
                for key in ("oOffsetX", "oOffsetY", "oOffsetZ")
            )
            shift = tuple(
                _first_scalar(value, f"eFOVShift[{i}]")
                for i, value in enumerate(options.eFOVShift)
            )
            center = tuple(base_center[i] + shift[i] for i in range(3))
            return cls(
                shape=shape,
                spacing_mm=spacing,
                center_omega_mm=center,
            )

        if original_roi:
            dimension_names = ("NxOrig", "NyOrig", "NzOrig")
            fov_names = ("FOVxOrig", "FOVyOrig", "axialFOVOrig")
        else:
            dimension_names = ("Nx", "Ny", "Nz")
            fov_names = ("FOVa_x", "FOVa_y", "axial_fov")
        shape = tuple(_first_dimension(getattr(options, key), key) for key in dimension_names)
        fov = tuple(_first_scalar(getattr(options, key), key) for key in fov_names)
        center = tuple(
            _first_scalar(getattr(options, key), key)
            for key in ("oOffsetX", "oOffsetY", "oOffsetZ")
        )
        spacing = tuple(fov[axis] / shape[axis] for axis in range(3))
        return cls(shape=shape, spacing_mm=spacing, center_omega_mm=center)


@dataclass(frozen=True)
class GroundTruth:
    """Activity reference placed on the scanner and optional high-resolution grids."""

    source_file: Path
    variable_name: str
    source_grid: GridSpec | None
    full_grid: GridSpec
    high_resolution_grid: GridSpec | None
    full_volume: np.ndarray | None
    high_resolution_volume: np.ndarray | None


@dataclass(frozen=True)
class CNRMask:
    """Labeled CNR mask and its signal/background boolean masks."""

    source_file: Path
    variable_name: str
    source_grid: GridSpec | None
    full_grid: GridSpec
    high_resolution_grid: GridSpec
    full_mask: np.ndarray | None
    high_resolution_mask: np.ndarray
    signal_mask: np.ndarray
    background_mask: np.ndarray


def _restore_matlab_axes(value: np.ndarray) -> np.ndarray:
    """Undo h5py's reversed dimension order for MATLAB v7.3 datasets."""
    if value.ndim > 1:
        return value.transpose(tuple(reversed(range(value.ndim))))
    return value


def _unwrap_singleton(value: Any) -> Any:
    while isinstance(value, np.ndarray) and value.size == 1 and value.dtype.kind == "O":
        value = value.reshape(-1, order="F")[0]
    return value


def _member(value: Any, key: str) -> Any | None:
    value = _unwrap_singleton(value)
    if isinstance(value, dict):
        return value.get(key)
    if isinstance(value, np.void) and value.dtype.names and key in value.dtype.names:
        return value[key]
    if hasattr(value, key):
        return getattr(value, key)
    if isinstance(value, np.ndarray) and value.dtype.names and key in value.dtype.names:
        return value[key]
    return None


def _numeric(value: Any) -> np.ndarray | None:
    value = _unwrap_singleton(value)
    if value is None or isinstance(value, (dict, str, bytes)):
        return None
    try:
        array = np.asarray(value)
    except (TypeError, ValueError):
        return None
    if array.dtype.kind not in "biuf":
        return None
    return array


def _h5_decode(node: Any, handle: Any) -> Any:
    """Decode the numeric/string/struct subset needed from MATLAB v7.3 MAT."""
    import h5py

    if isinstance(node, h5py.Group):
        return {
            key: _h5_decode(node[key], handle)
            for key in node.keys()
            if not key.startswith("#")
        }

    value = node[()]
    reference_dtype = h5py.check_dtype(ref=node.dtype)
    if reference_dtype is not None:
        refs = np.asarray(value)
        matlab_shape = tuple(reversed(refs.shape)) if refs.ndim > 1 else refs.shape
        decoded = [
            _h5_decode(handle[ref], handle) if ref else None
            for ref in refs.reshape(-1, order="F")
        ]
        if len(decoded) == 1:
            return decoded[0]
        return np.asarray(decoded, dtype=object).reshape(matlab_shape, order="F")

    matlab_class = node.attrs.get("MATLAB_class", b"")
    if isinstance(matlab_class, bytes):
        matlab_class = matlab_class.decode("ascii", errors="ignore")
    array = _restore_matlab_axes(np.asarray(value))
    if matlab_class == "char":
        chars = array.reshape(-1, order="F")
        return "".join(chr(int(char)) for char in chars if int(char) != 0)
    return array


def _read_mat(path: Path, variable: str | None) -> tuple[str, np.ndarray, Any]:
    """Return the requested volume and root grid/metadata using SciPy or h5py."""
    try:
        from scipy.io import loadmat

        try:
            data = loadmat(path, struct_as_record=False, squeeze_me=False)
            names = [variable] if variable else [
                name for name in data if not name.startswith("__")
            ]
            for name in names:
                if name not in data:
                    continue
                candidate = _numeric(data[name])
                if candidate is not None and candidate.size > 1:
                    roots = {key: data[key] for key in ("grid", "metadata") if key in data}
                    return name, candidate, roots
            if variable:
                raise KeyError(f"Variable {variable!r} was not found in {path}.")
            raise ValueError(f"No numeric reference volume was found in {path}.")
        except (NotImplementedError, ValueError, OSError):
            # MATLAB v7.3 is HDF5; SciPy does not support it.
            pass
    except ImportError:
        loadmat = None

    try:
        import h5py
    except ImportError as exc:
        if loadmat is None:
            raise RuntimeError("Reading MAT files requires SciPy; MATLAB v7.3 also requires h5py.") from exc
        raise RuntimeError(f"Could not read {path}; install h5py for MATLAB v7.3 files.") from exc

    try:
        with h5py.File(path, "r") as handle:
            if variable is not None:
                if variable not in handle:
                    raise KeyError(f"Variable {variable!r} was not found in {path}.")
                name = variable
            else:
                candidates = [
                    key for key in handle.keys()
                    if not key.startswith("#") and key not in {"grid", "metadata"}
                ]
                name = next(
                    (key for key in candidates
                     if isinstance(handle[key], h5py.Dataset)
                     and h5py.check_dtype(ref=handle[key].dtype) is None
                     and handle[key].dtype.kind in "biuf"
                     and np.asarray(handle[key]).size > 1),
                    "",
                )
                if not name:
                    raise ValueError(f"No numeric reference volume was found in {path}.")
            raw = _h5_decode(handle[name], handle)
            candidate = _numeric(raw)
            if candidate is None or candidate.size <= 1:
                raise ValueError(f"Variable {name!r} in {path} is not a numeric volume.")
            roots = {
                key: _h5_decode(handle[key], handle)
                for key in ("grid", "metadata") if key in handle
            }
            return name, candidate, roots
    except OSError as exc:
        raise ValueError(f"Could not decode MAT file {path}: {exc}") from exc


def _load_source_grid(root: Any, volume_shape: tuple[int, ...]) -> GridSpec | None:
    grid = _member(root, "grid")
    metadata = _member(root, "metadata")
    if grid is None:
        grid = _member(metadata, "mapGrid")
        if grid is None:
            grid = _member(metadata, "grid")
    if grid is None:
        return None

    def vector(key: str) -> np.ndarray | None:
        value = _numeric(_member(grid, key))
        return None if value is None else value.reshape(-1, order="F").astype(np.float64)

    raw_size = vector("size")
    if raw_size is None or raw_size.size == 0:
        if len(volume_shape) > 3 and any(n != 1 for n in volume_shape[3:]):
            raise ValueError(f"Ground-truth volume must be 3D; got shape {volume_shape}.")
        shape = tuple(int(n) for n in volume_shape[:3])
        if len(shape) < 3:
            shape = shape + (1,) * (3 - len(shape))
    else:
        if raw_size.size < 3:
            raise ValueError("Ground-truth grid metadata 'size' must provide x, y, and z.")
        shape = tuple(int(round(v)) for v in raw_size[:3])

    raw_spacing = vector("spacingMm")
    if raw_spacing is None or raw_spacing.size == 0:
        fov = [vector(key) for key in ("FOVa_x", "FOVa_y", "axial_fov")]
        if any(value is None or value.size == 0 for value in fov):
            raise ValueError(
                "Grid metadata needs spacingMm or FOVa_x/FOVa_y/axial_fov."
            )
        spacing = tuple(float(value[0]) / shape[i] for i, value in enumerate(fov))
    else:
        if raw_spacing.size < 3:
            raise ValueError("Ground-truth grid metadata 'spacingMm' must provide x, y, and z.")
        spacing = tuple(float(v) for v in raw_spacing[:3])

    raw_center = vector("centerOmegaMm")
    if raw_center is None or raw_center.size < 3:
        raise ValueError("Ground-truth grid metadata must include centerOmegaMm.")
    if tuple(shape) != tuple(int(n) for n in volume_shape[:3]):
        if int(np.prod(shape)) != int(np.prod(volume_shape)):
            raise ValueError(
                f"Metadata grid shape {shape} does not match volume shape {volume_shape}."
            )
    return GridSpec(
        shape=shape,
        spacing_mm=spacing,
        center_omega_mm=tuple(float(v) for v in raw_center[:3]),
    )


def _as_3d(volume: Any, expected_shape: tuple[int, int, int] | None = None) -> np.ndarray:
    array = np.asarray(volume, dtype=np.float32).squeeze()
    if expected_shape is not None:
        if array.size != int(np.prod(expected_shape)):
            raise ValueError(
                f"Volume shape {array.shape} does not match metadata grid shape {expected_shape}."
            )
        if tuple(array.shape) != expected_shape:
            array = array.reshape(expected_shape, order="F")
    elif array.ndim != 3:
        if array.ndim < 3 and array.size > 1:
            # A 2-D MATLAB matrix may be a flattened 3-D array; callers decide
            # the expected shape before using it.
            return array
        raise ValueError(f"Expected a 3-D volume, got shape {array.shape}.")
    return array


def _axis_centers(grid: GridSpec, axis: int) -> np.ndarray:
    return grid.center_omega_mm[axis] + (
        np.arange(grid.shape[axis], dtype=np.float64) - (grid.shape[axis] - 1) / 2
    ) * grid.spacing_mm[axis]


def _sample_grid(
    volume: np.ndarray,
    source: GridSpec,
    target: GridSpec,
    *,
    method: Interpolation,
    fill_value: float,
) -> np.ndarray:
    if method not in ("linear", "nearest"):
        raise ValueError("Interpolation method must be 'linear' or 'nearest'.")
    if volume.shape != source.shape:
        if volume.size != int(np.prod(source.shape)):
            raise ValueError(
                f"Volume shape {volume.shape} does not match source grid {source.shape}."
            )
        volume = volume.reshape(source.shape, order="F")
    if (
        source.shape == target.shape
        and np.allclose(source.spacing_mm, target.spacing_mm, rtol=0, atol=1e-12)
        and np.allclose(source.center_omega_mm, target.center_omega_mm, rtol=0, atol=1e-12)
    ):
        return np.asarray(volume, dtype=np.float32).copy(order="F")
    try:
        from scipy.ndimage import map_coordinates
    except ImportError as exc:
        raise RuntimeError("SciPy is required to resample a grid-annotated MAT volume.") from exc

    source_first = np.asarray(
        [source.center_omega_mm[i] - (source.shape[i] - 1) * source.spacing_mm[i] / 2
         for i in range(3)],
        dtype=np.float64,
    )
    source_index_axes = [
        (_axis_centers(target, axis) - source_first[axis]) / source.spacing_mm[axis]
        for axis in range(3)
    ]
    output = np.empty(target.shape, dtype=np.float32, order="F")
    order = 1 if method == "linear" else 0
    # Keep temporary coordinate arrays bounded for the 256^3 scanner grid.
    x, y = np.meshgrid(source_index_axes[0], source_index_axes[1], indexing="ij")
    for z_start in range(0, target.shape[2], 8):
        z_stop = min(z_start + 8, target.shape[2])
        z = np.broadcast_to(
            source_index_axes[2][None, None, z_start:z_stop],
            (target.shape[0], target.shape[1], z_stop - z_start),
        )
        coordinates = np.asarray(
            [
                np.broadcast_to(x[:, :, None], z.shape),
                np.broadcast_to(y[:, :, None], z.shape),
                z,
            ],
            dtype=np.float64,
        )
        output[:, :, z_start:z_stop] = map_coordinates(
            volume,
            coordinates,
            order=order,
            mode="constant",
            cval=float(fill_value),
            prefilter=False,
        )
    return output


def _matlab_round(values: np.ndarray) -> np.ndarray:
    values = np.asarray(values, dtype=np.float64)
    return np.copysign(np.floor(np.abs(values) + 0.5), values)


def _crop_to_grid(
    full_volume: np.ndarray,
    full_grid: GridSpec,
    roi_grid: GridSpec,
    *,
    method: Interpolation,
) -> np.ndarray:
    """Sample full grid at ROI voxel centers, matching MATLAB's physical crop."""
    source_coordinates = [
        (_axis_centers(roi_grid, axis) - _axis_centers(full_grid, axis)[0])
        / full_grid.spacing_mm[axis]
        for axis in range(3)
    ]
    rounded = [_matlab_round(coords) for coords in source_coordinates]
    for axis in range(3):
        if rounded[axis][0] < 0 or rounded[axis][-1] >= full_grid.shape[axis]:
            raise ValueError(
                f"High-resolution ROI grid lies outside full-FOV axis {axis} "
                f"of shape {full_grid.shape}."
            )
    aligned = all(np.all(np.abs(source_coordinates[i] - rounded[i]) < 1e-8) for i in range(3))
    if aligned:
        starts = [int(coords[0]) for coords in rounded]
        stops = [int(coords[-1]) + 1 for coords in rounded]
        return np.asarray(
            full_volume[
                starts[0]:stops[0],
                starts[1]:stops[1],
                starts[2]:stops[2],
            ],
            dtype=np.float32,
        ).copy(order="F")
    return _sample_grid(
        full_volume,
        full_grid,
        roi_grid,
        method=method,
        fill_value=0.0,
    )


def sample_to_grid(
    volume: Any,
    source_grid: GridSpec,
    target_grid: GridSpec,
    *,
    interpolation: Interpolation = "linear",
    fill_value: float = 0.0,
) -> np.ndarray:
    """Resample a 3-D array between explicit physical grids."""
    source = _as_3d(volume, source_grid.shape)
    return _sample_grid(
        source,
        source_grid,
        target_grid,
        method=interpolation,
        fill_value=fill_value,
    )


def _place_array(
    array: np.ndarray,
    root: Any,
    full_grid: GridSpec,
    high_resolution_grid: GridSpec | None,
    *,
    method: Interpolation,
    fill_value: float,
    variable_name: str,
) -> tuple[GridSpec | None, np.ndarray | None, np.ndarray | None]:
    array = np.asarray(array, dtype=np.float32).squeeze()
    source_grid = _load_source_grid(root, tuple(array.shape))

    if source_grid is not None:
        volume = _as_3d(array, source_grid.shape)
        full = _sample_grid(
            volume, source_grid, full_grid, method=method, fill_value=fill_value
        )
        high = (
            _crop_to_grid(full, full_grid, high_resolution_grid, method=method)
            if high_resolution_grid is not None
            else None
        )
        return source_grid, full, high

    if array.size == int(np.prod(full_grid.shape)):
        full = array.reshape(full_grid.shape, order="F")
        high = (
            _crop_to_grid(full, full_grid, high_resolution_grid, method=method)
            if high_resolution_grid is not None
            else None
        )
        return None, full, high

    if high_resolution_grid is not None and array.size == int(np.prod(high_resolution_grid.shape)):
        high = array.reshape(high_resolution_grid.shape, order="F")
        return None, None, high

    high_shape = high_resolution_grid.shape if high_resolution_grid is not None else None
    raise ValueError(
        f"{variable_name} shape {array.shape} does not match full-FOV grid "
        f"{full_grid.shape} or high-resolution ROI grid {high_shape}."
    )


def load_ground_truth(
    path: str | Path,
    full_grid: GridSpec,
    high_resolution_grid: GridSpec | None = None,
    *,
    variable: str | None = "ground_truth",
    interpolation: Interpolation = "linear",
    fill_value: float = 0.0,
) -> GroundTruth:
    """Load and place activity on the scanner grid and optional high-res ROI.

    MAT arrays without grid metadata are accepted when their element count
    matches either target grid; reshaping follows MATLAB column-major order.
    Grid metadata is read from root ``grid``, ``metadata.mapGrid``, or
    ``metadata.grid`` and must specify ``centerOmegaMm`` plus either
    ``spacingMm`` or all three FOV fields.
    """
    path = Path(path).expanduser().resolve()
    if not path.is_file():
        raise FileNotFoundError(f"Ground-truth MAT file does not exist: {path}")
    variable_name, array, root = _read_mat(path, variable)
    source_grid, full, high = _place_array(
        array,
        root,
        full_grid,
        high_resolution_grid,
        method=interpolation,
        fill_value=fill_value,
        variable_name="Ground-truth volume",
    )
    return GroundTruth(
        source_file=path,
        variable_name=variable_name,
        source_grid=source_grid,
        full_grid=full_grid,
        high_resolution_grid=high_resolution_grid,
        full_volume=full,
        high_resolution_volume=high,
    )


def _round_mask(mask: np.ndarray) -> np.ndarray:
    rounded = _matlab_round(np.asarray(mask, dtype=np.float64))
    rounded = np.where(np.isfinite(rounded), rounded, 0)
    return np.clip(rounded, 0, 255).astype(np.uint8)


def load_cnr_mask(
    path: str | Path,
    full_grid: GridSpec,
    high_resolution_grid: GridSpec,
    *,
    variable: str = "CNR_mask",
    require_background: bool = True,
) -> CNRMask:
    """Load labels (1=signal, 2=background, 0=ignored) onto the ROI.

    A full-sized mask is resampled to the scanner grid with nearest-neighbor
    interpolation, then cropped to the high-resolution voxel centers. An
    unannotated ROI-only mask is used directly. Set ``require_background`` to
    false for the MATLAB ``signal_cv``-only case.
    """
    path = Path(path).expanduser().resolve()
    if not path.is_file():
        raise FileNotFoundError(f"CNR mask MAT file does not exist: {path}")
    variable_name, array, root = _read_mat(path, variable)
    source_grid, full, high = _place_array(
        array,
        root,
        full_grid,
        high_resolution_grid,
        method="nearest",
        fill_value=0.0,
        variable_name="CNR mask",
    )
    if high is None:
        raise ValueError("Could not place CNR mask on the high-resolution ROI grid.")
    full_mask = _round_mask(full) if full is not None else None
    high_mask = _round_mask(high)
    signal = high_mask == 1
    background = high_mask == 2
    if not np.any(signal):
        raise ValueError(f"CNR mask {variable_name!r} has no label-1 signal voxels in the ROI.")
    if require_background and not np.any(background):
        raise ValueError(f"CNR mask {variable_name!r} has no label-2 background voxels in the ROI.")
    return CNRMask(
        source_file=path,
        variable_name=variable_name,
        source_grid=source_grid,
        full_grid=full_grid,
        high_resolution_grid=high_resolution_grid,
        full_mask=full_mask,
        high_resolution_mask=high_mask,
        signal_mask=signal,
        background_mask=background,
    )


__all__ = [
    "CNRMask",
    "GridSpec",
    "GroundTruth",
    "load_cnr_mask",
    "load_ground_truth",
    "sample_to_grid",
]
