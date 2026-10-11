#!/usr/bin/env python3
"""Animate multiresolution checkpoint NPZ files.

The ``animate`` command writes reconstruction GIFs for the high-resolution ROI
and, when saved in the NPZ files, the full-FOV context slice. The ``difference``
command compares two run directories and writes A-minus-B GIFs for both views.
NPZs are read directly; MATLAB exports are not required.
"""

from __future__ import annotations

import argparse
import json
import math
import re
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

import numpy as np


@dataclass
class ModelData:
    key: str
    label: str
    factor: float | None
    volume: np.ndarray
    full_fov_slices: np.ndarray | None
    full_fov_iterations: np.ndarray | None
    full_fov_metadata: dict | None
    source: Path


@dataclass
class RunData:
    root: Path
    case_name: str
    case_slug: str
    models: dict[str, ModelData]

    @property
    def ordered_models(self) -> list[ModelData]:
        return sorted(self.models.values(), key=_model_order)


def _model_order(model: ModelData) -> tuple[int, float]:
    if model.key == "full_fov":
        return (0, 0.0)
    if model.key.startswith("multires_"):
        return (1, float(model.factor or 0.0))
    return (2, 0.0)


def _read_metadata(npz: np.lib.npyio.NpzFile, path: Path) -> dict:
    if "metadata_json" not in npz.files:
        raise ValueError(f"{path} has no metadata_json field; expected a suite checkpoint NPZ.")
    try:
        metadata = json.loads(str(npz["metadata_json"].item()))
    except (json.JSONDecodeError, ValueError) as exc:
        raise ValueError(f"{path} contains invalid metadata_json.") from exc
    if not isinstance(metadata, dict):
        raise ValueError(f"{path} metadata_json must contain a JSON object.")
    return metadata


def _case_slug(path: Path, model: str, factor: float | None) -> str:
    stem = path.stem
    if model == "multiresolution" and factor is not None:
        return re.sub(rf"_multires_{re.escape(_runner_factor_token(factor))}x$", "", stem)
    return re.sub(rf"_{re.escape(model)}$", "", stem)


def _runner_factor_token(factor: float) -> str:
    """Match ``nema_mr._factor_token`` for checkpoint filenames and model keys."""
    decimal = repr(float(factor))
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


def _factor_text(factor: float) -> str:
    return np.format_float_positional(np.float64(factor), trim="-")


def _model_identity(metadata: dict, path: Path) -> tuple[str, str, float | None]:
    model_type = str(metadata.get("model", ""))
    if model_type in ("full_fov", "truncated"):
        return model_type, "Full-FOV" if model_type == "full_fov" else "Truncated FOV", None
    if model_type == "multiresolution":
        try:
            factor = float(metadata["factor"])
        except (KeyError, TypeError, ValueError) as exc:
            raise ValueError(f"{path} identifies as multiresolution but has no numeric factor.") from exc
        if not np.isfinite(factor) or factor <= 0:
            raise ValueError(f"{path} has invalid multiresolution factor {factor!r}.")
        return f"multires_{_runner_factor_token(factor)}x", f"Multires {_factor_text(factor)}x", factor
    raise ValueError(f"{path} has unsupported checkpoint model {model_type!r}.")


def load_run(root: Path) -> RunData:
    """Load one suite output directory and identify each model NPZ."""
    root = root.expanduser().resolve()
    if not root.is_dir():
        raise FileNotFoundError(f"Run directory does not exist: {root}")
    models: dict[str, ModelData] = {}
    case_names: set[str] = set()
    case_slugs: set[str] = set()
    for path in sorted(root.rglob("*.npz")):
        with np.load(path, allow_pickle=False) as saved:
            if "metadata_json" not in saved.files:
                continue
            metadata = _read_metadata(saved, path)
            if metadata.get("model") not in ("full_fov", "truncated", "multiresolution"):
                continue
            key, label, factor = _model_identity(metadata, path)
            if key in models:
                raise ValueError(
                    f"Found more than one {key} checkpoint under {root}: "
                    f"{models[key].source} and {path}. Pass a directory containing one run."
                )
            if key.startswith("multires_") and "volume_order" not in metadata:
                raise ValueError(f"{path} is missing its saved multiresolution volume_order metadata.")
            if key.startswith("multires_"):
                volume_key = str(metadata.get("volume_order", [""])[0])
            else:
                volume_key = "high_resolution"
            if volume_key not in saved.files:
                raise ValueError(f"{path} has no {volume_key!r} checkpoint array.")
            volume = np.asarray(saved[volume_key], dtype=np.float32)
            if volume.ndim != 4 or volume.shape[-1] < 1:
                raise ValueError(
                    f"{path} stores {volume_key} with shape {volume.shape}; "
                    "expected [x,y,z,iterations]."
                )

            full_slices = None
            full_iterations = None
            full_metadata = metadata.get("full_fov_slice")
            if "full_fov_slices" in saved.files and isinstance(full_metadata, dict):
                full_slices = np.asarray(saved["full_fov_slices"], dtype=np.float32)
                full_iterations = np.asarray(full_metadata.get("iterations", []), dtype=np.int64).reshape(-1)
                if full_slices.ndim != 3 or full_slices.shape[-1] != full_iterations.size:
                    raise ValueError(f"{path} has malformed full_fov_slices checkpoints.")
            case_name = str(metadata.get("case", "")).strip()
            if case_name:
                case_names.add(case_name)
            case_slugs.add(_case_slug(path, str(metadata["model"]), factor))
            models[key] = ModelData(
                key=key,
                label=label,
                factor=factor,
                volume=volume,
                full_fov_slices=full_slices,
                full_fov_iterations=full_iterations,
                full_fov_metadata=full_metadata,
                source=path,
            )

    if not models:
        raise ValueError(f"No suite reconstruction checkpoint NPZ files were found under {root}.")
    if len(case_names) > 1 or len(case_slugs) > 1:
        raise ValueError(f"Checkpoint files under {root} appear to contain multiple cases.")
    return RunData(
        root=root,
        case_name=next(iter(case_names), root.name),
        case_slug=next(iter(case_slugs), root.name),
        models=models,
    )


def _common_iterations(runs: list[RunData], model_keys: list[str]) -> np.ndarray:
    common: set[int] | None = None
    for run in runs:
        for key in model_keys:
            count = run.models[key].volume.shape[-1]
            available = set(range(1, count + 1))
            common = available if common is None else common & available
    return np.asarray(sorted(common or ()), dtype=np.int64)


def _extract_slice(volume: np.ndarray, dimension: int, index: int) -> np.ndarray:
    image = np.take(volume, index, axis=dimension)
    return image.T if dimension in (0, 1) else image


def _selected_slice(
    run: RunData, requested_dimension: int | None, requested_index: int | None
) -> tuple[int, int]:
    first_model = run.ordered_models[0]
    metadata = first_model.full_fov_metadata or {}
    dimension = int(requested_dimension or metadata.get("slice_dimension", 3))
    if dimension not in (1, 2, 3):
        raise ValueError("slice dimension must be 1, 2, or 3.")
    axis = dimension - 1
    if requested_index is not None:
        matlab_index = int(requested_index)
    elif metadata.get("slice_dimension") == dimension and metadata.get("high_resolution_slice_index"):
        matlab_index = int(metadata["high_resolution_slice_index"])
    else:
        matlab_index = (first_model.volume.shape[axis] + 1) // 2
    if matlab_index < 1:
        raise ValueError("slice index is one-based and must be positive.")
    zero_index = matlab_index - 1
    for model in run.ordered_models:
        if zero_index >= model.volume.shape[axis]:
            raise ValueError(
                f"Slice index {matlab_index} is outside {model.label}'s dimension {dimension} "
                f"(size {model.volume.shape[axis]})."
            )
    return dimension, zero_index


def _finite_limits(images: list[np.ndarray], limits: tuple[float, float] | None = None) -> tuple[float, float]:
    if limits is not None:
        low, high = map(float, limits)
        if not np.isfinite(low) or not np.isfinite(high) or low >= high:
            raise ValueError("color limits must be finite and strictly increasing.")
        return low, high
    finite = [np.asarray(image)[np.isfinite(image)] for image in images]
    finite = [values for values in finite if values.size]
    if not finite:
        return 0.0, 1.0
    values = np.concatenate(finite)
    low, high = map(float, np.percentile(values, [1.0, 99.5]))
    if low == high:
        low, high = float(np.min(values)), float(np.max(values))
    if low == high:
        low, high = low - 0.5, high + 0.5
    return low, high


def _max_abs(images: list[np.ndarray]) -> float:
    maxima = [float(np.max(np.abs(image[np.isfinite(image)])))
              for image in images if np.isfinite(image).any()]
    return max(maxima, default=0.0) or 1.0


def _save_grid_animation(
    image_frames: dict[str, list[np.ndarray]],
    model_order: list[ModelData],
    iterations: np.ndarray,
    filename: Path,
    *,
    frame_rate: float,
    figure_size: tuple[float, float],
    colormap: str,
    title: Callable[[int], str],
    color_limits: list[list[tuple[float, float]]],
    colorbars: bool = False,
    rectangle: np.ndarray | None = None,
    rectangle_line_width: float = 1.0,
) -> None:
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.animation import FuncAnimation, PillowWriter
        from matplotlib.patches import Rectangle
    except ImportError as exc:
        raise RuntimeError("Animation output requires matplotlib and Pillow.") from exc

    if frame_rate <= 0 or not np.isfinite(frame_rate):
        raise ValueError("frame rate must be a positive finite value.")
    filename.parent.mkdir(parents=True, exist_ok=True)
    count = len(model_order)
    columns = min(3, count)
    rows = math.ceil(count / columns)
    figure, axes = plt.subplots(rows, columns, figsize=figure_size, squeeze=False)
    axis_list = list(axes.flat)
    image_handles = []
    for model_index, model in enumerate(model_order):
        axis = axis_list[model_index]
        frames = image_frames[model.key]
        image = axis.imshow(
            frames[0], cmap=colormap, origin="upper", interpolation="nearest",
            vmin=color_limits[model_index][0][0], vmax=color_limits[model_index][0][1],
        )
        axis.set_title(model.label)
        axis.set_axis_off()
        image_handles.append(image)
        if colorbars:
            figure.colorbar(image, ax=axis, fraction=0.046, pad=0.04)
        if rectangle is not None:
            x, y, width, height = np.asarray(rectangle, dtype=float).reshape(4)
            # Stored rectangle coordinates use MATLAB one-based image axes.
            axis.add_patch(Rectangle(
                (x - 1.0, y - 1.0), width, height, fill=False,
                edgecolor="red", linewidth=rectangle_line_width,
            ))
    for axis in axis_list[count:]:
        axis.set_visible(False)
    title_handle = figure.suptitle(title(int(iterations[0])), fontweight="bold", fontsize=16)
    figure.tight_layout(rect=(0, 0, 1, 0.96))

    def update(frame_index: int):
        title_handle.set_text(title(int(iterations[frame_index])))
        for model_index, model in enumerate(model_order):
            image_handles[model_index].set_data(image_frames[model.key][frame_index])
            image_handles[model_index].set_clim(*color_limits[model_index][frame_index])
        return [*image_handles, title_handle]

    animation = FuncAnimation(
        figure, update, frames=len(iterations), interval=1000.0 / frame_rate,
        blit=False, repeat=True,
    )
    try:
        animation.save(filename, writer=PillowWriter(fps=frame_rate))
    finally:
        plt.close(figure)
    print(f"Saved animation: {filename}")


def _load_roi_frames(
    run: RunData, model_keys: list[str], iterations: np.ndarray, dimension: int, index: int
) -> dict[str, list[np.ndarray]]:
    result: dict[str, list[np.ndarray]] = {}
    for key in model_keys:
        model = run.models[key]
        result[key] = [
            _extract_slice(model.volume[:, :, :, int(iteration) - 1], dimension - 1, index)
            for iteration in iterations
        ]
    return result


def _load_context_frames(
    run: RunData, model_keys: list[str], iterations: np.ndarray
) -> tuple[dict[str, list[np.ndarray]], dict | None]:
    if any(run.models[key].full_fov_slices is None for key in model_keys):
        return {}, None
    metadata = run.models[model_keys[0]].full_fov_metadata
    for key in model_keys:
        model = run.models[key]
        if not _same_context_geometry(model.full_fov_metadata, metadata):
            raise ValueError("Model NPZ files use different full-FOV context slice selections.")
    frames = {}
    for key in model_keys:
        model = run.models[key]
        lookup = {int(value): index for index, value in enumerate(model.full_fov_iterations)}
        if any(int(value) not in lookup for value in iterations):
            raise ValueError(f"{model.source} is missing a requested full-FOV context iteration.")
        frames[key] = [model.full_fov_slices[:, :, lookup[int(value)]] for value in iterations]
    return frames, metadata


def _same_context_geometry(first: dict | None, second: dict | None) -> bool:
    if first is None or second is None:
        return first is second
    for key in ("slice_dimension", "high_resolution_slice_index", "full_fov_slice_index"):
        if first.get(key) != second.get(key):
            return False
    rectangle_a = np.asarray(first.get("high_resolution_rectangle", []), dtype=float)
    rectangle_b = np.asarray(second.get("high_resolution_rectangle", []), dtype=float)
    return rectangle_a.shape == rectangle_b.shape and np.array_equal(rectangle_a, rectangle_b)


def _common_context_iterations(
    runs: list[RunData], model_keys: list[str], candidates: np.ndarray
) -> np.ndarray:
    common = set(int(value) for value in candidates)
    for run in runs:
        for key in model_keys:
            saved_iterations = run.models[key].full_fov_iterations
            if saved_iterations is None:
                return np.empty(0, dtype=np.int64)
            common.intersection_update(int(value) for value in saved_iterations)
    return np.asarray(sorted(common), dtype=np.int64)


def animate_run(args: argparse.Namespace) -> None:
    run = load_run(Path(args.input_dir))
    models = run.ordered_models
    keys = [model.key for model in models]
    iterations = _common_iterations([run], keys)
    if args.iterations:
        requested = np.asarray(args.iterations, dtype=np.int64)
        if np.any(requested < 1):
            raise ValueError("iteration numbers are one-based and must be positive.")
        iterations = iterations[np.isin(iterations, requested)]
    if iterations.size == 0:
        raise ValueError("No common saved checkpoint iterations were selected.")
    dimension, index = _selected_slice(run, args.slice_dimension, args.slice_index)
    roi_frames = _load_roi_frames(run, keys, iterations, dimension, index)
    roi_clim = _finite_limits([image for key in keys for image in roi_frames[key]], args.clim)
    output_dir = Path(args.output_dir).expanduser().resolve() if args.output_dir else run.root
    prefix = args.file_prefix or run.case_slug
    _save_grid_animation(
        roi_frames, models, iterations, output_dir / f"{prefix}_highres_iteration_animation.gif",
        frame_rate=args.frame_rate, figure_size=(args.figure_width / args.dpi, args.figure_height / args.dpi),
        colormap=args.colormap, title=lambda i: f"High-resolution volume, current iteration {i}",
        color_limits=[[roi_clim] * len(iterations) for _ in models],
        rectangle_line_width=args.rectangle_line_width,
    )

    context_iterations = _common_context_iterations([run], keys, iterations)
    if context_iterations.size == 0:
        print("Full-FOV animation skipped: checkpoint NPZs do not all include full_fov_slices.", file=sys.stderr)
        return
    context_frames, context_metadata = _load_context_frames(run, keys, context_iterations)
    if int(context_metadata.get("slice_dimension", -1)) != dimension \
            or int(context_metadata.get("high_resolution_slice_index", -1)) != index + 1:
        print(
            "Full-FOV animation skipped: saved context slice does not match the selected ROI slice. "
            "Choose the saved slice or rerun reconstruction with the requested context slice.",
            file=sys.stderr,
        )
        return
    context_clim = _finite_limits([image for key in keys for image in context_frames[key]], args.clim)
    rectangle = np.asarray(context_metadata.get("high_resolution_rectangle", []), dtype=float)
    if rectangle.size != 4:
        rectangle = None
    _save_grid_animation(
        context_frames, models, context_iterations, output_dir / f"{prefix}_full_fov_iteration_animation.gif",
        frame_rate=args.frame_rate, figure_size=(args.figure_width / args.dpi, args.figure_height / args.dpi),
        colormap=args.colormap, title=lambda i: f"Full FOV, current iteration {i}",
        color_limits=[[context_clim] * len(context_iterations) for _ in models],
        rectangle=rectangle, rectangle_line_width=args.rectangle_line_width,
    )


def _paired_runs(args: argparse.Namespace) -> tuple[RunData, RunData, list[str], list[ModelData]]:
    run_a = load_run(Path(args.input_dir_a))
    run_b = load_run(Path(args.input_dir_b))
    if run_a.case_slug != run_b.case_slug:
        raise ValueError(f"Run cases differ: {run_a.case_slug!r} and {run_b.case_slug!r}.")
    if set(run_a.models) != set(run_b.models):
        raise ValueError("The two runs do not contain the same full-FOV, multiresolution, and truncated methods.")
    keys = [model.key for model in run_a.ordered_models]
    for key in keys:
        volume_a = run_a.models[key].volume
        volume_b = run_b.models[key].volume
        if volume_a.shape[:3] != volume_b.shape[:3]:
            raise ValueError(f"The reconstructed ROI volumes have different shapes for {key}.")
    return run_a, run_b, keys, run_a.ordered_models


def _difference_limits(
    frames: dict[str, list[np.ndarray]], keys: list[str], iterations: np.ndarray,
    independent: bool, changing: bool,
) -> list[list[tuple[float, float]]]:
    maxima = np.asarray([
        [_max_abs([frames[key][frame_index]]) for frame_index in range(len(iterations))]
        for key in keys
    ])
    if independent and not changing:
        magnitudes = np.repeat(np.max(maxima, axis=1)[:, None], len(iterations), axis=1)
    elif not independent and changing:
        magnitudes = np.repeat(np.max(maxima, axis=0)[None, :], len(keys), axis=0)
    elif not independent and not changing:
        magnitudes = np.full_like(maxima, np.max(maxima))
    else:
        magnitudes = maxima
    magnitudes[~np.isfinite(magnitudes) | (magnitudes <= 0)] = 1.0
    return [[(-float(value), float(value)) for value in row] for row in magnitudes]


def animate_difference(args: argparse.Namespace) -> None:
    run_a, run_b, keys, models = _paired_runs(args)
    iterations = _common_iterations([run_a, run_b], keys)
    if args.iterations:
        requested = np.asarray(args.iterations, dtype=np.int64)
        if np.any(requested < 1):
            raise ValueError("iteration numbers are one-based and must be positive.")
        iterations = iterations[np.isin(iterations, requested)]
    if iterations.size == 0:
        raise ValueError("No common saved checkpoint iterations were found.")
    dimension, index = _selected_slice(run_a, args.slice_dimension, args.slice_index)
    _selected_slice(run_b, dimension, index + 1)
    frames_a = _load_roi_frames(run_a, keys, iterations, dimension, index)
    frames_b = _load_roi_frames(run_b, keys, iterations, dimension, index)
    roi_difference = {
        key: [a - b for a, b in zip(frames_a[key], frames_b[key])] for key in keys
    }
    roi_limits = _difference_limits(
        roi_difference, keys, iterations,
        args.independent_slice_color_scales, args.change_color_scales_by_iteration,
    )
    output_dir = Path(args.output_dir).expanduser().resolve() if args.output_dir else run_a.root
    prefix = args.file_prefix
    _save_grid_animation(
        roi_difference, models, iterations, output_dir / f"{prefix}_roi.gif",
        frame_rate=args.frame_rate, figure_size=(args.figure_width / args.dpi, args.figure_height / args.dpi),
        colormap=args.colormap, title=lambda i: f"{args.roi_title}, iteration {i}",
        color_limits=roi_limits, colorbars=args.show_colorbars,
    )

    context_iterations = _common_context_iterations([run_a, run_b], keys, iterations)
    if context_iterations.size == 0:
        raise ValueError("Both run directories must contain full_fov_slices checkpoints for every method.")
    context_a, metadata_a = _load_context_frames(run_a, keys, context_iterations)
    context_b, metadata_b = _load_context_frames(run_b, keys, context_iterations)
    if not _same_context_geometry(metadata_a, metadata_b):
        raise ValueError("The two runs use different full-FOV context slice selections.")
    if int(metadata_a.get("slice_dimension", -1)) != dimension \
            or int(metadata_a.get("high_resolution_slice_index", -1)) != index + 1:
        raise ValueError("Saved full-FOV slices do not correspond to the selected ROI slice.")
    for key in keys:
        if any(a.shape != b.shape for a, b in zip(context_a[key], context_b[key])):
            raise ValueError(f"The saved full-FOV slices have different shapes for {key}.")
    context_difference = {
        key: [a - b for a, b in zip(context_a[key], context_b[key])] for key in keys
    }
    full_limits = _difference_limits(
        context_difference, keys, context_iterations,
        args.independent_slice_color_scales, args.change_color_scales_by_iteration,
    )
    _save_grid_animation(
        context_difference, models, context_iterations, output_dir / f"{prefix}_full_fov.gif",
        frame_rate=args.frame_rate, figure_size=(args.figure_width / args.dpi, args.figure_height / args.dpi),
        colormap=args.colormap, title=lambda i: f"{args.full_fov_title}, iteration {i}",
        color_limits=full_limits, colorbars=args.show_colorbars,
    )
    print("Difference convention: reconstruction set A minus reconstruction set B.")


def _add_animation_options(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--output-dir", help="output directory (default: run A's directory).")
    parser.add_argument("--frame-rate", type=float, default=1.0, help="GIF frames per second (default: 1).")
    parser.add_argument("--figure-width", type=int, default=1500, help="figure width in pixels (default: 1500).")
    parser.add_argument("--figure-height", type=int, default=900, help="figure height in pixels (default: 900).")
    parser.add_argument("--dpi", type=int, default=100, help="figure DPI (default: 100).")
    parser.add_argument("--slice-dimension", type=int, choices=(1, 2, 3), help="ROI slice axis (default: saved context axis, else 3).")
    parser.add_argument("--slice-index", type=int, help="one-based ROI slice index (default: saved context slice, else center).")
    parser.add_argument("--iterations", type=int, nargs="+", help="one-based iterations to include (default: all common).")
    parser.add_argument("--clim", type=float, nargs=2, metavar=("MIN", "MAX"), help="fixed grayscale/color limits for reconstruction animations.")
    parser.add_argument("--colormap", default="gray", help="Matplotlib colormap (default: gray).")
    parser.add_argument("--file-prefix", help="output filename prefix.")
    parser.add_argument("--rectangle-line-width", type=float, default=1.0)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)

    animate = subparsers.add_parser("animate", help="animate checkpoint volumes from one run directory.")
    animate.add_argument("--input-dir", required=True, help="suite output root containing model NPZ files.")
    _add_animation_options(animate)
    animate.set_defaults(function=animate_run)

    difference = subparsers.add_parser("difference", help="animate A-minus-B checkpoint differences.")
    difference.add_argument("--input-dir-a", required=True, help="suite output root for reconstruction set A.")
    difference.add_argument("--input-dir-b", required=True, help="suite output root for reconstruction set B.")
    _add_animation_options(difference)
    difference.set_defaults(function=animate_difference)
    difference.set_defaults(frame_rate=3.0, colormap="turbo", file_prefix="reconstruction_difference")
    difference.add_argument("--roi-title", default="High-resolution ROI difference")
    difference.add_argument("--full-fov-title", default="Full-FOV difference")
    difference.add_argument("--show-colorbars", action=argparse.BooleanOptionalAction, default=True)
    difference.add_argument(
        "--independent-slice-color-scales", action=argparse.BooleanOptionalAction, default=True,
        help="scale each method separately (default: true).",
    )
    difference.add_argument(
        "--change-color-scales-by-iteration", action="store_true",
        help="recompute color limits at each iteration (default: fixed across frames).",
    )
    return parser


def main() -> int:
    parser = build_parser()
    args = parser.parse_args()
    if args.figure_width <= 0 or args.figure_height <= 0 or args.dpi <= 0:
        parser.error("figure dimensions and DPI must be positive.")
    try:
        args.function(args)
    except (FileNotFoundError, RuntimeError, ValueError) as exc:
        parser.error(str(exc))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
