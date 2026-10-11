# Multiresolution comparison suite

This MATLAB suite compares full-FOV high-resolution, truncated-FOV, and multiresolution Veriton SPECT reconstructions. The public entry points remain in this folder; implementation helpers, examples, data-preparation scripts, and visualizations are grouped in their own folders.

## Layout

- `run_multiresolution_comparison.m` runs the comparison.
- `mr_compare_config.m` returns the base configuration.
- `mr_compare_plot_results.m` exports plots from a results struct or MAT file.
- `mr_compare_recompute_metrics.m` recomputes metrics from saved checkpoints.
- `examples/` contains the NEMA and XCAT run scripts.
- `data_prep/` contains attenuation-map, ground-truth, and segmentation workflows.
- `visualization/` contains reconstruction animations and the multiresolution diagram.
- `helpers/` contains internal comparison functions.
- `tests/` contains MATLAB function-based tests.

Run `setup_multiresolution_comparison` once after adding this folder to the MATLAB path. The public run, plot, recompute, example, and data-preparation entry points call setup themselves as well. The setup adds the sibling `VeritonCT` project and its `veriton/` and `gate/` helper folders; the NEMA/XCAT factories use its current `loadVeritonData` implementation and bundled PSF MAT.

## Input data

The option factories accept `"fpath"` and `"fpathCT"` name-value overrides. They also support environment variables so local dataset paths do not need to be edited into source files:

- NEMA: `OMEGA_NEMA_SPECT_DIR` and `OMEGA_NEMA_CT_DIR`.
- XCAT: `OMEGA_XCAT_SPECT_DIR` and `OMEGA_XCAT_CT_DIR`; if both use the same folder, `OMEGA_XCAT_DATA_DIR` is a shortcut.
- Alternatively, set `OMEGA_TOMODATA_ROOT` for the default NEMA subfolder layout.
- XCAT ground-truth preparation: `OMEGA_XCAT_GROUND_TRUTH_BIN` and `OMEGA_XCAT_ACTIVITY_SCALE_KBQ_PER_ML`.

For this checkout, when no XCAT path variables are set, the XCAT example uses the sibling `../lumi_gate_sim/xcat_210MBq_v8` archive if it exists. Set `OMEGA_XCAT_DATA_DIR` or the separate XCAT SPECT/CT directory variables to override it. The v8 archive is loaded directly by the VeritonCT GATE loader; the suite does not copy its large ROOT files into this repository. Its saved MHA channels include a photopeak window and a lower scatter window, so the XCAT options use those exact bounds and leave the upper scatter window empty.

The v8 simulation's Slurm script points to the real Veriton motion/calibration inputs in `/scratch/project_462001307/simulations/data/xCAT/xCAT_v5` on LUMI. The suite uses the `Super_ellipsoid_*` geometry from that folder's `info_Ver2.0.csv`: vendor center `(0.78, -25.23)` mm, radii `(221.62, 158.9)` mm, power `2`. The options map vendor x=right/y=up to OMEGA x=up/y=right, giving center `(-25.23, 0.78, 0)` mm and transverse radii `(158.9, 221.62)` mm. The Slurm array maps 120 jobs onto four gantry groups and 60 measured swivel positions per group, simulating each adjacent swivel pair from `Motor File.csv`; `BlockLocations.csv` and `SystemCalibrations.csv` supply the per-head position and scanner calibration used to orient the detectors.

The examples load projection measurements and CT/MetaImage attenuation from the configured raw data with the current VeritonCT loader. Detector sensitivity factors are read from the acquisition's sensitivity CSV where the data source supplies them. The loader also supplies its bundled experimental PSF calibration to projector type 2; the suite does not package a separate copy of those calibration/data files.

To run only the multiresolution factors, set `cfg.multiResolutionOnly = true` and select `cfg.multiResolutionVoxelFactors` (for example, `[2 4 8]`) before calling `run_multiresolution_comparison`. This still loads the Veriton data and performs ground-truth projector calibration, while skipping full-FOV and truncated-FOV reconstructions. Use a fresh `cfg.outputDir` and a distinct `cfg.experimentName` so the result MAT file, checkpoint MAT file, CSVs, and timing logs are kept separate from earlier runs.

## Python runner

`python/nema_mr.py` provides a Python counterpart for NEMA's full-FOV, truncated-FOV, and multiresolution models. It reuses OMEGA Python's OSEM support, loads the VeritonCT Python data loader and bundled type-2 PSF, builds the suite's scanner-ellipse backprojection mask, and calibrates the full-FOV projection gain from `ground_truth`. The selected OMEGA Python build must support shifted EFOVs (`eFOVShift_Nx`); older builds fail with a clear compatibility error. `python/reference.py` reads MATLAB v7 and v7.3 MAT files, supports source-grid metadata, resamples the activity reference onto the scanner grid, and samples the ROI using MATLAB's physical voxel-center convention. It also places the labeled `CNR_mask` on the same ROI. Run `calibrate` once, then run `reconstruct` for each desired positive numeric voxel factor and `reconstruct-baseline` for the conventional models. The LUMI launchers use factors 1/2/4/8 by default. The compressed factor NPZ stores all multiresolution slabs (three, five, or seven depending on OMEGA's resolved geometry) and every requested iteration checkpoint; baseline files store their high-resolution ROI checkpoints.

By default, each checkpoint computes RMSE, NRMSE, MAE, PSNR, correlation, CNR, signal CV, volumetric MS-SSIM, and per-slice MS-SSIM on the high-resolution ROI, plus the full-data Poisson log-likelihood. Use `--image-metrics` on `reconstruct`, `reconstruct-baseline`, or `recompute-metrics` to select reference metrics (for example, `--image-metrics rmse nrmse psnr`); `--skip-image-metrics` disables them during reconstruction. MS-SSIM follows MathWorks' defaults for scale count, weights, local Gaussian statistics, and single-precision dynamic range. Its pyramid uses the MATLAB 2-sample box filter, replicated boundaries, and stride-2 sampling. On seeded even- and odd-sized fixtures, volumetric scores differed from MATLAB R2026a by at most 5e-6, and per-slice scores by at most 9e-6. These fixtures test metric parity, not reconstruction equivalence. The slice metric dimension defaults to 3 and can be set with `--slice-metric-dimension`. Optional update metrics compare each checkpoint with the previous iteration (the initial image uses MATLAB's constant `x0` value, or 1 by default). The likelihood is recomputed from each single checkpoint image: each subset is forward-projected from that same image, then scored over finite measurement bins selected by `maskFP`, with additive corrections included. The constant Poisson factorial term is omitted. OMEGA's verbose iteration log is saved per model and parsed into MATLAB-style iteration and reconstruction timing CSVs. Each model also writes active-unknown counts from the finalized OMEGA dimensions and backprojection mask. The Slurm script combines metrics, timing, and active-unknown tables at the run root.

The Python path covers NEMA's full-FOV and truncated-FOV methods, multiresolution factors, projection calibration, reference and update metrics, measurement likelihood, active-unknown tables, timing tables, metric recomputation, and PDF plots from saved outputs. `summarize` discovers the available workers, including multiresolution-only runs, then writes `<case>_python_iteration_volumes.mat` with MATLAB's top-level `iterationVolumes` checkpoint structure and `<case>_python_results.mat` with a companion `results` struct. When image metrics were enabled during reconstruction, the results MAT also carries the reference and CNR masks needed by MATLAB's `mr_compare_recompute_metrics`; MATLAB can recompute its native `multissim3` and `multissim` values from the saved checkpoints. The truncated baseline crops the attenuation map to the ROI using physical voxel centers. Python plots metric and timing curves, slice-wise MS-SSIM distributions, optional update-metric curves, ROI checkpoint slices with the saved ground-truth reference when available, and full-FOV context views with the ROI boundary. Context views are assembled from the saved multiresolution slabs using their physical origins and spacings. If a source MAT contains `L3D` labels but lacks the final reference variables, `python/prepare_nema_ground_truth.py` can map those existing labels into MATLAB-compatible `ground_truth` and `CNR_mask` arrays for classic MAT and v7.3 files. `python/animate_reconstructions.py animate` writes GIFs from saved reconstruction NPZs, and its `difference` command animates run A minus run B. Both commands accept partial model sets, including multiresolution-only runs, and include full-FOV context GIFs when compatible context slices were saved.

The same runner supports the XCAT geometry with `--case xcat`. Prepare its activity reference with `python/prepare_xcat_ground_truth.py`; the physical scale must be supplied explicitly and validated for the source binary:

```bash
export OMEGA_PYTHON_ROOT=/path/to/OMEGA/source/Python
export VERITON_PROJECT_ROOT=/path/to/VeritonCT
# Replace this placeholder with the validated numeric conversion factor.
export XCAT_ACTIVITY_SCALE_KBQ_PER_ML="REPLACE_WITH_VALIDATED_NUMBER"
python3 python/prepare_xcat_ground_truth.py \
  --input /path/to/xcat_activity.bin \
  --output /path/to/results/XCAT_attenuation_map.mat \
  --scale-kbq-per-ml "${XCAT_ACTIVITY_SCALE_KBQ_PER_ML}"
export OMEGA_XCAT_SPECT_DIR=/path/to/xcat/spect
export OMEGA_XCAT_CT_DIR=/path/to/xcat/ct
export OMEGA_XCAT_GROUND_TRUTH_FILE=/path/to/results/XCAT_attenuation_map.mat
python3 python/nema_mr.py calibrate --case xcat --output /path/to/results/xcat_calibration.json
python3 python/nema_mr.py reconstruct-baseline --case xcat --method full_fov --calibration-file /path/to/results/xcat_calibration.json --output-dir /path/to/results
python3 python/nema_mr.py reconstruct-baseline --case xcat --method truncated --calibration-file /path/to/results/xcat_calibration.json --output-dir /path/to/results
python3 python/nema_mr.py reconstruct --case xcat --factor 1 --calibration-file /path/to/results/xcat_calibration.json --output-dir /path/to/results
```

Repeat the XCAT reconstruction with factors 2, 4, and 8. The XCAT case keeps the suite's fixed scanner ellipse, disables detector normalization and `maskFP`, and uses its configured photopeak and lower scatter windows. XCAT's own LUMI launcher uses the same six-worker layout as NEMA. The archived GATE MHA input is supported by the Veriton loader; ROOT-only GATE input also requires Veriton's `gate_root_projection_reader` utility.

For a local run, point the script at the OMEGA Python source and VeritonCT checkout, then set either `OMEGA_TOMODATA_ROOT` or the explicit NEMA SPECT/CT and ground-truth paths. The root layout follows the MATLAB example. A local full comparison run looks like this:

```bash
export OMEGA_PYTHON_ROOT=/path/to/OMEGA/source/Python
export VERITON_PROJECT_ROOT=/path/to/VeritonCT
export OMEGA_TOMODATA_ROOT=/path/to/tomodata
python3 python/nema_mr.py calibrate --output /path/to/results/projection_calibration.json
python3 python/nema_mr.py reconstruct-baseline --method full_fov --calibration-file /path/to/results/projection_calibration.json --output-dir /path/to/results
python3 python/nema_mr.py reconstruct-baseline --method truncated --calibration-file /path/to/results/projection_calibration.json --output-dir /path/to/results
python3 python/nema_mr.py reconstruct --factor 2 --calibration-file /path/to/results/projection_calibration.json --output-dir /path/to/results
# Optional: add one or more MATLAB-compatible update metrics to each model.
python3 python/nema_mr.py reconstruct --factor 2 --calibration-file /path/to/results/projection_calibration.json --output-dir /path/to/results --update-metrics update_norm relative_update_norm
python3 python/nema_mr.py recompute-metrics --input /path/to/results/factor_2x/nema_multires_2x.npz
```

Repeat the reconstruction command with the desired factors to complete your multiresolution set; 1, 4, and 8 complete the default 1/2/4/8 set shown here. Use `--image-metrics` to limit reference metrics for a worker; `recompute-metrics` accepts the same option and refreshes selected reference metrics and saved likelihood rows from the NPZ without loading projection data or initializing a GPU. Add `--update-metrics` followed by selected metric names to recompute update metrics too. After all workers finish, run `python3 python/nema_mr.py summarize --output-dir /path/to/results` to merge CSVs and write both MATLAB MAT files. In MATLAB, call `mr_compare_recompute_metrics("/path/to/results/nema_python_results.mat")` to recompute its metrics, including MATLAB SSIM, from the exported checkpoints. Run `python3 python/nema_mr.py plot-results --input-dir /path/to/results` to create metric, timing, iteration-4 ROI slice, and full-FOV context PDFs. Add `--case xcat` for XCAT, or `--iteration 4 --slice-dimension 3 --slice-index 12` to select a one-based iteration and a zero-based ROI slice index. `plot-results` also accepts `--slice-clim LOW HIGH`, `--independent-slice-color-scales`, `--colormap`, `--titles` (titles are off by default), `--no-timing-plot`, `--slice-figure-size WIDTH HEIGHT`, and `--metric-timing-figure-size WIDTH HEIGHT`; sizes are in inches, and `plot_metadata.json` records the applied choices. Reconstruction workers also accept `--context-slice-dimension` and optional zero-based `--context-slice-index`; use the same context selection for all models whose context views you want to compare. For LUMI, `python/run_nema_mr_lumi.slurm` performs calibration on one GCD, then runs full-FOV, truncated-FOV, and factors 1x/2x/4x/8x concurrently, with one Slurm task and visible GCD per model. It merges metric, timing, and active-unknown tables after the workers finish. Set `OMEGA_REPO_ROOT`, `VERITON_PROJECT_ROOT`, `OMEGA_CONTAINER`, `OMEGA_PYTHON_RESULTS_DIR`, the NEMA data paths, and the project account when submitting. Its `standard-g` allocation uses six of the node's eight GCDs for these six models.

Create NEMA's activity reference and CNR mask from an existing `L3D` MAT variable with:

```bash
python3 python/prepare_nema_ground_truth.py \
  --input /path/to/NEMA_attenuation_map.mat \
  --output /path/to/results/NEMA_attenuation_map_prepared.mat
```

For animations, run `python3 python/animate_reconstructions.py animate --input-dir /path/to/results`. Compare two compatible runs with `python3 python/animate_reconstructions.py difference --input-dir-a /path/to/run_a --input-dir-b /path/to/run_b`. The animation command needs Matplotlib and Pillow.

For Python template creation, run `python3 python/nema_mr.py prepare-attenuation-template --output /path/to/results/attenuation_template.mat` with the OMEGA and Veriton paths and the SPECT/CT input paths configured. This command does not require an activity ground-truth MAT file. It saves `alignedCtMuMap`, scanner-grid metadata, and the map's `1/mm` units. Edit the template into activity values, add a labeled ROI mask, and provide the resulting file as `--ground-truth` for calibration and reconstruction. The MATLAB workflow can still create its template by setting `cfg.saveAttenuationMap = true` and `cfg.stopAfterSavingAttenuationMap = true` in an example. Both workflows use label 1 for signal, label 2 for background, and label 0 for ignored voxels. Signal CV is computed from the reconstructed signal ROI as sample standard deviation divided by the absolute mean; it is a dimensionless ratio and is undefined when the mean is zero.

The NEMA data-preparation scripts use the same `MultiResResults_NEMA_256fov_8i12s_normalized/NEMA_attenuation_map.mat` file as the NEMA example. XCAT ground-truth preparation writes to the XCAT example's output folder. Its physical activity scale must be supplied through `OMEGA_XCAT_ACTIVITY_SCALE_KBQ_PER_ML`; the script does not assume a conversion. The archived v8 study contains projections, scan geometry, and the μ-map, but not its XCAT source volume; ground-truth files and source-volume settings remain separate and are not rewritten when selecting v8 projections.

## Outputs

Each example writes a results MAT file, a high-resolution checkpoint MAT file, metric and active-unknown CSV files, timing CSV files, and timing logs. Calling `mr_compare_plot_results` exports the metric, timing, and slice PDFs. Checkpoint files are saved because post-run metric recomputation and reconstruction animations depend on them.

Existing result and iteration MAT files are outputs from earlier runs, not measurement inputs. They are not changed by setup. Re-run the NEMA/XCAT example on a supported reconstruction device to refresh them with image-domain attenuation, the current detector factors, and the experimental type 2 PSF. Ground-truth attenuation-map MAT files remain unchanged.

The MATLAB workflow also requires OMEGA MATLAB reconstruction code and compiled projector support. MATLAB reference metrics require `multissim3`; slice-wise MS-SSIM requires `multissim`. NEMA segmentation additionally calls `imsegsam` and needs its MATLAB model/toolbox dependencies. Python reconstruction requires OMEGA's Python package, SciPy, a supported device backend, and VeritonCT's Python loader. Matplotlib is needed for PDF plots and animations; Pillow is needed to write GIFs. On seeded even- and odd-sized fixtures, Python volumetric MS-SSIM differed from MATLAB R2026a by at most 5e-6 and per-slice MS-SSIM by at most 9e-6. On exact same-input first-iteration NEMA outputs at factors 1/2/4/8, scalar metrics, CNR, and signal CV differed by at most 1.6e-13; volumetric MS-SSIM differed by at most 2.1e-5 and per-slice MS-SSIM by at most 1.85e-4.

To run the tests, add this folder to the MATLAB path and use `runtests(fullfile(suiteDir, "tests"))`, where `suiteDir` is this folder's absolute path.
