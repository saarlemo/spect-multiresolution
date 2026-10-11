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

For template creation, edit the selected example to set `cfg.saveAttenuationMap = true` and `cfg.stopAfterSavingAttenuationMap = true`, then run it. This writes the scanner-grid attenuation template into that experiment's output directory. Edit or segment the template, add the activity reference and labeled ROI mask, then set both flags back to `false` and run the reconstruction. The examples use label 1 for signal, label 2 for background, and label 0 for ignored voxels. Signal CV is computed from the reconstructed signal ROI as sample standard deviation divided by the absolute mean; it is a dimensionless ratio and is undefined when the mean is zero.

The NEMA data-preparation scripts use the same `MultiResResults_NEMA_256fov_8i12s_normalized/NEMA_attenuation_map.mat` file as the NEMA example. XCAT ground-truth preparation writes to the XCAT example's output folder. Its physical activity scale must be supplied through `OMEGA_XCAT_ACTIVITY_SCALE_KBQ_PER_ML`; the script does not assume a conversion. The archived v8 study contains projections, scan geometry, and the μ-map, but not its XCAT source volume; ground-truth files and source-volume settings remain separate and are not rewritten when selecting v8 projections.

## Outputs

Each example writes a results MAT file, a high-resolution checkpoint MAT file, metric and active-unknown CSV files, timing CSV files, and timing logs. Calling `mr_compare_plot_results` exports the metric, timing, and slice PDFs. Checkpoint files are saved because post-run metric recomputation and reconstruction animations depend on them.

Existing result and iteration MAT files are outputs from earlier runs, not measurement inputs. They are not changed by setup. Re-run the NEMA/XCAT example on a supported reconstruction device to refresh them with image-domain attenuation, the current detector factors, and the experimental type 2 PSF. Ground-truth attenuation-map MAT files remain unchanged.

The reconstruction workflow also requires the OMEGA MATLAB reconstruction code and compiled projector support. Reference metrics require MATLAB's `multissim3`; slice-wise MS-SSIM requires `multissim`. NEMA segmentation additionally calls `imsegsam` and needs its MATLAB model/toolbox dependencies.

To run the tests, add this folder to the MATLAB path and use `runtests(fullfile(suiteDir, "tests"))`, where `suiteDir` is this folder's absolute path.
