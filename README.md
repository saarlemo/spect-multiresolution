# Multiresolution comparison

This MATLAB suite compares full-volume, truncated-volume and multiresolution SPECT reconstructions for the NEMA and XCAT phantoms.

## Reproduce the comparison

Install MATLAB and the OMEGA toolbox. Place the OMEGA checkout, this suite, and the two downloaded MAT files in this layout:

```text
OMEGA/
multiresolution_comparison/
data/
    multiresolution_NEMA.mat
    multiresolution_XCAT.mat
```

Add this comparison script suite into MATLAB environment and run `run_reconstructions.m` file.

The launcher runs both cases. To run a single reconstruction, call its corresponding function in `reconstructions/` after calling `setup_multiresolution_comparison`. Each case calibrates against its ground truth and saves eight reconstruction checkpoints for each of the six models. The launcher exports metric CSVs and PDFs and iteration-4 slice PDFs alongside the reconstructions. The default output folders are `MultiResResults_NEMA_256fov_8i12s_normalized` and `MultiResResults_XCAT_256fov_8i12s`, beside this suite. To plot saved runs again, call `plot_metrics(runFiles)` or `plot_reconstruction_slices(runFiles, iteration)` after calling `setup_multiresolution_comparison`.

The default projector is the orthogonal distance ray tracer. For a faster run with a Siddon ray tracer and one ray per detector bin, set `OMEGA_MULTIRES_PROJECTOR_TYPE` to `1` before calling `run_reconstructions`. Set `OMEGA_NEMA_RESULTS_DIR` and `OMEGA_XCAT_RESULTS_DIR` to separate paths when keeping results for both projector types.

Use `OMEGA_REPO_ROOT` to point to a different OMEGA checkout, `OMEGA_MULTIRES_DATA_DIR` to point to a different data folder, and `OMEGA_NEMA_MAT_FILE` or `OMEGA_XCAT_MAT_FILE` to override individual files. Output paths can be overridden with `OMEGA_NEMA_RESULTS_DIR` and `OMEGA_XCAT_RESULTS_DIR`. The packages already include the native OMEGA inputs and ground-truth masks.

## Raw acquisition inputs

To use raw data, set `VERITON_PROJECT_ROOT` to the VeritonCT checkout. Set `OMEGA_NEMA_SPECT_DIR` and `OMEGA_NEMA_CT_DIR` for NEMA, or set `OMEGA_TOMODATA_ROOT` to use the default NEMA directory layout. Set `OMEGA_XCAT_SPECT_DIR` and `OMEGA_XCAT_CT_DIR` for XCAT, or set `OMEGA_XCAT_DATA_DIR` when both use the same directory. Ground-truth paths can be overridden with `OMEGA_NEMA_GROUND_TRUTH_FILE` and `OMEGA_XCAT_GROUND_TRUTH_FILE`.

The ground-truth MAT file must contain `ground_truth` in kBq/mL. NEMA also requires `CNR_mask` with labels 1 for hot spheres, 2 for phantom background, 3 for cold spheres, 4 for other phantom voxels and 0 outside. Regenerate old NEMA masks with `data_prep/NEMA_segmented_to_CNRmask.m`.

For raw XCAT input, set `OMEGA_XCAT_CNR_MASK_FILE` to a separate labeled mask. Its labels are 1 for LV wall, 2 for other tissue excluding myocardium and LV cavity, 3 for LV cavity, 4 for other myocardium, and 0 outside. `data_prep/create_xcat_lv_mask.m` creates this mask from matching baseline and uniquely labeled XCAT generations and validates their myocardium against the activity reference. XCAT ground-truth preparation requires `OMEGA_XCAT_GROUND_TRUTH_BIN` and a validated `OMEGA_XCAT_ACTIVITY_SCALE_KBQ_PER_ML`.

Metrics are volumetric MS-SSIM over phantom voxels, hot- and cold-sphere CNR against phantom background for NEMA, or wall-to-cavity CNR for XCAT, computed as the absolute difference between mean LV wall and cavity activity divided by the cavity standard deviation, and Poisson log-likelihood. Likelihood is omitted for the truncated model. Runs combined in a plot must use the same case, reference, ROI and mask.

NEMA segmentation needs the MATLAB model and toolbox dependencies for `imsegsam`.
