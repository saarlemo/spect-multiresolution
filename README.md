# A multi-resolution image grid model

This MATLAB script suite accompanies the publication [1], which introduces a multi-resolution  grid representation for single photon emission computed tomography (SPECT). The multi-resolution reconstructions are compared to conventional uniform grid reconstructions.

## Reproduce the comparison

Get data from [https://zenodo.org/records/24709532](https://zenodo.org/records/24709532).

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

## Idea

Medical image reconstruction is slow. Conventionally, in medical imaging, the image grid is composed of cuboidal elements of regular size in a uniform arrangement. This representation is easy to interpret and manage technically. However in certain applications, such as cardiac SPECT imaging, high accuracy is not required in the entirety of the volume. On the other hand discarding any volume outside the region of interest (ROI) would lead to truncation artifacts around the image borders.

As such a non-uniform grid discretization is introduced. The ROI is discretized as before, but the voxels elsewhere are enlarged onto another grid. In the reconstruction problem this results in fewer voxels, hence faster reconstructions.

## References

[1] TODO: add