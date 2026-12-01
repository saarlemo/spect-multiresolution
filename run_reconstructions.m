setup_multiresolution_comparison();

nemaFiles = [
    run_nema_full()
    run_nema_1x()
    run_nema_2x()
    run_nema_4x()
    run_nema_8x()
    run_nema_truncated()
];
[nemaMetrics, nemaPlots] = plot_metrics(nemaFiles);
nemaSlices = plot_reconstruction_slices(nemaFiles, 4);

xcatFiles = [
    run_xcat_full()
    run_xcat_1x()
    run_xcat_2x()
    run_xcat_4x()
    run_xcat_8x()
    run_xcat_truncated()
];
[xcatMetrics, xcatPlots] = plot_metrics(xcatFiles);
xcatSlices = plot_reconstruction_slices(xcatFiles, 4);
