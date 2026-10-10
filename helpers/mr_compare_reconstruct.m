function [pz, recPar, opt, timing, fp] = mr_compare_reconstruct(options, caseName, cfg)
%MR_COMPARE_RECONSTRUCT Run the appropriate OMEGA reconstruction entry point.

if nargin < 2 || isempty(caseName)
    caseName = "reconstruction";
end
if nargin < 3 || isempty(cfg)
    cfg = struct();
end

timing = initialize_timing(caseName, options);
logIterationTiming = isfield(cfg, "logIterationTiming") && cfg.logIterationTiming;
if logIterationTiming
    timingLogVerbose = 2;
    if isfield(cfg, "timingLogVerbose") && ~isempty(cfg.timingLogVerbose)
        timingLogVerbose = max(2, double(cfg.timingLogVerbose));
    end
    currentVerbose = 0;
    if isfield(options, "verbose") && ~isempty(options.verbose)
        currentVerbose = double(options.verbose(1));
    end
    options.verbose = max(currentVerbose, timingLogVerbose);
end
if isfield(options, "verbose") && ~isempty(options.verbose)
    timing.verbose = double(options.verbose(1));
end

if logIterationTiming
    [logFile, keepRawLog] = timing_log_file(caseName, cfg);
    if isfile(logFile)
        delete(logFile);
    end

    tStart = tic;
    try
        diary(logFile);
        [pz, recPar, opt, fp] = local_reconstruct(options);
        opt = attach_input_metadata(opt, options);
        timing.wallClockSeconds = toc(tStart);
        diary("off");
    catch ME
        timing.wallClockSeconds = toc(tStart);
        diary("off");
        if isfile(logFile)
            rawLog = fileread(logFile);
            timing.iterationTiming = mr_compare_parse_iteration_timing(rawLog, caseName, log_file_result(logFile, keepRawLog));
        end
        if ~keepRawLog && isfile(logFile)
            delete(logFile);
        end
        rethrow(ME)
    end

    rawLog = "";
    if isfile(logFile)
        rawLog = fileread(logFile);
    end
    timing.rawLogFile = log_file_result(logFile, keepRawLog);
    timing.iterationTiming = mr_compare_parse_iteration_timing(rawLog, caseName, timing.rawLogFile);
    if ~keepRawLog && isfile(logFile)
        delete(logFile);
    end

    if height(timing.iterationTiming) == 0
        warning("mr_compare:NoIterationTiming", ...
            "No per-iteration timing lines were parsed for %s. Raw log: %s", ...
            string(caseName), string(timing.rawLogFile));
    end
else
    tStart = tic;
    [pz, recPar, opt, fp] = local_reconstruct(options);
    opt = attach_input_metadata(opt, options);
    timing.wallClockSeconds = toc(tStart);
end
end

function [pz, recPar, opt, fp] = local_reconstruct(options)
if isfield(options, "SPECT") && options.SPECT && exist("reconstructions_mainSPECT", "file") == 2
    [pz, recPar, opt, fp] = reconstructions_mainSPECT(options);
else
    [pz, recPar, opt, fp] = reconstructions_main(options);
end
end

function opt = attach_input_metadata(opt, inputOptions)
param = [];
if isstruct(opt) && isfield(opt, "param") && isstruct(opt.param)
    param = opt.param;
elseif isobject(opt) && isprop(opt, "param") && isstruct(opt.param)
    param = opt.param;
end
if isempty(param)
    return
end
if isfield(inputOptions, "implementation")
    param.mrCompareInputImplementation = inputOptions.implementation;
end
if isfield(inputOptions, "storeFP")
    param.mrCompareInputStoreFP = inputOptions.storeFP;
end
opt.param = param;
end

function timing = initialize_timing(caseName, options)
timing = struct();
timing.method = string(caseName);
timing.expectedIterations = NaN;
if isfield(options, "Niter") && ~isempty(options.Niter)
    timing.expectedIterations = double(options.Niter(1));
end
timing.verbose = NaN;
timing.wallClockSeconds = NaN;
timing.rawLogFile = "";
timing.iterationTiming = mr_compare_empty_timing_table();
end

function [logFile, keepRawLog] = timing_log_file(caseName, cfg)
keepRawLog = ~isfield(cfg, "saveRawTimingLogs") || cfg.saveRawTimingLogs;
logDir = "";
if isfield(cfg, "timingLogDir")
    logDir = string(cfg.timingLogDir);
end
if strlength(logDir) == 0
    if keepRawLog && isfield(cfg, "outputDir")
        logDir = fullfile(cfg.outputDir, "timing_logs");
    else
        logDir = string(tempdir);
    end
end
if ~exist(logDir, "dir")
    mkdir(logDir);
end
safeName = regexprep(char(string(caseName)), "[^A-Za-z0-9_.-]", "_");
if isempty(safeName)
    safeName = "reconstruction";
end
logFile = char(fullfile(logDir, safeName + "_reconstruction.log"));
end

function value = log_file_result(logFile, keepRawLog)
if keepRawLog
    value = string(logFile);
else
    value = "";
end
end
