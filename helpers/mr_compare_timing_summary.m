function summary = mr_compare_timing_summary(timing)
%MR_COMPARE_TIMING_SUMMARY One-row summary for a reconstruction timing log.

method = string(timing.method);
expectedIterations = double(timing.expectedIterations);
parsedIterations = height(timing.iterationTiming);
wallClockSeconds = double(timing.wallClockSeconds);
verbose = double(timing.verbose);
rawLogFile = string(timing.rawLogFile);
hasIterationTiming = parsedIterations > 0;

summary = table(method, expectedIterations, parsedIterations, ...
    hasIterationTiming, wallClockSeconds, verbose, rawLogFile);
end
