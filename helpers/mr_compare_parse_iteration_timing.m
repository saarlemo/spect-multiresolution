function timing = mr_compare_parse_iteration_timing(rawLog, methodName, rawLogFile)
%MR_COMPARE_PARSE_ITERATION_TIMING Parse implementation-2 iteration timings.

if nargin < 3
    rawLogFile = "";
end

timing = mr_compare_empty_timing_table();
if strlength(string(rawLog)) == 0
    return
end

numberPattern = "[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?";
pattern = "Iteration\s+(\d+)\s+complete\s+in\s+(" + numberPattern + ")\s+seconds";
tokens = regexp(char(rawLog), char(pattern), "tokens");
if isempty(tokens)
    return
end

iteration = zeros(numel(tokens), 1);
elapsedSeconds = zeros(numel(tokens), 1);
for ii = 1:numel(tokens)
    iteration(ii) = str2double(tokens{ii}{1});
    elapsedSeconds(ii) = str2double(tokens{ii}{2});
end
cumulativeSeconds = cumsum(elapsedSeconds);
method = repmat(string(methodName), numel(tokens), 1);
rawLogFile = repmat(string(rawLogFile), numel(tokens), 1);
source = repmat("implementation_verbose_log", numel(tokens), 1);

timing = table(method, iteration, elapsedSeconds, cumulativeSeconds, rawLogFile, source);
end
