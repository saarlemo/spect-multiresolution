function metricsTable = mr_compare_metric_records_to_table(records)
%MR_COMPARE_METRIC_RECORDS_TO_TABLE Normalize metric structs into one table.

if isempty(records)
    metricsTable = table();
    return
end

allFields = strings(0, 1);
for ii = 1:numel(records)
    allFields = unique([allFields; string(fieldnames(records{ii}))], "stable");
end

template = struct();
for ii = 1:numel(allFields)
    fieldName = char(allFields(ii));
    if is_text_record_field(fieldName)
        template.(fieldName) = "";
    else
        template.(fieldName) = NaN;
    end
end

normalizedRecords = repmat(template, numel(records), 1);
for ii = 1:numel(records)
    recordFields = fieldnames(records{ii});
    for jj = 1:numel(recordFields)
        fieldName = recordFields{jj};
        normalizedRecords(ii).(fieldName) = records{ii}.(fieldName);
    end
end

metricsTable = struct2table(normalizedRecords);
end

function tf = is_text_record_field(fieldName)
tf = any(string(fieldName) == ["referenceType" "model"]);
end
