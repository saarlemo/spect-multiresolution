function orderedNames = mr_compare_order_method_names(methodNames)
%MR_COMPARE_ORDER_METHOD_NAMES Put full image volume, MR factors, then truncated.

methodNames = unique(string(methodNames(:)), "stable");
numberOfMethods = numel(methodNames);
primaryOrder = 2 * ones(numberOfMethods, 1);
secondaryOrder = (1:numberOfMethods)';

for ii = 1:numberOfMethods
    methodName = methodNames(ii);
    if methodName == "full_fov"
        primaryOrder(ii) = 0;
        secondaryOrder(ii) = 0;
    elseif methodName == "multiresolution"
        primaryOrder(ii) = 1;
        secondaryOrder(ii) = 0;
    elseif startsWith(methodName, "multires_")
        factorToken = regexp(methodName, "^multires_([0-9pem]+)x$", "tokens", "once");
        if ~isempty(factorToken)
            factorText = strrep(factorToken{1}, "p", ".");
            factorText = strrep(factorText, "em", "e-");
            factorValue = str2double(factorText);
        else
            factorValue = NaN;
        end
        if isfinite(factorValue) && factorValue > 0
            primaryOrder(ii) = 1;
            secondaryOrder(ii) = factorValue;
        end
    elseif methodName == "truncated"
        primaryOrder(ii) = 3;
        secondaryOrder(ii) = 0;
    end
end

originalOrder = (1:numberOfMethods)';
[~, order] = sortrows([primaryOrder secondaryOrder originalOrder], [1 2 3]);
orderedNames = methodNames(order);
end
