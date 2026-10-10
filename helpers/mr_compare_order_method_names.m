function orderedNames = mr_compare_order_method_names(methodNames)
%MR_COMPARE_ORDER_METHOD_NAMES Put full FOV first and truncated FOV last.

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
        factorToken = regexp(methodName, "^multires_([0-9]+)x$", "tokens", "once");
        if ~isempty(factorToken)
            primaryOrder(ii) = 1;
            secondaryOrder(ii) = str2double(factorToken{1});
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
