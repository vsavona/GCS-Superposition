function opts = mergeOptions(defaults, overrides)
% Merge scalar struct overrides into a defaults struct.

opts = defaults;
if nargin < 2 || isempty(overrides)
    return;
end
if ~isstruct(overrides)
    error("gcs:mergeOptions:InvalidOverrides", ...
        "Options overrides must be provided as a struct.");
end
names = fieldnames(overrides);
for idx = 1:numel(names)
    opts.(names{idx}) = overrides.(names{idx});
end
end
