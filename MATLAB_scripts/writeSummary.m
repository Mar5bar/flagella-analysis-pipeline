function writeSummary(summaryFile, results, registry)
%WRITESUMMARY Write the human-readable summary.txt for one analysed file.
%
%   writeSummary(summaryFile, results)
%   writeSummary(summaryFile, results, registry)
%
%   Writes one line per entry of the registry (default outputRegistry())
%   that has a summaryLabel, in registry order. Quantities that could not
%   be computed are written as NaN.

    if nargin < 3
        registry = outputRegistry();
    end

    fid = fopen(summaryFile, 'w');
    assert(fid > 0, 'writeSummary:cannotOpen', 'Cannot open %s for writing.', summaryFile);
    cleanup = onCleanup(@() fclose(fid));

    fprintf(fid, '%s\n', fullfile(results.filepath, results.coordinateFile));
    for row = 1 : height(registry)
        label = registry.summaryLabel(row);
        name = registry.name(row);
        if label == "" || ~isfield(results, name)
            continue
        end
        fprintf(fid, '%s: %s\n', label, formatValue(results.(name), registry.kind(row)));
    end
end

function text = formatValue(value, kind)
    switch kind
        case "logical"
            text = mat2str(logical(value));
        case "text"
            text = char(value);
        case "coeffs"
            text = strjoin(compose('%.8g', value), '  ');
        otherwise
            text = sprintf('%.8g', value);
    end
end
