function aggregate = aggregateData(directory, options)
%AGGREGATEDATA Collect the results of every analysed file into one table.
%
%   aggregate = aggregateData            prompts for the directory
%   aggregate = aggregateData(directory)
%   aggregate = aggregateData(directory, LegacyNames=true)
%
%   Loads output.mat from every *.tif_analysis directory below directory
%   and returns a table with one row per file and one column per scalar
%   result (Legendre coefficients are split into _1, _2, _3 columns). Units
%   and descriptions come from outputRegistry. The table is also written to
%   aggregate.csv in directory.
%
%   Output from the original pipeline (output.mat holding the saved
%   workspace) is read too, using the legacy names in outputRegistry;
%   quantities it did not compute are NaN.
%
%   With LegacyNames=true, columns that existed in the original pipeline
%   take their original names (e.g. domFreq rather than dominantFrequency).

    arguments
        directory = []
        options.LegacyNames (1,1) logical = false
        options.WriteCsv (1,1) logical = true
    end

    addpath(fullfile(fileparts(mfilename('fullpath')), 'MATLAB_scripts'));
    if isempty(directory)
        directory = uigetdir('.', 'Select the directory containing the directories whose output should be aggregated');
    end
    if isequal(directory, 0)
        disp('No directory provided. Aborting.')
        aggregate = table();
        return
    end
    disp(['Aggregating from ', directory, ':'])

    registry = outputRegistry();
    registry = registry(ismember(registry.kind, ["scalar", "logical", "text", "coeffs"]), :);

    [parentFolders, folders] = traverseDirs(directory, '*.tif_analysis*');
    rows = cell(numel(folders), 1);
    for i = 1 : numel(folders)
        outputFile = fullfile(parentFolders{i}, folders{i}, 'output.mat');
        if ~isfile(outputFile)
            warning('aggregateData:noOutput', 'No output in %s. Skipping.', fileparts(outputFile));
            continue
        end
        try
            rows{i} = resultsRow(load(outputFile), registry, parentFolders{i});
        catch exception
            warning('aggregateData:unreadable', 'Unable to read %s (%s). Skipping.', ...
                outputFile, exception.message);
        end
    end
    rows = rows(~cellfun(@isempty, rows));
    if isempty(rows)
        aggregate = table();
        disp('No files aggregated.')
        return
    end
    aggregate = vertcat(rows{:});

    % Units and descriptions.
    [units, descriptions, legacyNames] = columnMetadata(aggregate.Properties.VariableNames, registry);
    aggregate.Properties.VariableUnits = units;
    aggregate.Properties.VariableDescriptions = descriptions;
    if options.LegacyNames
        hasLegacy = legacyNames ~= "";
        aggregate.Properties.VariableNames(hasLegacy) = cellstr(legacyNames(hasLegacy));
    end
    aggregate.Properties.RowNames = matlab.lang.makeUniqueStrings(cellstr(aggregate.(1)));

    fprintf('%d files aggregated.\n', height(aggregate));
    if options.WriteCsv
        writetable(aggregate, fullfile(directory, 'aggregate.csv'), 'Delimiter', ',', 'QuoteStrings', 'all');
    end
end

function row = resultsRow(saved, registry, parentDir)
%RESULTSROW One table row from a loaded output.mat (new or legacy format).
    if isfield(saved, 'results')
        results = saved.results;
        getValue = @(name, legacyName) fieldOrNaN(results, name);
    else
        getValue = @(name, legacyName) fieldOrNaN(saved, legacyName);
    end

    row = table(string(parentDir), 'VariableNames', {'parentDir'});
    for r = 1 : height(registry)
        name = registry.name(r);
        value = getValue(name, registry.legacyName(r));
        switch registry.kind(r)
            case "text"
                row.(name) = string(value);
            case "coeffs"
                value = double(value(:)');
                if numel(value) ~= 3, value = NaN(1,3); end
                for k = 1 : 3
                    row.(name + "_" + k) = value(k);
                end
            otherwise
                if iscell(value), value = value{1}; end
                if ~isscalar(value), value = NaN; end
                row.(name) = double(value);
        end
    end
    row = movevars(row, 'filepath', 'Before', 1);
end

function value = fieldOrNaN(s, name)
    if name ~= "" && isfield(s, name)
        value = s.(name);
    else
        value = NaN;
    end
end

function [units, descriptions, legacyNames] = columnMetadata(columnNames, registry)
    numColumns = numel(columnNames);
    units = repmat({''}, 1, numColumns);
    descriptions = repmat({''}, 1, numColumns);
    legacyNames = strings(1, numColumns);
    for c = 1 : numColumns
        name = string(columnNames{c});
        suffix = "";
        match = find(registry.name == name, 1);
        if isempty(match)
            % Split coefficient columns: name_k.
            parts = regexp(name, '^(.*)_(\d)$', 'tokens', 'once');
            if ~isempty(parts)
                match = find(registry.name == parts(1), 1);
                suffix = "_" + parts(2);
            end
        end
        if isempty(match)
            if name == "parentDir"
                descriptions{c} = 'Directory containing the analysed directory.';
            end
            continue
        end
        units{c} = char(registry.units(match));
        descriptions{c} = char(registry.description(match));
        if registry.legacyName(match) ~= ""
            legacyNames(c) = registry.legacyName(match) + suffix;
        end
    end
end
