function report = compareWithLegacy(legacyMatFile, newMatFile)
%COMPAREWITHLEGACY Compare an output.mat from the original pipeline with a new one.
%
%   report = compareWithLegacy(legacyMatFile, newMatFile)
%
%   Uses outputRegistry to map new result names to legacy variable names
%   and returns a table of the legacy value, new value and maximum
%   absolute and relative differences for every quantity present in both.
%   Selected intermediate arrays are compared too.

    legacy = load(legacyMatFile);
    current = load(newMatFile);
    results = current.results;
    data = current.data;
    registry = outputRegistry();

    % Quantities whose legacy equivalent is not a single saved variable.
    derived = {
        'firstAnalysedFrame',       @(L) L.bestFrameRange(1)
        'lastAnalysedFrame',        @(L) L.bestFrameRange(end)
        'singleBeatFirstFrame',     @(L) L.singlePeriodFrameRange(1)
        'singleBeatLastFrame',      @(L) L.singlePeriodFrameRange(end)
        'analysedLength',           @(L) L.arclengthThreshold * L.flagLength
        'badFrameFractionTotal',    @(L) L.numBadFramesOrig / L.numFramesOrig
        'badFrameFractionAnalysed', @(L) L.numBadFrames / L.numFrames
        'frequencyAutocorr',        @(L) 1 / L.periodAutoCorr
        };
    arrays = {
        'x', 'x'; 'y', 'y'; 'angles', 'angles'; 'curvatures', 'curvatures';
        'curvatureRate', 'curvatureVelocity'; 'xAllFrames', 'xOrig';
        'anglesBeforeFill', 'anglesBeforeInterp'; 'anglesReconstructed', 'anglesReconstructed';
        'xReconstructedRotated', 'xReconstructedOptimal'; 'timestamps', 'timestamps';
        'arclengths', 'arclengths'; 'amplitudeSpectrum', 'amplitudeSpectrum'};

    names = strings(0); legacyValues = {}; newValues = {};
    for row = 1 : height(registry)
        name = registry.name(row);
        legacyName = registry.legacyName(row);
        if registry.kind(row) == "text" || ~isfield(results, name)
            continue
        end
        if legacyName ~= "" && isfield(legacy, legacyName)
            legacyValue = legacy.(legacyName);
        else
            match = find(strcmp(derived(:,1), name));
            if isempty(match)
                continue
            end
            legacyValue = derived{match,2}(legacy);
        end
        names(end+1) = name; %#ok<AGROW>
        legacyValues{end+1} = unwrapCell(legacyValue); %#ok<AGROW>
        newValues{end+1} = results.(name); %#ok<AGROW>
    end
    for row = 1 : size(arrays, 1)
        if isfield(data, arrays{row,1}) && isfield(legacy, arrays{row,2})
            names(end+1) = "data." + arrays{row,1}; %#ok<AGROW>
            legacyValues{end+1} = legacy.(arrays{row,2}); %#ok<AGROW>
            newValues{end+1} = data.(arrays{row,1}); %#ok<AGROW>
        end
    end

    numRows = numel(names);
    absDiff = NaN(numRows,1); relDiff = NaN(numRows,1); sameShape = false(numRows,1);
    legacyShown = strings(numRows,1); newShown = strings(numRows,1);
    for i = 1 : numRows
        a = double(legacyValues{i}); b = double(newValues{i});
        legacyShown(i) = summarise(a); newShown(i) = summarise(b);
        sameShape(i) = isequal(size(a), size(b));
        if sameShape(i)
            bothNaN = isnan(a) & isnan(b);
            d = abs(a - b); d(bothNaN) = 0;
            absDiff(i) = max(d(:));
            scale = max(abs(a(:)), [], 'omitnan');
            relDiff(i) = absDiff(i) / max(scale, eps);
        end
    end
    report = table(names', legacyShown, newShown, sameShape, absDiff, relDiff, ...
        'VariableNames', {'name', 'legacy', 'new', 'sameShape', 'maxAbsDiff', 'maxRelDiff'});
end

function value = unwrapCell(value)
    if iscell(value) && isscalar(value)
        value = value{1};
    end
end

function text = summarise(value)
    if isscalar(value)
        text = string(sprintf('%.8g', value));
    else
        text = string(sprintf('[%s]', strjoin(string(size(value)), 'x')));
    end
end
