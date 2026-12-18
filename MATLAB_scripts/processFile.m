function [results, data] = processFile(filepath, varargin)
%PROCESSFILE Analyse the traced flagellar beat in one directory.
%
%   [results, data] = processFile(filepath)
%   [results, data] = processFile(filepath, config)
%   [results, data] = processFile(filepath, filename, frameRate, spatialScale, ...
%                                 minLengthFraction, numArclengthSamples)
%
%   Reads the coordinates traced by Flagellum_Phase_TraceRawCoords.ijm from
%   filepath, analyses the beat and writes summary.txt, output.mat and
%   diagnostic plots to filepath. config is a struct of parameters; fields
%   not given take their values from defaultConfig. The positional form is
%   kept for backwards compatibility.
%
%   results holds every reported quantity (see outputRegistry for names,
%   units and descriptions). data holds the intermediate arrays:
%
%     timestamps          time of each analysed frame (s), one per row below
%     arclengths          arclength of each sample point (um), one per column
%     x, y                smoothed flagellum shape, analysed frames (um)
%     angles              tangent angle relative to the body axis (rad)
%     angleRate           d(angle)/dt (rad/s)
%     curvatures          d(angle)/ds (rad/um)
%     curvatureRate       d(curvature)/dt (rad/um/s)
%     xAllFrames, yAllFrames, anglesAllFrames
%                         resampled shape and angle in every frame, before
%                         gap filling (NaN where not traced)
%     anglesBeforeFill    the angles in the analysed frames before filling
%     anglesReconstructed, xReconstructed, yReconstructed
%                         reconstruction from the mean and the beat band
%     xReconstructedRotated, yReconstructedRotated, reconstructionRotations
%                         reconstruction rotated about the base to fit best
%     frequencies, complexSpectrum, amplitudeSpectrum, bandAmplitudeSpectrum,
%     integratedAmplitudeSpectrum, integratedBandPower
%                         temporal spectra of the tangent angle
%     badFrameMaskAllFrames, badFrameMask
%                         bad frames in the file and in the analysed range
%     analysedFrameRange  indices of the analysed frames in the file
%     flagellumLengthPerFrame, traceLengthPerFrame, bodyAxisAngle
%                         per-frame measurements over the whole file
%     singleBeatRange, multiBeatRange
%                         indices (within the analysed frames) of the beats used
%     singleBeat          smoothed angles and curvatures within the single beat
%     perBeat             table of measures for every whole beat

    config = parseInputs(filepath, varargin{:});
    messages = strings(0);

    %% Load and isolate the flagellum in every frame.
    [xRaw, yRaw, widths, numFramesTotal] = loadRawCoordinates( ...
        fullfile(filepath, config.coordinateFile), config.spatialScale);
    timestampsAll = (0:numFramesTotal-1) / config.frameRate;

    frames = isolateFlagellum(xRaw, yRaw, widths, config);
    if config.bodyAxisSmoothingFrames > 1
        frames = smoothBodyAxis(frames, config.bodyAxisSmoothingFrames);
    end

    %% Identify bad frames and resample along the flagellum.
    [badFrameMaskAll, flagellumLength, cellLength] = identifyBadFrames( ...
        frames.flagellumLength, frames.traceLength, config);
    analysedLength = config.minLengthFraction * flagellumLength;
    arclengths = linspace(0, analysedLength, config.numArclengthSamples);

    [xAllFrames, yAllFrames] = resampleByArclength(frames.x, frames.y, frames.arclength, arclengths);
    anglesAllFrames = unwrapInTime(tangentAngles(xAllFrames, yAllFrames, arclengths));

    %% Choose the longest run of usable frames and fill in the gaps.
    [analysedFrameRange, tooManyFilled] = computeGoodFrameRange(badFrameMaskAll, ...
        config.gapBridgeFrames, config.maxFilledFraction);
    numFrames = numel(analysedFrameRange);
    assert(numFrames >= 4, 'processFile:tooFewFrames', ...
        'Only %d usable consecutive frames in %s; nothing to analyse.', numFrames, filepath);
    isBadFile = tooManyFilled;
    if tooManyFilled
        messages(end+1) = sprintf('More than %g%% of frames used interpolated data.', 100*config.maxFilledFraction);
    end
    if numFrames < config.minAnalysedFrames
        messages(end+1) = sprintf('Fewer than %d good frames.', config.minAnalysedFrames);
        isBadFile = true;
    end

    timestamps = timestampsAll(analysedFrameRange);
    badFrameMask = badFrameMaskAll(analysedFrameRange);
    anglesBeforeFill = anglesAllFrames(analysedFrameRange,:);
    angles = fillBadFrames(anglesBeforeFill, badFrameMask);

    %% Smooth the tangent angle and reconstruct the shape from it.
    tolerance = config.angleSmoothingToleranceFactor * (arclengths(2) - arclengths(1));
    for frame = 1 : numFrames
        [~, angles(frame,:)] = spaps(arclengths, angles(frame,:), tolerance);
    end
    [x, y] = anglesToSpatial(angles, arclengths);

    [curvatures, angleRate] = gradient(angles, arclengths, timestamps);
    [~, curvatureRate] = gradient(curvatures, arclengths, timestamps);

    %% Fourier analysis in time.
    spectrum = analyseSpectrum(angles, arclengths, timestamps, config);
    dominantFrequency = spectrum.dominantFrequency;
    periodFourier = 1 / dominantFrequency;

    % Travelling wave: phase(s) ~ intercept - k s for a wave moving base to
    % tip. The slope is fitted away from the ends of the flagellum, where
    % the tangent angle is least accurate (base detection and spline end
    % effects).
    phaseLinearityRsq = phaseLinearity(arclengths, spectrum.dominantPhaseProfile);
    interior = arclengths >= config.endMargin * analysedLength & ...
               arclengths <= (1 - config.endMargin) * analysedLength;
    [~, phaseSlope] = phaseLinearity(arclengths(interior), spectrum.dominantPhaseProfile(interior));
    wavenumber = -phaseSlope;
    wavelength = 2*pi / abs(phaseSlope);
    waveSpeed = 2*pi*dominantFrequency / wavenumber;

    [legendreFitAmplitude, legendreComponentsAmplitude, legendreCoeffsAmplitude] = ...
        legendreFit(spectrum.dominantAmplitudeProfile);
    [legendreFitPhase, legendreComponentsPhase, legendreCoeffsPhase] = ...
        legendreFit(spectrum.dominantPhaseProfile);

    %% Reconstruction from the mean and the beat frequency band.
    anglesReconstructed = reconstructDominantMode(spectrum);
    [xReconstructed, yReconstructed] = anglesToSpatial(anglesReconstructed, arclengths);

    reconstructionErrorAngle = sqrt( ...
        trapz(timestamps, trapz(arclengths, (angles - anglesReconstructed).^2, 2), 1) / ...
        trapz(timestamps, trapz(arclengths, angles.^2, 2), 1));
    [reconstructionErrorXY, xReconstructedRotated, yReconstructedRotated, reconstructionRotations] = ...
        computeQualityOfFitXY(x, y, xReconstructed, yReconstructed, arclengths, timestamps);

    %% Period from the autocorrelation.
    try
        [periodAutocorr, periodAutocorrStartFrame, periodAutocorrFrames] = findPeriod(angles, timestamps);
        autocorrelationSucceeded = ~isnan(periodAutocorr);
    catch exception
        messages(end+1) = "Autocorrelation failed: " + exception.message;
        [periodAutocorr, periodAutocorrStartFrame, periodAutocorrFrames] = deal(NaN);
        autocorrelationSucceeded = false;
    end
    % The Fourier and autocorrelation estimates are independent; if they
    % disagree the beat is irregular or ambiguous and frequency-based
    % results should not be trusted without inspecting the plots.
    frequenciesAgree = abs(spectrum.dominantFrequency * periodAutocorr - 1) <= config.frequencyAgreementTolerance;
    if autocorrelationSucceeded && ~frequenciesAgree
        messages(end+1) = sprintf(['Warning: beat frequency from the spectrum (%.3g Hz) and from ' ...
            'autocorrelation (%.3g Hz) disagree; the beat may be irregular or ambiguous.'], ...
            spectrum.dominantFrequency, 1/periodAutocorr);
    end

    %% Single-beat, multiple-beat and per-beat measures.
    beats = selectBeatFrames(timestamps, periodFourier, badFrameMask, config.numBeatsLong);
    if ~beats.singleBeatAvailable
        messages(end+1) = 'Warning: fewer than one full beat (or under 3 frames per beat) captured; single-beat measures not computed.';
    elseif ~beats.multiBeatAvailable
        messages(end+1) = sprintf(['Warning: based on the estimated period, fewer than %d ' ...
            'good consecutive periods were captured.'], config.numBeatsLong);
    end

    nanProfile = NaN(size(arclengths));
    singleBeat = emptyBeat();
    [spatialProfileSingle, angularProfileSingle, spatialProfileMulti, angularProfileMulti] = deal(nanProfile);
    if beats.singleBeatAvailable
        range = beats.singleBeatRange;
        singleBeat = analyseSingleBeat(angles, arclengths, angleRate, range, config.curvatureSmoothingParam);
        spatialProfileSingle = computeSpatialAmplitudes(x(range,:), y(range,:));
        angularProfileSingle = computeAngularAmplitudes(angles(range,:));
    end
    if beats.multiBeatAvailable
        range = beats.multiBeatRange;
        spatialProfileMulti = computeSpatialAmplitudes(x(range,:), y(range,:));
        angularProfileMulti = computeAngularAmplitudes(angles(range,:));
    end
    perBeat = analyseEveryBeat(angles, x, y, arclengths, angleRate, beats, interior, config);
    usedBeats = perBeat(perBeat.used, :);

    spatialProfileAll = computeSpatialAmplitudes(x, y);
    angularProfileAll = computeAngularAmplitudes(angles);

    %% Assemble results.
    masks = spectrum.regionMasks;
    results = struct();
    results.filepath = string(filepath);
    results.coordinateFile = string(config.coordinateFile);
    results.isBadFile = isBadFile;
    results.isShortFile = beats.isShort;
    results.singleBeatAnalysed = beats.singleBeatAvailable;
    results.multiBeatAnalysed = beats.multiBeatAvailable;

    results.numFramesTotal = numFramesTotal;
    results.numBadFramesTotal = sum(badFrameMaskAll);
    results.badFrameFractionTotal = results.numBadFramesTotal / numFramesTotal;
    results.numFramesAnalysed = numFrames;
    results.numBadFramesAnalysed = sum(badFrameMask);
    results.badFrameFractionAnalysed = results.numBadFramesAnalysed / numFrames;
    results.firstAnalysedFrame = analysedFrameRange(1);
    results.lastAnalysedFrame = analysedFrameRange(end);
    [results.singleBeatFirstFrame, results.singleBeatLastFrame] = deal(NaN);
    if beats.singleBeatAvailable
        results.singleBeatFirstFrame = analysedFrameRange(beats.singleBeatRange(1));
        results.singleBeatLastFrame = analysedFrameRange(beats.singleBeatRange(end));
    end

    results.flagellumLength = flagellumLength;
    results.analysedLength = analysedLength;
    results.cellLength = cellLength;
    results.frameRate = config.frameRate;
    results.spatialScale = config.spatialScale;
    results.minLengthFraction = config.minLengthFraction;
    results.numArclengthSamples = config.numArclengthSamples;

    results.dominantFrequency = dominantFrequency;
    results.dominantFrequencyBin = spectrum.dominantFrequencyBin;
    results.dominantFrequencyProximal = spectrum.dominantFrequencyByRegion.proximal;
    results.dominantFrequencyCentral = spectrum.dominantFrequencyByRegion.central;
    results.dominantFrequencyDistal = spectrum.dominantFrequencyByRegion.distal;
    results.periodFourier = periodFourier;
    results.framesPerBeat = beats.framesPerBeat;
    results.frequencyBinWidth = spectrum.frequencyBinWidth;
    results.bandHalfWidthHz = config.bandHalfWidthHz;
    results.dominance = spectrum.dominance;
    results.dominantAmplitudeIntegrated = spectrum.dominantAmplitudeIntegrated;
    results.dominantAmplitudeMean = spectrum.dominantAmplitudeIntegrated / analysedLength;
    results.legendreCoeffsDominantAmplitude = legendreCoeffsAmplitude;
    results.legendreCoeffsDominantPhase = legendreCoeffsPhase;
    results.phaseLinearityRsq = phaseLinearityRsq;
    results.numPhaseCycles = (max(spectrum.dominantPhaseProfile) - min(spectrum.dominantPhaseProfile)) / (2*pi);
    results.wavenumber = wavenumber;
    results.wavelength = wavelength;
    results.waveSpeed = waveSpeed;
    results.numWavelengths = analysedLength / wavelength;
    results.staticAngleIntegrated = spectrum.staticAngleIntegrated;
    results.meanAngleFromBodyAxis = spectrum.staticAngleIntegrated / analysedLength;
    results.reconstructionErrorAngle = reconstructionErrorAngle;
    results.reconstructionErrorXY = reconstructionErrorXY;

    results.autocorrelationSucceeded = autocorrelationSucceeded;
    results.frequenciesAgree = frequenciesAgree;
    results.frequencyAutocorr = 1 / periodAutocorr;
    results.periodAutocorr = periodAutocorr;
    results.periodAutocorrFrames = periodAutocorrFrames;
    results.periodAutocorrStartFrame = periodAutocorrStartFrame;

    results.curvatureMeanSingleBeat = singleBeat.meanCurvature;
    results.curvatureMedianSingleBeat = singleBeat.medianCurvature;
    results.curvatureMaxSingleBeat = singleBeat.maxCurvature;
    results.curvatureMinSingleBeat = singleBeat.minCurvature;
    results.principalCurvature = singleBeat.principalCurvature;
    results.reverseCurvature = singleBeat.reverseCurvature;
    results.principalShearVelocity = singleBeat.principalShearVelocity;
    results.reverseShearVelocity = singleBeat.reverseShearVelocity;
    results.shearVelocityAtMaxCurvature = singleBeat.shearVelocityAtMaxCurvature;
    results.shearVelocityAtMinCurvature = singleBeat.shearVelocityAtMinCurvature;

    results.numBeatsAnalysed = height(usedBeats);
    for measure = ["principalCurvature", "reverseCurvature", "principalShearVelocity", ...
                   "reverseShearVelocity", "angularAmplitude", "spatialAmplitude"]
        values = usedBeats.(measure);
        results.(measure + "Median") = median(values, 'omitnan');
        results.(measure + "IQR") = interquartileRange(values);
    end

    results.spatialAmplitudeSingleBeat = max(spatialProfileSingle);
    results.spatialAmplitudeMultiBeat = max(spatialProfileMulti);
    results.spatialAmplitudeAllData = max(spatialProfileAll);
    results.angularAmplitudeSingleBeat = max(angularProfileSingle(interior));
    results.angularAmplitudeMultiBeat = max(angularProfileMulti(interior));
    results.angularAmplitudeAllData = max(angularProfileAll(interior));
    results.angularAmplitudeAllDataProximal = max(angularProfileAll(masks.proximal & interior));
    results.angularAmplitudeAllDataCentral = max(angularProfileAll(masks.central & interior));
    results.angularAmplitudeAllDataDistal = max(angularProfileAll(masks.distal & interior));

    results.messages = strjoin(messages, ' ');

    results.dominantAmplitudeProfile = spectrum.dominantAmplitudeProfile;
    results.dominantPhaseProfile = spectrum.dominantPhaseProfile;
    results.staticAngleProfile = spectrum.staticAngleProfile;
    results.spatialAmplitudeProfileSingleBeat = spatialProfileSingle;
    results.spatialAmplitudeProfileMultiBeat = spatialProfileMulti;
    results.spatialAmplitudeProfileAllData = spatialProfileAll;
    results.angularAmplitudeProfileSingleBeat = angularProfileSingle;
    results.angularAmplitudeProfileMultiBeat = angularProfileMulti;
    results.angularAmplitudeProfileAllData = angularProfileAll;

    %% Assemble intermediate data.
    data = struct();
    data.timestamps = timestamps;
    data.arclengths = arclengths;
    data.x = x;
    data.y = y;
    data.angles = angles;
    data.angleRate = angleRate;
    data.curvatures = curvatures;
    data.curvatureRate = curvatureRate;
    data.xAllFrames = xAllFrames;
    data.yAllFrames = yAllFrames;
    data.anglesAllFrames = anglesAllFrames;
    data.anglesBeforeFill = anglesBeforeFill;
    data.anglesReconstructed = anglesReconstructed;
    data.xReconstructed = xReconstructed;
    data.yReconstructed = yReconstructed;
    data.xReconstructedRotated = xReconstructedRotated;
    data.yReconstructedRotated = yReconstructedRotated;
    data.reconstructionRotations = reconstructionRotations;
    data.frequencies = spectrum.frequencies;
    data.complexSpectrum = spectrum.complexSpectrum;
    data.amplitudeSpectrum = spectrum.amplitudeSpectrum;
    data.bandAmplitudeSpectrum = spectrum.bandAmplitudeSpectrum;
    data.integratedAmplitudeSpectrum = spectrum.integratedAmplitudeSpectrum;
    data.integratedBandPower = spectrum.integratedBandPower;
    data.regionMasks = masks;
    data.legendreFitAmplitude = legendreFitAmplitude;
    data.legendreComponentsAmplitude = legendreComponentsAmplitude;
    data.legendreFitPhase = legendreFitPhase;
    data.legendreComponentsPhase = legendreComponentsPhase;
    data.badFrameMaskAllFrames = badFrameMaskAll;
    data.badFrameMask = badFrameMask;
    data.analysedFrameRange = analysedFrameRange;
    data.flagellumLengthPerFrame = frames.flagellumLength;
    data.traceLengthPerFrame = frames.traceLength;
    data.bodyAxisAngle = frames.bodyAxisAngle;
    data.widths = widths;
    data.singleBeatRange = beats.singleBeatRange;
    data.multiBeatRange = beats.multiBeatRange;
    data.singleBeat = struct('smoothedAngles', singleBeat.smoothedAngles, 'curvatures', singleBeat.curvatures);
    data.perBeat = perBeat;

    %% Save.
    writeSummary(fullfile(filepath, 'summary.txt'), results);
    if config.makePlots
        plotDiagnostics(filepath, results, data);
    end
    save(fullfile(filepath, 'output.mat'), 'results', 'data', 'config');
end

function perBeat = analyseEveryBeat(angles, x, y, arclengths, angleRate, beats, interior, config)
%ANALYSEEVERYBEAT Single-beat measures for every whole beat in the recording.
%   Beats containing filled-in frames are marked unused, unless every beat
%   contains some, in which case all are used.
    numBeats = numel(beats.beatStarts);
    names = ["startFrame", "principalCurvature", "reverseCurvature", "principalShearVelocity", ...
             "reverseShearVelocity", "angularAmplitude", "spatialAmplitude"];
    perBeat = array2table(NaN(numBeats, numel(names)), 'VariableNames', names);
    perBeat.hasFilledFrames = beats.beatHasFilledFrames;
    for b = 1 : numBeats
        range = beats.beatStarts(b) + (0:beats.framesPerBeat-1);
        beat = analyseSingleBeat(angles, arclengths, angleRate, range, config.curvatureSmoothingParam);
        perBeat.startFrame(b) = range(1);
        perBeat.principalCurvature(b) = beat.principalCurvature;
        perBeat.reverseCurvature(b) = beat.reverseCurvature;
        perBeat.principalShearVelocity(b) = beat.principalShearVelocity;
        perBeat.reverseShearVelocity(b) = beat.reverseShearVelocity;
        perBeat.angularAmplitude(b) = max(computeAngularAmplitudes(angles(range,interior)));
        perBeat.spatialAmplitude(b) = max(computeSpatialAmplitudes(x(range,:), y(range,:)));
    end
    perBeat.used = ~perBeat.hasFilledFrames;
    if ~any(perBeat.used)
        perBeat.used(:) = true;
    end
end

function range = interquartileRange(values)
%INTERQUARTILERANGE Difference between upper and lower quartiles (linear interpolation).
    values = sort(values(~isnan(values)));
    n = numel(values);
    if n < 2
        range = NaN;
        return
    end
    quartile = @(p) interp1(((1:n) - 0.5) / n, values, p, 'linear', 'extrap');
    range = quartile(0.75) - quartile(0.25);
end

function beat = emptyBeat()
    beat = struct('meanCurvature', NaN, 'medianCurvature', NaN, ...
        'maxCurvature', NaN, 'minCurvature', NaN, ...
        'principalCurvature', NaN, 'reverseCurvature', NaN, ...
        'principalShearVelocity', NaN, 'reverseShearVelocity', NaN, ...
        'shearVelocityAtMaxCurvature', NaN, 'shearVelocityAtMinCurvature', NaN, ...
        'smoothedAngles', [], 'curvatures', []);
end

function frames = smoothBodyAxis(frames, window)
%SMOOTHBODYAXIS Measure angles from a body axis smoothed in time.
%   Each frame was rotated by minus its own body-axis angle. Re-rotate it so
%   that it is instead aligned with a moving median of the body-axis angle,
%   reducing frame-to-frame jitter in the axis estimate.
    rawAngle = frames.bodyAxisAngle;
    valid = ~isnan(rawAngle);
    unwrapped = rawAngle;
    unwrapped(valid) = unwrap(rawAngle(valid));
    smoothed = movmedian(unwrapped, window, 'omitnan');
    for frame = find(valid)'
        [frames.x{frame}, frames.y{frame}] = rotateCoords(frames.x{frame}, frames.y{frame}, ...
            unwrapped(frame) - smoothed(frame));
    end
    frames.bodyAxisAngle = smoothed;
end

function config = parseInputs(filepath, varargin)
%PARSEINPUTS Build the config from a struct or legacy positional arguments.
    assert(isfolder(filepath), 'processFile:noDirectory', 'Directory %s not found.', filepath);
    config = defaultConfig();
    if isempty(varargin)
        return
    end
    if isstruct(varargin{1})
        overrides = varargin{1};
        for name = string(fieldnames(overrides))'
            assert(isfield(config, name), 'processFile:unknownParameter', ...
                'Unknown configuration parameter "%s".', name);
            config.(name) = overrides.(name);
        end
        return
    end
    legacyNames = {'coordinateFile', 'frameRate', 'spatialScale', 'minLengthFraction', 'numArclengthSamples'};
    for i = 1 : numel(varargin)
        config.(legacyNames{i}) = varargin{i};
    end
end
