function tests = testUnits
%TESTUNITS Unit tests of individual analysis steps.
    tests = functiontests(localfunctions);
end

function setupOnce(testCase)
    here = fileparts(mfilename('fullpath'));
    testCase.TestData.paths = {here, fullfile(fileparts(here), 'MATLAB_scripts')};
    addpath(testCase.TestData.paths{:});
end

function testFourierAmplitudeOddAndEven(testCase)
    % A pure sinusoid at a bin frequency has its amplitude recovered exactly,
    % whether the number of samples is odd or even.
    fs = 200;
    for N = [100, 101]
        t = (0:N-1)' / fs;
        f = 10 * fs / N;                 % exactly on bin 11
        data = 0.3 + 0.7 * cos(2*pi*f*t + 0.4);
        [~, amplitude, frequencies] = fourierSpectra(data, fs);
        [~, k] = max(amplitude(2:end)); k = k + 1;
        verifyEqual(testCase, frequencies(k), f, 'AbsTol', 1e-10);
        verifyEqual(testCase, amplitude(k), 0.7, 'AbsTol', 1e-10);
        verifyEqual(testCase, amplitude(1), 0.3, 'AbsTol', 1e-10);
    end
end

function testRefinedFrequencyBetweenBins(testCase)
    fs = 200; N = 101; t = (0:N-1)' / fs;
    f = 12.7;
    s = linspace(0, 1, 20);
    angles = 0.8 * cos(2*pi*f*t - 3*s);
    refined = refineFrequency(angles, t, 12, fs/N);
    verifyEqual(testCase, refined, f, 'RelTol', 1e-3);
end

function testFindPeriodIndependentOfStartTime(testCase)
    fs = 200; N = 300; f = 14.2;
    t = (0:N-1) / fs;
    angles = cos(2*pi*f*t' - linspace(0, 2, 15)) + 0.5;
    period0 = findPeriod(angles, t);
    period1 = findPeriod(angles, t + 2.5);   % same data, later timestamps
    verifyEqual(testCase, period0, 1/f, 'RelTol', 0.01);
    verifyEqual(testCase, period1, period0, 'AbsTol', 1e-12);
end

function testRotationFitIsOptimal(testCase)
    s = linspace(0, 10, 50);
    x = s; y = 0.5 * sin(s);
    [xFit, yFit] = rotateCoords(x, y, 0.3);
    twice = @(v) [v; v];
    [err, xRot, yRot, rotation] = computeQualityOfFitXY(twice(x), twice(y), twice(xFit), twice(yFit), s, [0 1]);
    verifyEqual(testCase, rotation, [-0.3; -0.3], 'AbsTol', 1e-12);
    verifyEqual(testCase, err, 0, 'AbsTol', 1e-12);
    verifyEqual(testCase, [xRot; yRot], [twice(x); twice(y)], 'AbsTol', 1e-12);
end

function testBeatStartAvoidsFilledFrames(testCase)
    fs = 100; timestamps = (0:99) / fs;
    filled = false(100, 1); filled([3 12]) = true;
    beats = selectBeatFrames(timestamps, 0.1, filled, 5);
    verifyFalse(testCase, any(filled(beats.singleBeatRange)));
    verifyEqual(testCase, numel(beats.singleBeatRange), beats.framesPerBeat);
end

function testShortFileStillAnalysesSingleBeat(testCase)
    timestamps = (0:39) / 100;
    beats = selectBeatFrames(timestamps, 0.1, false(40,1), 5);
    verifyTrue(testCase, beats.isShort);
    verifyTrue(testCase, beats.singleBeatAvailable);
    verifyFalse(testCase, beats.multiBeatAvailable);
end

function testUnwrapInTime(testCase)
    angles = [0.1 0.2; 3.1 3.2; -3.1 -3.0; NaN NaN; -3.0 -2.9];
    unwrapped = unwrapInTime(angles);
    verifyEqual(testCase, unwrapped(3,:), angles(3,:) + 2*pi, 'AbsTol', 1e-12);
    verifyEqual(testCase, unwrapped(5,:), angles(5,:) + 2*pi, 'AbsTol', 1e-12);
    verifyTrue(testCase, all(isnan(unwrapped(4,:))));
end

function testLoadRawCoordinatesWithoutTrailingNewline(testCase)
    file = [tempname, '.txt'];
    fid = fopen(file, 'w'); fprintf(fid, '1,2,3 4,5,6 \n7,8,9 '); fclose(fid);
    cleanup = onCleanup(@() delete(file));
    [x, y, widths, numFrames] = loadRawCoordinates(file, 0.5);
    verifyEqual(testCase, numFrames, 2);
    verifyEqual(testCase, x{1}, [0.5 2]);
    verifyEqual(testCase, y{2}, 4);
    verifyEqual(testCase, widths{1}, [3 6]);
end

function testRegistryCoversResults(testCase)
    % Every field of results must be documented in outputRegistry.
    directory = tempname; mkdir(directory);
    cleanup = onCleanup(@() rmdir(directory, 's'));
    makeSyntheticTrace(directory, 'numFrames', 120);
    config = defaultConfig(); config.makePlots = false;
    results = processFile(directory, config);
    registry = outputRegistry();
    verifyEmpty(testCase, setdiff(fieldnames(results), cellstr(registry.name)));
    verifyEmpty(testCase, setdiff(cellstr(registry.name), fieldnames(results)));
end
