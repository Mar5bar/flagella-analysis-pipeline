function tests = testSynthetic
%TESTSYNTHETIC End-to-end tests on synthetic beats with known properties.
%   Each case in syntheticCases is written to disk, run through processFile
%   and the recovered quantities compared with the ground truth.
    tests = functiontests(localfunctions);
end

function setupOnce(testCase)
    here = fileparts(mfilename('fullpath'));
    addpath(here, fullfile(fileparts(here), 'MATLAB_scripts'));
    root = tempname;
    mkdir(root);
    testCase.TestData.root = root;
    config = defaultConfig();
    config.makePlots = false;
    warning('off', 'computeFlagMask:noSplit');
    cases = syntheticCases();
    for c = cases
        directory = fullfile(root, [c.name '.tif_analysis']);
        truth = makeSyntheticTrace(directory, c.args{:});
        results = processFile(directory, config);
        testCase.TestData.(c.name) = struct('truth', truth, 'results', results);
    end
end

function teardownOnce(testCase)
    rmdir(testCase.TestData.root, 's');
end

function testFrequency(testCase)
    for c = syntheticCases()
        [tc, truth, r, name] = caseData(testCase, c);
        verifyEqual(tc, r.dominantFrequency, truth.frequency, 'RelTol', 0.01, name);
    end
end

function testAutocorrelationPeriod(testCase)
    for c = syntheticCases()
        [tc, truth, r, name] = caseData(testCase, c);
        verifyEqual(tc, r.periodAutocorr, truth.period, 'RelTol', 0.02, name);
    end
end

function testWavelengthAndSpeed(testCase)
    for c = syntheticCases()
        [tc, truth, r, name] = caseData(testCase, c);
        verifyEqual(tc, r.wavelength, truth.wavelength, 'RelTol', 0.08, name);
        verifyEqual(tc, r.waveSpeed, truth.waveSpeed, 'RelTol', 0.08, name);
    end
end

function testAngularAmplitude(testCase)
    for c = syntheticCases()
        [tc, truth, r, name] = caseData(testCase, c);
        % Smoothing of the traced shape lowers the amplitude slightly,
        % most for short wavelengths (synthLong, 15 um: about 7% low).
        verifyEqual(tc, r.dominantAmplitudeMean, truth.angularAmplitude, 'RelTol', 0.08, name);
        % Half-range (max - min)/2 over many frames is biased upwards by
        % noise, so it is checked more loosely than the Fourier amplitude.
        verifyEqual(tc, r.angularAmplitudeAllData, truth.angularAmplitude, 'RelTol', 0.15, name);
        verifyGreaterThanOrEqual(tc, r.angularAmplitudeAllData, 0.97*truth.angularAmplitude, name);
    end
end

function testStaticAngle(testCase)
    for c = syntheticCases()
        [tc, truth, r, name] = caseData(testCase, c);
        verifyEqual(tc, r.meanAngleFromBodyAxis, truth.staticAngle, 'AbsTol', 0.03, name);
    end
end

function testCurvatureAndShear(testCase)
    for c = syntheticCases()
        [tc, truth, r, name] = caseData(testCase, c);
        verifyEqual(tc, r.principalCurvatureMedian, truth.maxCurvature, 'RelTol', 0.15, name);
        verifyEqual(tc, r.principalShearVelocityMedian, truth.shearVelocityAtMaxCurvature, 'RelTol', 0.15, name);
    end
end

function testFlagellumLength(testCase)
    for c = syntheticCases()
        [tc, truth, r, name] = caseData(testCase, c);
        verifyEqual(tc, r.flagellumLength, truth.flagellumLength, 'RelTol', 0.05, name);
    end
end

function testReconstructionIsGood(testCase)
    % A pure single-frequency beat should be reconstructed well. Short
    % recordings leak some of the beat outside the frequency band.
    for c = syntheticCases()
        [tc, truth, r, name] = caseData(testCase, c);
        verifyLessThan(tc, r.reconstructionErrorAngle, 0.35, name);
        verifyLessThan(tc, r.reconstructionErrorXY, 0.1, name);
    end
end

function [tc, truth, results, name] = caseData(testCase, c)
    tc = testCase;
    truth = testCase.TestData.(c.name).truth;
    results = testCase.TestData.(c.name).results;
    name = c.name;
end
