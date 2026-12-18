function spectrum = analyseSpectrum(angles, arclengths, timestamps, config)
%ANALYSESPECTRUM Fourier analysis of the tangent angle in time.
%
%   spectrum = analyseSpectrum(angles, arclengths, timestamps, config)
%
%   angles has one row per frame and one column per arclength.
%
%   1. The temporal amplitude spectrum is computed at every arclength.
%   2. Power (squared amplitude) is summed over a band of +-bandHalfWidthHz
%      (at least one bin either side) around each frequency, so that a
%      beat whose frequency falls between FFT bins is counted in full; the
%      band amplitude is the square root of the band power (by Parseval,
%      this recovers the amplitude of a sinusoid).
%   3. The dominant bin is the one with the largest band power integrated
%      over the flagellum, among frequencies of at least
%      config.minBeatFrequencyHz and outside the static band.
%   4. The dominant frequency is refined below the bin spacing by a
%      least-squares single-frequency fit (refineFrequency).
%   5. The amplitude at each arclength is the band amplitude of the
%      dominant bin, and the phase is that of the dominant bin.
%   Steps 3-4 are repeated on the proximal, central and distal thirds.

    frameRate = config.frameRate;
    [spectrum.complexSpectrum, spectrum.amplitudeSpectrum, spectrum.frequencies] = ...
        fourierSpectra(angles, frameRate);
    frequencies = spectrum.frequencies;
    spectrum.frequencyBinWidth = frequencies(2) - frequencies(1);
    spectrum.bandHalfWidthHz = config.bandHalfWidthHz;
    halfWidth = max(1, floor(config.bandHalfWidthHz / spectrum.frequencyBinWidth));
    spectrum.bandHalfWidthBins = halfWidth;

    % Band power and amplitude about each frequency.
    power = spectrum.amplitudeSpectrum.^2;
    bandPower = movsum(power, 2*halfWidth + 1, 1);
    spectrum.bandAmplitudeSpectrum = sqrt(bandPower);

    % Regions of the flagellum.
    maxArclength = max(arclengths);
    masks.proximal = arclengths < maxArclength/3;
    masks.distal = arclengths >= 2*maxArclength/3;
    masks.central = ~(masks.proximal | masks.distal);
    spectrum.regionMasks = masks;

    spectrum.integratedAmplitudeSpectrum = trapz(arclengths, spectrum.amplitudeSpectrum, 2);
    spectrum.integratedBandPower = trapz(arclengths, bandPower, 2);

    % Candidate beat frequencies: outside the static band and not too slow.
    isCandidate = (1:numel(frequencies))' > halfWidth + 1 & ...
                  frequencies(:) >= config.minBeatFrequencyHz;
    assert(any(isCandidate), 'analyseSpectrum:noCandidates', ...
        'No frequencies above %g Hz: the recording is too short.', config.minBeatFrequencyHz);

    % Dominant frequency over the whole flagellum.
    spectrum.dominantIndex = peakIndex(spectrum.integratedBandPower, isCandidate);
    spectrum.dominantFrequencyBin = frequencies(spectrum.dominantIndex);
    spectrum.dominantFrequency = refineFrequency(angles, timestamps, ...
        spectrum.dominantFrequencyBin, spectrum.frequencyBinWidth);

    % And over each third.
    for region = ["proximal", "central", "distal"]
        mask = masks.(region);
        regionPower = trapz(arclengths(mask), bandPower(:,mask), 2);
        index = peakIndex(regionPower, isCandidate);
        spectrum.dominantFrequencyByRegion.(region) = refineFrequency(angles(:,mask), ...
            timestamps, frequencies(index), spectrum.frequencyBinWidth);
    end

    % Amplitude and phase along the flagellum at the beat frequency. The
    % amplitude is the band amplitude (square root of the power within
    % +-bandHalfWidthBins of the dominant bin), which counts the beat in
    % full even if its frequency lies between bins or drifts slightly
    % during the recording. The phase is that of the dominant bin.
    spectrum.dominantAmplitudeProfile = spectrum.bandAmplitudeSpectrum(spectrum.dominantIndex, :);
    spectrum.dominantPhaseProfile = unwrap(angle(spectrum.complexSpectrum(spectrum.dominantIndex, :)));
    spectrum.staticAngleProfile = mean(angles, 1);

    spectrum.dominantAmplitudeIntegrated = trapz(arclengths, spectrum.dominantAmplitudeProfile);
    spectrum.staticAngleIntegrated = trapz(arclengths, spectrum.staticAngleProfile);

    % Dominance: fraction of the non-static power (temporal variance of the
    % tangent angle) lying in the dominant band.
    nonStaticPower = sum(trapz(arclengths, power(2:end,:), 2));
    spectrum.dominance = spectrum.integratedBandPower(spectrum.dominantIndex) / nonStaticPower;
end

function index = peakIndex(values, isCandidate)
%PEAKINDEX Index of the largest value among the candidates.
    values(~isCandidate) = -Inf;
    [~, index] = max(values);
end
