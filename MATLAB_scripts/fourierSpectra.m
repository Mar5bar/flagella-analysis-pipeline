function [complexSpectrum, amplitudeSpectrum, frequencies] = fourierSpectra(data, sampleRate)
%FOURIERSPECTRA Temporal Fourier transform of each column of data.
%
%   [complexSpectrum, amplitudeSpectrum, frequencies] = fourierSpectra(data, sampleRate)
%
%   data has one row per time point (N rows). complexSpectrum is the FFT
%   along dimension 1 (N rows). amplitudeSpectrum is the one-sided
%   amplitude spectrum at the non-negative frequencies (Hz) 0, fs/N, ...,
%   floor(N/2) fs/N: a component A cos(2 pi f t + phi) at a bin frequency
%   appears with amplitude A, and the zero-frequency entry is the mean.
%   Odd and even N are both handled without padding.

    if nargin < 2
        sampleRate = 1;
    end

    numSamples = size(data, 1);
    numOneSided = floor(numSamples/2) + 1;
    frequencies = sampleRate * (0:numOneSided-1) / numSamples;

    complexSpectrum = fft(data, [], 1);

    amplitudeSpectrum = abs(complexSpectrum(1:numOneSided, :)) / numSamples;
    % Double every bin with a distinct negative-frequency partner: all but
    % zero, and the Nyquist bin when N is even.
    doubled = 2 : numOneSided - (mod(numSamples,2) == 0);
    amplitudeSpectrum(doubled, :) = 2 * amplitudeSpectrum(doubled, :);
end
