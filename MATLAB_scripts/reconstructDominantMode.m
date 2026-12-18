function anglesReconstructed = reconstructDominantMode(spectrum)
%RECONSTRUCTDOMINANTMODE Tangent angles keeping only the mean and the beat band.
%
%   anglesReconstructed = reconstructDominantMode(spectrum)
%
%   Zeroes every Fourier coefficient except the static band (zero
%   frequency and the bandHalfWidthBins lowest bins) and the band of
%   +-bandHalfWidthBins around the dominant bin, together with their
%   negative-frequency partners, and inverts the transform. Using a band,
%   rather than a single frequency, allows for the slow drift in beat
%   frequency seen in real recordings.

    numSamples = size(spectrum.complexSpectrum, 1);
    halfWidth = spectrum.bandHalfWidthBins;
    dominant = spectrum.dominantIndex;

    % Positive-frequency rows to keep (row k holds frequency (k-1) fs/N).
    positiveRows = [1, 2:(halfWidth+1), dominant + (-halfWidth:halfWidth)];
    positiveRows = positiveRows(positiveRows >= 1 & positiveRows <= floor(numSamples/2) + 1);
    % Row k's conjugate partner is row N + 2 - k (row 1 is its own).
    partnerRows = numSamples + 2 - positiveRows(positiveRows > 1);
    keepRows = unique([positiveRows, partnerRows]);

    reducedSpectrum = zeros(size(spectrum.complexSpectrum));
    reducedSpectrum(keepRows,:) = spectrum.complexSpectrum(keepRows,:);
    anglesReconstructed = ifft(reducedSpectrum, [], 1, 'symmetric');
end
