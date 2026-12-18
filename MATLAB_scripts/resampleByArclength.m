function [X, Y] = resampleByArclength(x, y, arclength, sampleArclengths)
%RESAMPLEBYARCLENGTH Resample every frame at common arclengths.
%
%   [X, Y] = resampleByArclength(x, y, arclength, sampleArclengths)
%
%   x, y, arclength are cell arrays (one cell per frame). Returns matrices
%   with one row per frame and one column per sample arclength, with NaN
%   wherever a frame does not reach that arclength or has no usable data.

    numFrames = numel(x);
    numSamples = numel(sampleArclengths);
    X = NaN(numFrames, numSamples);
    Y = NaN(numFrames, numSamples);

    for frame = 1 : numFrames
        if sum(~isnan(x{frame})) > 1 && sum(~isnan(y{frame})) > 1
            X(frame,:) = interp1(arclength{frame}, x{frame}, sampleArclengths, 'linear', NaN);
            Y(frame,:) = interp1(arclength{frame}, y{frame}, sampleArclengths, 'linear', NaN);
        end
    end
end
