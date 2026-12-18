function [period, startFrame, lagFrames] = findPeriod(angles, timestamps)
%FINDPERIOD Beat period from the temporal autocorrelation of the tangent angle.
%
%   [period, startFrame, lagFrames] = findPeriod(angles, timestamps)
%
%   The tangent angle at each arclength has its time-mean removed, the
%   autocorrelations in time at every arclength are summed, and the highest
%   peak at positive lag gives the period, refined below one frame with a
%   spline. lagFrames is the peak lag in whole frames, and startFrame the
%   frame from which one period later the tangent angle changes least.
%   timestamps must be uniformly spaced; only their spacing is used.

    if nargin < 2
        timestamps = linspace(0, 1, size(angles,1));
    end
    timeStep = timestamps(2) - timestamps(1);
    centred = angles - mean(angles, 1);

    autocorrelation = zeros(2*size(angles,1) - 1, 1);
    for column = 1 : size(angles,2)
        [a, lags] = xcorr(centred(:,column));
        autocorrelation = autocorrelation + a;
    end
    positive = lags > 0;
    autocorrelation = autocorrelation(positive);
    lags = lags(positive);

    [~, lagFrames] = findpeaks(autocorrelation, lags, 'NPeaks', 1, 'SortStr', 'descend');
    if isempty(lagFrames)
        lagFrames = NaN;
        period = NaN;
        startFrame = NaN;
        return
    end

    % Refine the peak location with a spline through the autocorrelation
    % near the peak.
    near = abs(lags - lagFrames) <= 3;
    fineLags = linspace(min(lags(near)), max(lags(near)), 200);
    fineAutocorrelation = spline(lags(near), autocorrelation(near), fineLags);
    [~, peak] = max(fineAutocorrelation);
    period = fineLags(peak) * timeStep;

    % Start of the period over which the tangent angle changes least.
    change = angles(1:end-lagFrames, :) - angles(lagFrames+1:end, :);
    [~, startFrame] = min(max(abs(change), [], 2));
end
