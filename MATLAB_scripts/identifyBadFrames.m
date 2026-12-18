function [badFrameMask, flagellumLength, cellLength] = identifyBadFrames(flagellumLengthPerFrame, traceLengthPerFrame, config)
%IDENTIFYBADFRAMES Flag frames in which the flagellum was not fully traced.
%
%   [badFrameMask, flagellumLength, cellLength] = identifyBadFrames( ...
%       flagellumLengthPerFrame, traceLengthPerFrame, config)
%
%   The full flagellum (and whole-cell trace) length is estimated as the
%   largest moving mean of the per-frame lengths, using a window of
%   config.lengthWindowFraction of the frames. A frame is bad if either its
%   flagellum or its whole trace is shorter than config.minLengthFraction of
%   the corresponding estimate, or if its flagellum could not be measured.

    numFrames = numel(flagellumLengthPerFrame);
    window = max(1, round(numFrames * config.lengthWindowFraction));

    cellLength = max(movmean(traceLengthPerFrame, window, 'omitnan'));
    flagellumLength = max(movmean(flagellumLengthPerFrame, window, 'omitnan'));

    badFrameMask = flagellumLengthPerFrame < config.minLengthFraction * flagellumLength ...
                 | traceLengthPerFrame < config.minLengthFraction * cellLength ...
                 | isnan(flagellumLengthPerFrame) | isnan(traceLengthPerFrame);
end
