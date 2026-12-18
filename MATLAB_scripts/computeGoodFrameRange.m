function [frameRange, tooManyFilled, filledFrameMask] = computeGoodFrameRange(badFrameMask, bridgeFrames, maxFilledFraction)
%COMPUTEGOODFRAMERANGE Longest run of good frames, allowing short gaps.
%
%   [frameRange, tooManyFilled, filledFrameMask] = computeGoodFrameRange( ...
%       badFrameMask, bridgeFrames, maxFilledFraction)
%
%   A bad frame is bridged (to be filled in by interpolation) if there is a
%   good frame within bridgeFrames frames on both sides of it. The longest
%   contiguous run of good and bridged frames is returned as frameRange.
%   tooManyFilled is true if more than maxFilledFraction of the frames in
%   the range are bridged. filledFrameMask marks the bridged frames.

    if nargin < 2
        bridgeFrames = 2;
    end
    if nargin < 3
        maxFilledFraction = 0.2;
    end

    isGood = ~badFrameMask(:);
    numFrames = numel(isGood);

    isBridged = false(numFrames, 1);
    for frame = 1 : numFrames
        isBridged(frame) = any(isGood(max(1, frame-bridgeFrames) : frame)) && ...
                           any(isGood(frame : min(numFrames, frame+bridgeFrames)));
    end
    filledFrameMask = xor(isGood, isBridged);
    isUsable = isGood | isBridged;

    % Longest contiguous block of usable frames.
    zeroPositions = find(~[0; isUsable; 0]);
    [~, blockIndex] = max(diff(zeroPositions));
    frameRange = zeroPositions(blockIndex) : zeroPositions(blockIndex+1)-2;

    tooManyFilled = sum(filledFrameMask(frameRange)) > maxFilledFraction * numel(frameRange);
end
