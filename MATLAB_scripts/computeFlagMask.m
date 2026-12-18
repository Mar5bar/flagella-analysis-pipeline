function [flagMask, bodyMask, flagOnRight] = computeFlagMask(widths, widthTolerancePx)
%COMPUTEFLAGMASK Split a traced skeleton into body and flagellum by width.
%
%   [flagMask, bodyMask, flagOnRight] = computeFlagMask(widths, widthTolerancePx)
%
%   widths are the distance-map values along the trace (pixels). The
%   flagellum is taken to be the region of small, roughly constant width.
%   The typical flagellum width is the smaller of the modal widths of the
%   two halves of the trace; points wider than this by more than
%   widthTolerancePx (default 1 pixel) are candidate body points. The body
%   is the largest contiguous block of such points, extended to the nearer
%   end of the trace, and the flagellum is everything else.
%
%   flagOnRight is true if the flagellum follows the body in the trace
%   order (i.e. the trace runs body -> flagellum).

    if nargin < 2
        widthTolerancePx = 1;
    end

    numPoints = numel(widths);
    halfIndex = round(numPoints/2);
    flagellumWidth = min(mode(widths(1:halfIndex)), mode(widths(halfIndex:end)));
    isThin = widths <= flagellumWidth + widthTolerancePx;
    isWide = widths > flagellumWidth + widthTolerancePx;

    % Bridge small gaps in the thin region with a moving-median outlier
    % filter (window 20% of the trace). OR-ing keeps every thin point.
    isThin = isThin | logical(filloutliers(double(isThin), 'nearest', 'movmedian', ...
        max(round(numPoints/5), 1)));

    % The flagellum and body are approximated by the largest contiguous
    % blocks of thin and wide points, respectively.
    thinBlock = largestTrueBlock(isThin);
    bodyMask = largestTrueBlock(isWide);

    % Determine the order of body and flagellum along the trace.
    flagOnRight = median(find(bodyMask)) < median(find(thinBlock));

    % Extend the body to the end of the trace it lies at.
    if flagOnRight
        bodyMask(1 : find(bodyMask, 1, 'first')) = true;
    else
        bodyMask(find(bodyMask, 1, 'last') : end) = true;
    end

    % The body is identified robustly, whereas the thin block can be
    % truncated by wide sections of flagellum, so the flagellum is taken to
    % be everything that is not body.
    flagMask = ~bodyMask;

    if ~any(bodyMask) || ~any(flagMask)
        warning('computeFlagMask:noSplit', ...
            'Unable to distinguish between the body and flagellum.')
    end
end

function blockMask = largestTrueBlock(mask)
%LARGESTTRUEBLOCK Logical mask of the longest run of true values in mask.
    zeroPositions = find(~[0, mask(:)', 0]);
    [~, blockIndex] = max(diff(zeroPositions));
    blockMask = false(size(mask));
    blockMask(zeroPositions(blockIndex) : zeroPositions(blockIndex+1)-2) = true;
end
