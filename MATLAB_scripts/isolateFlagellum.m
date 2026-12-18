function frames = isolateFlagellum(x, y, widths, config)
%ISOLATEFLAGELLUM Extract, smooth and align the flagellum in every frame.
%
%   frames = isolateFlagellum(x, y, widths, config)
%
%   x, y, widths are cell arrays from loadRawCoordinates. For each frame
%   the body and flagellum are separated by width, the flagellum is ordered
%   base-to-tip, smoothed with a spline in arclength, translated so that
%   its base is at the origin, and rotated so that the body axis (from the
%   body centroid to the flagellum base) points along +x.
%
%   Returns a struct with fields
%     x, y                  cell arrays of aligned flagellum coordinates (um)
%     arclength             cell array of arclengths along each flagellum (um)
%     flagellumLength       flagellum length in each frame (um)
%     traceLength           length of the whole raw trace in each frame (um)
%     bodyAxisAngle         lab-frame angle of the body axis in each frame (rad)

    numFrames = numel(x);
    frames.x = cell(numFrames, 1);
    frames.y = cell(numFrames, 1);
    frames.arclength = cell(numFrames, 1);
    frames.flagellumLength = zeros(numFrames, 1);
    frames.traceLength = zeros(numFrames, 1);
    frames.bodyAxisAngle = zeros(numFrames, 1);

    for frame = 1 : numFrames
        xFrame = x{frame};
        yFrame = y{frame};

        % Length of the whole trace, body included.
        frames.traceLength(frame) = polylineLength(xFrame, yFrame);

        if isempty(xFrame)
            % Nothing traced in this frame.
            frames.x{frame} = NaN;
            frames.y{frame} = NaN;
            frames.arclength{frame} = 0;
            frames.bodyAxisAngle(frame) = NaN;
            continue
        end

        [flagMask, bodyMask, flagOnRight] = computeFlagMask(widths{frame}, ...
            config.flagellumWidthTolerancePx);
        bodyCentroid = [mean(xFrame(bodyMask)), mean(yFrame(bodyMask))];

        % Keep the flagellum, ordered from base to tip.
        xFlag = xFrame(flagMask);
        yFlag = yFrame(flagMask);
        if ~flagOnRight
            xFlag = fliplr(xFlag);
            yFlag = fliplr(yFlag);
        end

        % Smooth in space with a smoothing spline in arclength.
        s = cumulativeArclength(xFlag, yFlag);
        if numel(xFlag) > 1
            % spaps bounds int (x - x_smooth)^2 ds, so an RMS error of
            % positionNoisePx pixels gives this tolerance.
            tolerance = (config.positionNoisePx * config.spatialScale)^2 * max(s);
            [~, xFlag] = spaps(s, xFlag, tolerance, [], config.positionSplineOrder);
            [~, yFlag] = spaps(s, yFlag, tolerance, [], config.positionSplineOrder);
        end

        % Put the base at the origin and align the body axis with +x.
        base = [xFlag(1), yFlag(1)];
        bodyAxis = base - bodyCentroid;
        bodyAxisAngle = atan2(bodyAxis(2), bodyAxis(1));
        [xFlag, yFlag] = rotateCoords(xFlag - base(1), yFlag - base(2), -bodyAxisAngle);

        s = cumulativeArclength(xFlag, yFlag);
        frames.x{frame} = xFlag;
        frames.y{frame} = yFlag;
        frames.arclength{frame} = s;
        frames.flagellumLength(frame) = s(end);
        frames.bodyAxisAngle(frame) = bodyAxisAngle;
    end
end

function s = cumulativeArclength(x, y)
%CUMULATIVEARCLENGTH Arclength along a polyline, starting from zero.
    s = [0, cumsum((sum(diff([x(:), y(:)], 1, 1).^2, 2)).^0.5)'];
end

function L = polylineLength(x, y)
%POLYLINELENGTH Total length of a polyline.
    L = sum((sum(diff([x(:), y(:)], 1, 1).^2, 2)).^0.5);
end
