function beat = analyseSingleBeat(angles, arclengths, angleRate, frameRange, smoothingParam)
%ANALYSESINGLEBEAT Curvature extremes and shear velocities over one beat.
%
%   beat = analyseSingleBeat(angles, arclengths, angleRate, frameRange, smoothingParam)
%
%   angles and angleRate (d angle / dt, computed over all frames) have one
%   row per frame. In each frame of frameRange, a smoothing spline (Curve
%   Fitting Toolbox csaps, smoothing parameter smoothingParam) is fitted to the
%   tangent angle and differentiated to give the curvature. The largest
%   positive and negative curvatures over the beat are found; the shear
%   velocity at each is |d angle / dt| at that arclength and frame. The
%   principal bend is the one with the larger absolute curvature, the
%   reverse bend the other.

    numBeatFrames = numel(frameRange);
    beat.smoothedAngles = NaN(numBeatFrames, size(angles,2));
    beat.curvatures = NaN(numBeatFrames, size(angles,2));

    for row = 1 : numBeatFrames
        frame = frameRange(row);
        hasData = ~isnan(angles(frame,:));
        if nnz(hasData) < 4
            continue
        end
        % csaps is the cubic smoothing spline used by fit(..., 'smoothingspline'),
        % without fit's costly goodness-of-fit statistics.
        smoothed = csaps(arclengths(hasData), double(angles(frame,hasData)), smoothingParam, arclengths);
        beat.smoothedAngles(row,:) = smoothed;
        beat.curvatures(row,:) = gradient(smoothed, arclengths);
        beat.curvatures(row, ~hasData) = NaN;
    end

    beat.meanCurvature = mean(beat.curvatures(:), 'omitnan');
    beat.medianCurvature = median(beat.curvatures(:), 'omitnan');
    [beat.maxCurvature, maxIndex] = max(beat.curvatures(:));
    [maxRow, maxColumn] = ind2sub(size(beat.curvatures), maxIndex);
    [beat.minCurvature, minIndex] = min(beat.curvatures(:));
    [minRow, minColumn] = ind2sub(size(beat.curvatures), minIndex);

    beat.shearVelocityAtMaxCurvature = abs(angleRate(frameRange(maxRow), maxColumn));
    beat.shearVelocityAtMinCurvature = abs(angleRate(frameRange(minRow), minColumn));

    if abs(beat.maxCurvature) >= abs(beat.minCurvature)
        beat.principalCurvature = abs(beat.maxCurvature);
        beat.principalShearVelocity = beat.shearVelocityAtMaxCurvature;
        beat.reverseCurvature = abs(beat.minCurvature);
        beat.reverseShearVelocity = beat.shearVelocityAtMinCurvature;
    else
        beat.principalCurvature = abs(beat.minCurvature);
        beat.principalShearVelocity = beat.shearVelocityAtMinCurvature;
        beat.reverseCurvature = abs(beat.maxCurvature);
        beat.reverseShearVelocity = beat.shearVelocityAtMaxCurvature;
    end
end
