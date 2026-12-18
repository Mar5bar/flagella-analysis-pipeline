function angles = fillBadFrames(angles, badFrameMask)
%FILLBADFRAMES Replace bad frames by interpolation of the tangent angle in time.
%
%   angles = fillBadFrames(angles, badFrameMask)
%
%   angles has one row per frame. The rows marked by badFrameMask are
%   discarded and every missing value is filled by shape-preserving
%   (pchip) interpolation in time at each arclength. Interpolating the
%   angle, rather than x and y, keeps the filled flagellum at its full
%   length. The angles should first be made continuous in time
%   (unwrapInTime).

    angles(badFrameMask,:) = NaN;
    angles = fillmissing(angles, 'pchip', 1);
end
