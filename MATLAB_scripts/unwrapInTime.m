function angles = unwrapInTime(angles)
%UNWRAPINTIME Remove 2 pi jumps in tangent angle between frames.
%
%   angles = unwrapInTime(angles)
%
%   Each row (frame) has already been unwrapped along the flagellum. The
%   angle at the base is unwrapped in time, skipping frames without data,
%   and each frame is shifted by the resulting multiple of 2 pi.

    base = angles(:,1);
    valid = ~isnan(base);
    unwrappedBase = base;
    unwrappedBase(valid) = unwrap(base(valid));
    shift = unwrappedBase - base;
    shift(~valid) = 0;
    angles = angles + shift;
end
