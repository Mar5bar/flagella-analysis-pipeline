function angles = tangentAngles(X, Y, arclengths)
%TANGENTANGLES Tangent angle of each frame (row) as a function of arclength.
%
%   angles = tangentAngles(X, Y, arclengths)
%
%   X, Y have one row per frame and one column per arclength. The angle is
%   measured anticlockwise from +x and unwrapped along the flagellum.

    % gradient(F, hx, hy) differentiates along columns (dimension 2) with
    % spacing hx, so these are derivatives with respect to arclength.
    angles = atan2(gradient(Y, arclengths, 1), gradient(X, arclengths, 1));
    angles = unwrap(angles, [], 2);
end
