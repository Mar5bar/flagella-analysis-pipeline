function [overallError, xFitRotated, yFitRotated, rotations] = computeQualityOfFitXY(x, y, xFit, yFit, arclengths, timestamps)
%COMPUTEQUALITYOFFITXY Error of a fitted beat in (x,y), allowing rotation.
%
%   [overallError, xFitRotated, yFitRotated, rotations] = computeQualityOfFitXY( ...
%       x, y, xFit, yFit, arclengths, timestamps)
%
%   Each frame (row) of the fit is rotated about the origin (the flagellum
%   base) by the angle that minimises the squared distance to the data,
%   integrated over arclength. This angle has the closed form
%
%       rotation = atan2( int (y xFit - x yFit) ds, int (x xFit + y yFit) ds ).
%
%   overallError is the relative L2 error between data and rotated fit
%   over arclength and time (0 is perfect).

    assert(isequal(size(x), size(xFit)), 'Fitted data must be the same shape as the original.')

    rotations = atan2(trapz(arclengths, y.*xFit - x.*yFit, 2), ...
                      trapz(arclengths, x.*xFit + y.*yFit, 2));
    xFitRotated = cos(rotations).*xFit - sin(rotations).*yFit;
    yFitRotated = sin(rotations).*xFit + cos(rotations).*yFit;

    overallError = sqrt( ...
        trapz(timestamps, trapz(arclengths, (x - xFitRotated).^2 + (y - yFitRotated).^2, 2), 1) / ...
        trapz(timestamps, trapz(arclengths, x.^2 + y.^2, 2), 1));
end
