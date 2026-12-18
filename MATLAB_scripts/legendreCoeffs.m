function coeffs = legendreCoeffs(data)
%LEGENDRECOEFFS Coefficients of shifted Legendre polynomials P0, P1, P2.
%
%   coeffs = legendreCoeffs(data)
%
%   data are values at equally spaced points on [0,1], endpoints included.
%   Returns the 1x3 projection coefficients onto the shifted Legendre
%   polynomials (see legendrePolys), starting with the mean.

    data = data(:);
    normalisation = [1, 3, 5];   % 2n+1, the inverse squared norms on [0,1].
    s = linspace(0, 1, numel(data))';
    coeffs = normalisation .* trapz(s, data .* legendrePolys(s));
end
