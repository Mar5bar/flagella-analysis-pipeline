function [rSquared, slope, intercept] = phaseLinearity(arclengths, phase)
%PHASELINEARITY Linear least-squares fit of phase against arclength.
%
%   [rSquared, slope, intercept] = phaseLinearity(arclengths, phase)
%
%   rSquared is the coefficient of determination of the fit (1 if the phase
%   is constant). slope is in rad per unit arclength.

    designMatrix = [ones(numel(arclengths),1), arclengths(:)];
    phase = phase(:);
    coefficients = designMatrix \ phase;
    predicted = designMatrix * coefficients;
    rSquared = 1 - sum((phase - predicted).^2) / sum((phase - mean(phase)).^2);
    if all(phase == mean(phase))
        rSquared = 1;
    end
    intercept = coefficients(1);
    slope = coefficients(2);
end
