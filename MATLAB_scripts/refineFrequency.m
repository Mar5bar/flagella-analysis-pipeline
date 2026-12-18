function frequency = refineFrequency(angles, timestamps, initialFrequency, searchHalfWidth)
%REFINEFREQUENCY Locate a spectral peak more precisely than the FFT bin spacing.
%
%   frequency = refineFrequency(angles, timestamps, initialFrequency, searchHalfWidth)
%
%   Finds the frequency f in initialFrequency +- searchHalfWidth (typically
%   one FFT bin) for which a single sinusoid at f, fitted by least squares
%   at every arclength, explains the most variance
%   of the tangent angle in total. This is the least-squares estimate of
%   the beat frequency and is not limited to multiples of fs/N.

    t = timestamps(:) - timestamps(1);
    lower = max(initialFrequency - searchHalfWidth, eps);
    upper = initialFrequency + searchHalfWidth;
    options = optimset('TolX', 1e-6 * initialFrequency, 'Display', 'off');
    frequency = fminbnd(@(f) residual(f, t, angles), lower, upper, options);
end

function r = residual(f, t, angles)
%RESIDUAL Sum of squared residuals of the single-frequency fit at f.
    design = [ones(numel(t),1), cos(2*pi*f*t), sin(2*pi*f*t)];
    misfit = angles - design * (design \ angles);
    r = sum(misfit(:).^2);
end
