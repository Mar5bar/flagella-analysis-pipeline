function cases = syntheticCases()
%SYNTHETICCASES Named parameter sets for makeSyntheticTrace used in testing.
%   Each entry has a name and a cell array of Name,Value arguments.

    cases = struct('name', {}, 'args', {});

    % Clean beat, frequency deliberately between FFT bins.
    cases(end+1) = struct('name', 'synthClean', 'args', {{ ...
        'numFrames', 300, 'frequency', 11.3}});

    % Short recording with an odd number of frames (exercises padding).
    cases(end+1) = struct('name', 'synthShortOdd', 'args', {{ ...
        'numFrames', 101, 'frequency', 12.7, 'wavelength', 30}});

    % Realistic nuisances: failed and truncated frames, rotation, noise,
    % trace written tip-to-body.
    cases(end+1) = struct('name', 'synthGaps', 'args', {{ ...
        'numFrames', 400, 'frequency', 14.2, 'wavelength', 22, ...
        'failedFrames', [40 41 42 150], 'truncatedFrames', 200:203, ...
        'bodyRotationRate', 0.5, 'positionNoisePx', 0.3, 'reverseOrder', true}});

    % Poor tracing at the start, so the analysed range does not begin at
    % frame 1.
    cases(end+1) = struct('name', 'synthLateStart', 'args', {{ ...
        'numFrames', 400, 'frequency', 16.1, 'wavelength', 18, ...
        'failedFrames', [1:3:120, 121:125]}});

    % Long recording (frequency bins narrower than 1 Hz) with a large static
    % angle.
    cases(end+1) = struct('name', 'synthLong', 'args', {{ ...
        'numFrames', 950, 'frequency', 18.4, 'wavelength', 15, ...
        'amplitude', 0.6, 'staticAngle', 0.4}});
end
