function truth = makeSyntheticTrace(outDir, opts)
%MAKESYNTHETICTRACE Write a synthetic rawcoordinates.txt with a known beat.
%
%   truth = makeSyntheticTrace(outDir, Name=Value, ...)
%
%   Generates a cell made of a straight body followed by a flagellum whose
%   tangent angle, measured from the body axis, is the travelling wave
%
%       theta(s,t) = staticAngle + amplitude * cos(2*pi*frequency*t - k*s),
%
%   with k = 2*pi/wavelength. Each frame is rasterised to an 8-connected
%   pixel path and written in the same "x,y,width " format as
%   Flagellum_Phase_TraceRawCoords.ijm, so that the full MATLAB pipeline can
%   be run on it and the recovered quantities compared with the returned
%   ground truth.

    arguments
        outDir (1,:) char
        opts.frameRate (1,1) double = 200            % Hz
        opts.numFrames (1,1) double = 300
        opts.spatialScale (1,1) double = 0.065       % um per pixel
        opts.frequency (1,1) double = 11.3           % Hz
        opts.wavelength (1,1) double = 25            % um
        opts.amplitude (1,1) double = 0.8            % rad
        opts.staticAngle (1,1) double = 0.1          % rad
        opts.flagellumLength (1,1) double = 20       % um
        opts.bodyLength (1,1) double = 10            % um
        opts.bodyWidthPx (1,1) double = 8            % max distance-map value in the body
        opts.flagellumWidthPx (1,1) double = 1       % distance-map value on the flagellum
        opts.positionNoisePx (1,1) double = 0        % s.d. of noise added before rasterising
        opts.bodyRotationRate (1,1) double = 0       % rad/s, rigid rotation of the whole cell
        opts.failedFrames (1,:) double = []          % frames whose trace failed (single point)
        opts.truncatedFrames (1,:) double = []       % frames traced to only 60% of the flagellum
        opts.reverseOrder (1,1) logical = false      % write the trace tip-to-body
        opts.seed (1,1) double = 1
    end

    rng(opts.seed);
    if ~isfolder(outDir)
        mkdir(outDir);
    end

    pxPerUm = 1 / opts.spatialScale;
    k = 2*pi / opts.wavelength;
    omega = 2*pi * opts.frequency;
    basePx = [600, 600];         % Flagellum base position in pixels.
    stepPx = 0.3;                 % Sampling of the continuous curve before rasterising.

    fid = fopen(fullfile(outDir, 'rawcoordinates.txt'), 'w');
    cleanup = onCleanup(@() fclose(fid));

    for frame = 1 : opts.numFrames
        t = (frame - 1) / opts.frameRate;

        if ismember(frame, opts.failedFrames)
            fprintf(fid, '%d,%d,%d \n', basePx(1), basePx(2), 0);
            continue
        end

        bodyAxisAngle = opts.bodyRotationRate * t;
        bodyDir = [cos(bodyAxisAngle), sin(bodyAxisAngle)];

        % Body: posterior end to the flagellum base, along the body axis.
        bodyU = (0 : stepPx : opts.bodyLength*pxPerUm)';
        bodyXY = basePx - (opts.bodyLength*pxPerUm - bodyU) .* bodyDir;
        bodyFrac = bodyU / bodyU(end);
        bodyW = 3 + (opts.bodyWidthPx - 3) * sin(pi*bodyFrac).^0.3;

        % Flagellum: integrate the tangent angle from the base.
        flagLength = opts.flagellumLength;
        if ismember(frame, opts.truncatedFrames)
            flagLength = 0.6 * flagLength;
        end
        s = (0 : stepPx*opts.spatialScale : flagLength)';
        psi = bodyAxisAngle + opts.staticAngle + opts.amplitude * cos(omega*t - k*s);
        flagXY = basePx + pxPerUm * cumtrapz(s, [cos(psi), sin(psi)]);
        flagW = opts.flagellumWidthPx + zeros(size(s));

        xy = [bodyXY; flagXY(2:end,:)];
        w = [bodyW; flagW(2:end)];
        xy = xy + opts.positionNoisePx * randn(size(xy));

        % Rasterise, drop consecutive duplicate pixels, then thin to an
        % 8-connected path (as a skeleton is) by dropping any pixel whose
        % neighbours either side are already 8-connected.
        px = round(xy);
        keep = [true; any(diff(px,1,1) ~= 0, 2)];
        px = px(keep,:);
        w = round(w(keep));
        keep = true(size(px,1), 1);
        previous = 1;
        for i = 2 : size(px,1) - 1
            if max(abs(px(i+1,:) - px(previous,:))) <= 1
                keep(i) = false;
            else
                previous = i;
            end
        end
        px = px(keep,:);
        w = w(keep);

        if opts.reverseOrder
            px = flipud(px);
            w = flipud(w);
        end

        fprintf(fid, '%d,%d,%d ', [px, w]');
        fprintf(fid, '\n');
    end

    truth = struct( ...
        'frequency', opts.frequency, ...
        'period', 1/opts.frequency, ...
        'wavelength', opts.wavelength, ...
        'wavenumber', k, ...
        'waveSpeed', opts.frequency * opts.wavelength, ...
        'angularAmplitude', opts.amplitude, ...
        'staticAngle', opts.staticAngle, ...
        'maxCurvature', opts.amplitude * k, ...
        'shearVelocityAtMaxCurvature', opts.amplitude * omega, ...
        'flagellumLength', opts.flagellumLength, ...
        'options', opts);
end
