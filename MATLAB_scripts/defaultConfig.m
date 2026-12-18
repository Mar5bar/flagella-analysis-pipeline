function config = defaultConfig()
%DEFAULTCONFIG Default analysis parameters for processFile.
%   config = defaultConfig() returns a struct holding every tunable
%   parameter of the waveform analysis. Edit a copy and pass it to
%   processFile or batchProcess rather than changing values in the code.

    %% Acquisition.
    config.frameRate = 200;                 % Frames per second (Hz).
    config.spatialScale = 0.065;            % Micrometres per pixel.
    config.coordinateFile = 'rawcoordinates.txt';

    %% Flagellum isolation (per frame).
    % Trace points whose distance-map width exceeds the typical flagellum
    % width by more than this many pixels are treated as body.
    config.flagellumWidthTolerancePx = 1;
    % Expected root-mean-square error of the traced skeleton position, in
    % pixels. The traced x(s) and y(s) are each smoothed by a spline that
    % may depart from the trace by up to this much (RMS). Too large a value
    % flattens the beat (lower amplitude and curvature, longer wavelength,
    % shorter flagellum); too small a value lets pixel noise through into
    % curvature. Tests on synthetic beats rasterised to pixels give
    % accurate results for 0.5-1.5. The original pipeline used the
    % equivalent of sqrt(0.2)/spatialScale, about 7 pixels at 0.065 um/px,
    % which substantially distorts the shape.
    config.positionNoisePx = 1;
    % Order of the smoothing spline: 2 (cubic, as originally used) or 3
    % (quintic). The cubic spline forces zero curvature at the ends of the
    % flagellum, biasing the tangent angle near the base.
    config.positionSplineOrder = 3;

    %% Frame quality and selection.
    % A frame is bad if its flagellum (or whole trace) is shorter than this
    % fraction of the estimated full length. All frames are truncated to
    % this fraction of the flagellum length for analysis.
    config.minLengthFraction = 0.9;
    % Window, as a fraction of the number of frames, of the moving mean
    % used to estimate the full flagellum and trace lengths.
    config.lengthWindowFraction = 0.1;
    % Bad frames within this many frames of good frames on both sides are
    % filled in by interpolation in time.
    config.gapBridgeFrames = 2;
    % Flag the file as bad if more than this fraction of the analysed
    % frames had to be filled in.
    config.maxFilledFraction = 0.2;
    % Flag the file as bad if fewer than this many frames are analysed.
    config.minAnalysedFrames = 30;

    %% Resampling and smoothing along the flagellum.
    config.numArclengthSamples = 200;
    % Tolerance of the smoothing spline fitted to the tangent angle in each
    % frame, as a multiple of the arclength spacing (rad^2).
    config.angleSmoothingToleranceFactor = 0.01;

    %% Spectral analysis.
    % Half-width of the band of frequencies grouped together when measuring
    % the amplitude of a frequency (Hz).
    config.bandHalfWidthHz = 1;
    % Slowest frequency accepted as the beat frequency (Hz). Slower
    % components (drift, slow rotation, tracking jitter) can otherwise
    % outweigh the beat.
    config.minBeatFrequencyHz = 2;
    % Fraction of the analysed flagellum, at each end, excluded when fitting
    % the travelling wave (wavenumber, wavelength, wave speed) and when
    % taking the maximum of angular amplitude along the flagellum. The
    % tangent angle is least accurate near the base and the truncated tip
    % (base detection and smoothing end effects), which otherwise inflates
    % these measures. Profiles along the flagellum are reported in full.
    config.endMargin = 0.1;
    % The beat frequencies from the spectrum and from autocorrelation are
    % flagged as disagreeing (frequenciesAgree = false) if they differ by
    % more than this fraction.
    config.frequencyAgreementTolerance = 0.1;

    %% Single-beat analysis.
    % Number of beats used for the "multiple beats" amplitude measures.
    config.numBeatsLong = 5;
    % Smoothing parameter of the spline fitted to the tangent angle before
    % computing curvature within a single beat (Curve Fitting Toolbox).
    config.curvatureSmoothingParam = 0.999;

    %% Body axis.
    % If greater than 1, the body-axis direction (from which tangent angles
    % are measured) is smoothed with a moving median over this many
    % frames, reducing frame-to-frame jitter in its estimate. 0 measures
    % each frame from its own body axis.
    config.bodyAxisSmoothingFrames = 0;

    %% Output.
    config.makePlots = true;
end
