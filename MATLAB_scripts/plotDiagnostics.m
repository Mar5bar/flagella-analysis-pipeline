function plotDiagnostics(outputDir, results, data)
%PLOTDIAGNOSTICS Save the diagnostic figures for one analysed file.
%
%   plotDiagnostics(outputDir, results, data)
%
%   results and data are as returned by processFile. Figures are drawn
%   off-screen and saved as .png files in outputDir.

    fig = figure('Visible', 'off');
    cleanup = onCleanup(@() close(fig));
    s = data.arclengths;
    sLabel = 'Arclength ($\mu$m)';

    %% Lengths over time.
    clf(fig)
    plot(data.flagellumLengthPerFrame)
    yline(results.flagellumLength, '--', 'Estimated length', 'FontSize', 18)
    yline(results.analysedLength, '-', 'Truncated length', 'FontSize', 18)
    ylim([0, 1.1*max([ylim, results.flagellumLength])])
    style('Frame', 'Flagellum length ($\mu$m)')
    saveFigure('flagLengthOverTime')

    clf(fig)
    plot(data.traceLengthPerFrame)
    ylim([0, 1.1*max(ylim)])
    style('Frame', 'Whole trace length ($\mu$m)')
    saveFigure('wholeTraceLengthOverTime')

    %% Waveforms.
    clf(fig)
    plotWaveform(data.x, data.y);
    xLimits = xlim; yLimits = ylim;
    style('$x$ ($\mu$m)', '$y$ ($\mu$m)')
    saveFigure('beat')

    clf(fig)
    plotWaveform(data.xAllFrames, data.yAllFrames);
    xlim(xLimits), ylim(yLimits)
    style('$x$ ($\mu$m)', '$y$ ($\mu$m)')
    saveFigure('beatIncBadData')

    clf(fig)
    plotWaveform(data.xReconstructed, data.yReconstructed);
    xlim(xLimits), ylim(yLimits)
    style('$x$ ($\mu$m)', '$y$ ($\mu$m)')
    saveFigure('reconstructedFromDomFreqBeat')

    sideBySide(data.xReconstructed, data.yReconstructed, 'Reconstructed')
    saveFigure('beatVsReconstructedFromDomFreqBeat')

    sideBySide(data.xReconstructedRotated, data.yReconstructedRotated, ...
        {'Reconstructed (optimally rotated)', sprintf('Error: %.3g', results.reconstructionErrorXY)})
    saveFigure('beatVsReconstructedFromDomFreqBeatOptimallyRotated')

    clf(fig)
    plotWaveform(data.x(data.singleBeatRange,:), data.y(data.singleBeatRange,:));
    xlim(xLimits), ylim(yLimits)
    style('$x$ ($\mu$m)', '$y$ ($\mu$m)')
    saveFigure('singlePeriodBeat')

    clf(fig)
    plot(s, data.angles(data.singleBeatRange,:)')
    style(sLabel, 'Tangent angle (rad)')
    saveFigure('singlePeriodShearAngle')

    %% Dominant-frequency profiles and spectra.
    clf(fig)
    plot(s, results.dominantPhaseProfile, 'Color', 'black')
    style(sLabel, 'Phase (rad)')
    saveFigure('fourierPhaseAlongArclength')

    clf(fig)
    plot(s, results.dominantAmplitudeProfile, 'Color', 'black')
    style(sLabel, 'Band amplitude (rad)')
    saveFigure('fourierAmplitudeAlongArclength')

    clf(fig)
    plot(data.frequencies, data.integratedAmplitudeSpectrum, 'Color', 'black')
    xline(results.dominantFrequency)
    style('Frequency (Hz)', 'Integrated amplitude (rad $\mu$m)')
    saveFigure('summedAmplitudeSpectrum')

    clf(fig)
    [frequencyMesh, arclengthMesh] = meshgrid(data.frequencies, s);
    surf(frequencyMesh, arclengthMesh, data.amplitudeSpectrum', 'LineStyle', 'none')
    view(0, 90), shading interp, axis tight
    colourbar('Amplitude (rad)')
    style('Frequency (Hz)', sLabel, false)
    saveFigure('fourierAmplitudeSpectrum')

    %% Amplitude profiles.
    profiles = {'spatialAmplitudeProfileSingleBeat', 'spatialAmplitudesSinglePeriod', 'Amplitude ($\mu$m)'; ...
                'spatialAmplitudeProfileAllData', 'spatialAmplitudesAllData', 'Amplitude ($\mu$m)'; ...
                'angularAmplitudeProfileSingleBeat', 'fourierAmplitudesSinglePeriod', 'Angular amplitude (rad)'; ...
                'angularAmplitudeProfileAllData', 'fourierAmplitudesAllData', 'Angular amplitude (rad)'};
    for i = 1 : size(profiles, 1)
        clf(fig)
        plot(s, results.(profiles{i,1}))
        style(sLabel, profiles{i,3})
        saveFigure(profiles{i,2})
    end

    %% Curvature kymograph.
    clf(fig)
    surf(s, data.timestamps, data.curvatures)
    view(0, 90), shading interp, axis tight
    sortedCurvatures = sort(abs(data.curvatures(~isnan(data.curvatures))));
    curvatureLimit = sortedCurvatures(max(1, round(0.99*numel(sortedCurvatures))));   % 99th percentile
    if curvatureLimit > 0
        clim(curvatureLimit*[-1, 1])
    end
    colourbar('Curvature (rad/$\mu$m)')
    style(sLabel, 'Time (s)', false)
    set(gca, 'YDir', 'reverse')
    saveFigure('curvatureKymograph')

    %% Legendre fits.
    legendrePlot(results.dominantAmplitudeProfile, data.legendreFitAmplitude, ...
        data.legendreComponentsAmplitude, 'Band amplitude (rad)')
    saveFigure('legendreDomFreqAmp')
    legendrePlot(results.dominantPhaseProfile, data.legendreFitPhase, ...
        data.legendreComponentsPhase, 'Phase (rad)')
    saveFigure('legendreDomFreqPhase')

    %% Helpers.
    function saveFigure(name)
        exportgraphics(fig, fullfile(outputDir, [name, '.png']))
    end

    function sideBySide(xRight, yRight, rightTitle)
        clf(fig)
        tiledlayout(fig, 1, 2, 'TileSpacing', 'compact')
        nexttile
        plotWaveform(data.x, data.y);
        xlim(xLimits), ylim(yLimits)
        style('$x$ ($\mu$m)', '$y$ ($\mu$m)')
        title('Full')
        nexttile
        plotWaveform(xRight, yRight);
        xlim(xLimits), ylim(yLimits)
        style('$x$ ($\mu$m)', '')
        set(gca, 'YTickLabel', [])
        th = title(rightTitle);
        th.FontSize = 16;
    end

    function legendrePlot(profile, fitted, components, yLabel)
        clf(fig)
        hold on
        sNormalised = linspace(0, 1, numel(profile));
        plot(sNormalised, profile, 'o', 'LineWidth', 1, 'Color', 'black')
        plot(sNormalised, fitted, 'LineWidth', 2, 'Color', 'black')
        plot(sNormalised, components)
        style('Arclength / analysed length', yLabel)
    end
end

function style(xLabel, yLabel, showGrid)
    if nargin < 3
        showGrid = true;
    end
    xlabel(xLabel, 'Interpreter', 'latex')
    ylabel(yLabel, 'Interpreter', 'latex')
    if showGrid
        grid on
    end
    set(gca, 'FontSize', 24)
end

function colourbar(label)
    c = colorbar;
    c.TickLabelInterpreter = 'latex';
    c.Label.String = label;
    c.Label.Interpreter = 'latex';
    colormap(viridis)
end
