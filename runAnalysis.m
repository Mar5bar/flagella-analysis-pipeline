%% Flagellar waveform analysis: press Run.
%
% 1. Trace your videos with ImageJ_scripts/Flagellum_Phase_TraceRawCoords.ijm
%    in Fiji. This creates one "<video>.tif_analysis" folder per video.
% 2. Check the settings below match your microscope and camera.
% 3. Press Run (or type runAnalysis in the Command Window) and choose the
%    folder containing your .tif_analysis folders (subfolders are searched
%    too).
%
% For each video this writes, in its .tif_analysis folder:
%   summary.txt   every result, with units, in plain text
%   *.png         diagnostic plots: check these before trusting the numbers
%   output.mat    all results and intermediate data, for MATLAB users
% and, in the folder you chose:
%   aggregate.csv one row per video, one column per result
%                 (open in Excel; units and descriptions: outputRegistry.m)
%
% See README.md for what each result means, the assumptions made, and how
% accurate the results are.

%% SETTINGS: check these for every new dataset.
settings = struct();
settings.frameRate = 200;            % Frames per second of the video (Hz).
settings.spatialScale = 0.065;       % Micrometres per pixel (e.g. 6.5 um camera pixels / 100x objective).

% Settings below rarely need changing. See MATLAB_scripts/defaultConfig.m
% for these and every other setting, with explanations.
settings.minLengthFraction = 0.9;    % Analyse the flagellum from the base to this fraction of its length;
                                     % frames tracing less than this are treated as bad.
settings.positionNoisePx = 1;        % Expected tracing error, in pixels (sets how much shapes are smoothed).
settings.minBeatFrequencyHz = 2;     % Ignore slower oscillations when finding the beat frequency.
settings.numBeatsLong = 5;           % Number of beats for the "multiple beats" measures.
settings.makePlots = true;           % Save diagnostic plots (slower).

%% Run.
here = fileparts(mfilename('fullpath'));
addpath(here, fullfile(here, 'MATLAB_scripts'));

folder = uigetdir(pwd, 'Choose the folder containing the .tif_analysis folders');
if isequal(folder, 0)
    disp('No folder chosen. Nothing done.')
    return
end

batchProcess(folder, settings);
results = aggregateData(folder);
if ~isempty(results)
    fprintf('Done. Results for %d videos are in %s\n', height(results), fullfile(folder, 'aggregate.csv'));
end
