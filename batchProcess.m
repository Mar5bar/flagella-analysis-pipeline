function batchProcess(sourceDir, config)
%BATCHPROCESS Analyse every *.tif_analysis directory below sourceDir.
%
%   batchProcess            prompts for the directory
%   batchProcess(sourceDir)
%   batchProcess(sourceDir, config)
%
%   Runs processFile in parallel (if Parallel Computing Toolbox is
%   available) on every directory whose name contains ".tif_analysis",
%   searched recursively. config is a struct of analysis parameters; fields
%   not given take their values from defaultConfig (see
%   MATLAB_scripts/defaultConfig.m for every parameter). Most users should
%   run runAnalysis instead, which sets the key parameters and also
%   aggregates the results.

    addpath(fullfile(fileparts(mfilename('fullpath')), 'MATLAB_scripts'));

    if nargin < 2
        config = struct();   % Use defaultConfig for everything.
    end

    if nargin < 1 || isempty(sourceDir)
        sourceDir = uigetdir('.', 'Select the directory containing the .tif_analysis directories');
    end
    if isequal(sourceDir, 0)
        disp('No directory provided. Aborting.')
        return
    end
    disp(['Source directory: ', sourceDir])

    [parentFolders, folders] = traverseDirs(sourceDir, '*.tif_analysis*');

    tic
    parfor i = 1 : numel(folders)
        directory = fullfile(parentFolders{i}, folders{i});
        fprintf('%d / %d. %s.\n', i, numel(folders), folders{i});
        try
            processFile(directory, config);
        catch exception
            fprintf(2, 'Error in %s. Analysis aborted:\n%s\n', directory, getReport(exception));
        end
    end
    toc
end
