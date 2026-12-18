function results = runTests()
%RUNTESTS Run the pipeline test suite.
%
%   results = runTests() runs every test in the tests directory: unit tests
%   of individual steps and end-to-end tests on synthetic beats with known
%   frequency, wavelength, amplitude and curvature.
%
%   Run from anywhere; requires the toolboxes listed in README.md.

    here = fileparts(mfilename('fullpath'));
    addpath(here);
    addpath(fullfile(fileparts(here), 'MATLAB_scripts'));
    results = runtests(here);
    disp(table(results));
end
