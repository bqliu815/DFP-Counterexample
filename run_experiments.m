function outDir = run_experiments(mode, outDir)
% RUN_EXPERIMENTS Reproduce Section 5 of the revised DFP manuscript.
%   'paper' or 'all' generates the trajectory, solver traces and both figures.
%   'geometry', 'solvers' and 'figures' select individual stages.
%   'smoke' (default) runs a short example. 'test' runs the MATLAB tests.
%   Use 'previous' for the older trajectory with prescribed turning angles.
% SPDX-License-Identifier: MIT
if nargin < 1, mode = 'smoke'; end
current = {'paper', 'all', 'geometry', 'solvers', 'figures', 'smoke'};
previous = {'previous', 'previous-figures', 'previous-certify'};
legacy = {'legacy', 'legacy-figures', 'legacy-certify', 'wolfe', 'scales'};
mode = validatestring(mode, [current, previous, legacy, {'test'}]);
repoDir = fileparts(mfilename('fullpath'));
if nargin < 2 || isempty(outDir)
    if strcmp(mode, 'smoke')
        outDir = fullfile(repoDir, 'results', 'smoke');
    elseif ismember(mode, previous)
        outDir = fullfile(repoDir, 'results', 'section6');
    elseif ismember(mode, legacy)
        outDir = fullfile(repoDir, 'results', 'paper');
    else
        outDir = fullfile(repoDir, 'results', 'section5');
    end
end
oldPath = path;
restorePath = onCleanup(@()path(oldPath));
if strcmp(mode, 'test')
    results = runtests(fullfile(repoDir, 'tests'));
    assertSuccess(results);
elseif ismember(mode, current)
    addpath(fullfile(repoDir, 'section5'));
    if strcmp(mode, 'paper'), mode = 'all'; end
    oldThreads = maxNumCompThreads;
    restoreThreads = onCleanup(@()maxNumCompThreads(oldThreads));
    maxNumCompThreads(1);
    run_adaptive(outDir, mode);
else
    addpath(fullfile(repoDir, 'polar'));
    if strcmp(mode, 'previous')
        mode = 'paper';
    elseif ismember(mode, previous)
        mode = extractAfter(mode, 'previous-');
    end
    run_polar_experiments(mode, outDir);
end
end
