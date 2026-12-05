function root = setup_paths()
%SETUP_PATHS  Adds the source folder and the external dependencies to the MATLAB path,
%   creates the output folders figures/ and results/ and returns the repository root.
%   Called at the beginning of every experiment.
%   External dependencies (see README.md):
%     - Chebfun (Legendre experiments), must be on the MATLAB path
%     - StableHermiteTransforms (Hermite experiments), expected in external/
    root = fileparts(fileparts(mfilename('fullpath')));
    addpath(fullfile(root, 'src'));
    hermite = fullfile(root, 'external', 'StableHermiteTransforms', 'modules');
    if isfolder(hermite), addpath(hermite); end
    for folder = {'figures', 'results'}
        if ~isfolder(fullfile(root, folder{1})), mkdir(fullfile(root, folder{1})); end
    end
    set(groot, 'defaultTextInterpreter', 'latex', 'defaultLegendInterpreter', 'latex', ...
               'defaultAxesTickLabelInterpreter', 'latex');
end
