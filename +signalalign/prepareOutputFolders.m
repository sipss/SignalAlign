function paths = prepareOutputFolders(output_folder, create_figure_folders)
%PREPAREOUTPUTFOLDERS Create the standard SignalAlign output structure.
%
% paths = signalalign.prepareOutputFolders(output_folder)
% paths = signalalign.prepareOutputFolders(output_folder, create_figure_folders)
%
% defines the compact standardized output structure and creates the required
% directories inside output_folder. Figure directories can be deferred until
% figures are actually available for export.
%
% This prepares the output directory tree used by SignalAlign export and saving
% functions.
%
% The generated structure is:
%
%   output_folder/
%   ├── summary/
%   ├── aligned_data/
%   │   └── warps/
%   ├── diagnostics/
%   │   ├── prewarp/
%   │   ├── nptw/
%   │   └── lambda_selection/
%   ├── figures/
%   │   ├── overview/
%   │   └── diagnostics/
%   │       ├── metrics/
%   │       ├── samples/
%   │       └── rejected/
%   ├── sessions/
%   └── config/
%
% Inputs:
%   output_folder         - Root folder for one SignalAlign run. If missing
%                           or empty, "results" is used.
%   create_figure_folders - Optional logical flag. When true (default), the
%                           figure directory tree is created. When false,
%                           figure paths are returned but their directories
%                           are not created. This supports Live Scripts that
%                           display figures without exporting them.
%
% Output:
%   paths         - Structure containing the paths of all standard output
%                   folders.
%
% Notes:
%   The root output_folder should normally correspond to a single run,
%   example or experiment, for example:
%
%       results/example_01_clean
%       results/example_02_noise_baseline
%       results/example_03_diagnostics
%
%   Complete internal model structures are stored only in the session MAT
%   file. Sample rankings and user-facing diagnostic figures are stored as
%   individual files under diagnostics/ and the dedicated figure folders
%   figures/diagnostics/metrics, figures/diagnostics/samples and
%   figures/diagnostics/rejected. Separate ranking and models folders are
%   intentionally not created.
%
% See also: signalalign.saveAlignmentResults

if nargin < 1 || isempty(output_folder)
    output_folder = "results";
end

if nargin < 2 || isempty(create_figure_folders)
    create_figure_folders = true;
end

validateattributes(create_figure_folders, {'logical', 'numeric'}, ...
    {'scalar'}, mfilename, 'create_figure_folders');
create_figure_folders = logical(create_figure_folders);

output_folder = char(output_folder);

paths = struct();

%% Root and summary folders

paths.root = output_folder;
paths.summary = fullfile(output_folder, 'summary');

%% Aligned data folders

paths.aligned_data = fullfile(output_folder, 'aligned_data');
paths.warps = fullfile(paths.aligned_data, 'warps');

%% Diagnostic folders

paths.diagnostics = fullfile(output_folder, 'diagnostics');
paths.diagnostics_prewarp = fullfile(paths.diagnostics, 'prewarp');
paths.diagnostics_nptw = fullfile(paths.diagnostics, 'nptw');
paths.diagnostics_lambda_selection = fullfile( ...
    paths.diagnostics, 'lambda_selection');

%% Figure folders

paths.figures = fullfile(output_folder, 'figures');
paths.figures_overview = fullfile(paths.figures, 'overview');
paths.figures_diagnostics = fullfile(paths.figures, 'diagnostics');
paths.figures_diagnostics_metrics = fullfile( ...
    paths.figures_diagnostics, 'metrics');
paths.figures_diagnostics_samples = fullfile( ...
    paths.figures_diagnostics, 'samples');
paths.figures_diagnostics_rejected = fullfile( ...
    paths.figures_diagnostics, 'rejected');

%% Session and configuration folders

paths.sessions = fullfile(output_folder, 'sessions');
paths.config = fullfile(output_folder, 'config');

%% Create required folders

folder_fields = { ...
    'root', ...
    'summary', ...
    'aligned_data', ...
    'warps', ...
    'diagnostics', ...
    'diagnostics_prewarp', ...
    'diagnostics_nptw', ...
    'diagnostics_lambda_selection', ...
    'sessions', ...
    'config'};

if create_figure_folders
    folder_fields = [folder_fields, { ...
        'figures', ...
        'figures_overview', ...
        'figures_diagnostics', ...
        'figures_diagnostics_metrics', ...
        'figures_diagnostics_samples', ...
        'figures_diagnostics_rejected'}];
end

for k = 1:numel(folder_fields)
    folder_path = paths.(folder_fields{k});
    if ~isfolder(folder_path)
        mkdir(folder_path);
    end
end

end
