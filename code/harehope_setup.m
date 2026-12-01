function paths = harehope_setup()
%HAREHOPE_SETUP Add the repository code to the MATLAB path and return its folders.
%
%   paths = harehope_setup()
%
% Every processing step calls this first, so the steps read their inputs
% from data/ and write their outputs to results/ wherever MATLAB is started.
%
%   paths.sonde         data/sonde    upstream sonde record and cross-section
%   paths.tims          data/tims     UKCEH analyses of the TIMS sediment
%   paths.ea            data/ea       Environment Agency flow, turbidity and samples
%   paths.figures       results/figures       PNG figures
%   paths.tables        results/tables        loads and paper tables (CSV)
%   paths.diagnostics   results/diagnostics   QC and check tables (CSV)
%   paths.intermediate  results/intermediate  MAT files passed between steps (not in Git)

codeRoot = fileparts(mfilename('fullpath'));
addpath(codeRoot, fullfile(codeRoot, 'common'), fullfile(codeRoot, 'processing'));
root = fileparts(codeRoot);

paths.root = root;
paths.sonde = fullfile(root, 'data', 'sonde');
paths.tims = fullfile(root, 'data', 'tims');
paths.ea = fullfile(root, 'data', 'ea');
paths.figures = fullfile(root, 'results', 'figures');
paths.tables = fullfile(root, 'results', 'tables');
paths.diagnostics = fullfile(root, 'results', 'diagnostics');
paths.intermediate = fullfile(root, 'results', 'intermediate');
for f = {paths.figures, paths.tables, paths.diagnostics, paths.intermediate}
    if ~isfolder(f{1}), mkdir(f{1}); end
end
end
