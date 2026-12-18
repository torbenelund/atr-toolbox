function atr_setup(options)
%ATR_SETUP Add atr-toolbox to the MATLAB path and check what it needs.
%   atr_setup()
%   atr_setup('SPM', spmFolder)
%
%   Adds the toolbox folder (the +atr package) and metal/ to the path, and checks the MATLAB release (R2022a or
%   later) and the toolboxes used: Statistics and Machine Learning (prctile, knnsearch) and Image Processing
%   (medfilt3, the NLM filter). Missing ones give a warning. Nothing is returned.
%
%   Options
%     'SPM'       folder of SPM25, added to the path (default '': none); needed only for the B1+ coregistration
%                 and the segmentation
%
%   Example
%     atr_setup('SPM', '/path/to/spm25');
%
%   See also atr.version.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    options.SPM (1, :) char = ''
end

% --- the toolbox itself, and the optional Apple-GPU filter (metal/build_metal compiles it) ---
root = fileparts(mfilename('fullpath'));
addpath(root, fullfile(root, 'metal'));

% --- MATLAB release: writelines needs R2022a or later; tested on R2025a ---
if isMATLABReleaseOlderThan('R2022a')
    warning('atr:setup', 'atr-toolbox needs MATLAB R2022a or later (tested with R2025a).');
end

% --- toolboxes ---
needed = {'Statistics and Machine Learning Toolbox', 'prctile and knnsearch'; ...
    'Image Processing Toolbox', 'medfilt3 and the NLM filter'};
installed = {ver().Name};
for iToolbox = 1:size(needed, 1)
    if ~any(strcmp(installed, needed{iToolbox, 1}))
        warning('atr:setup', '%s is missing (used for %s).', needed{iToolbox, 1}, needed{iToolbox, 2});
    end
end

% --- optional SPM25 ---
if ~isempty(options.SPM)
    addpath(options.SPM);
    spm('defaults', 'fmri');
end
fprintf('atr-toolbox %s ready.\n', atr.version());
end
