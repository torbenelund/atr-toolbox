function atr_setup(options)
%ATR_SETUP Add atr-toolbox to the MATLAB path and check what it needs.
%   atr_setup() adds the toolbox folder (the +atr package) to the path and checks the MATLAB release and the
%   toolboxes used: Statistics and Machine Learning (prctile, knnsearch) and Image Processing (medfilt3, NLM).
%   atr_setup('SPM', folder) also adds SPM25 (needed only for the B1+ coregistration and the segmentation).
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

% --- MATLAB release: arguments blocks and niftiread need R2021a or later; tested on R2025a ---
if isMATLABReleaseOlderThan('R2021a')
    warning('atr:setup', 'atr-toolbox is tested with MATLAB R2025a; this release is older than R2021a.');
end

% --- toolboxes ---
needed = {'Statistics and Machine Learning Toolbox', 'prctile and knnsearch'; ...
    'Image Processing Toolbox', 'medfilt3 and the NLM filter'};
installed = {ver().Name};
for k = 1:size(needed, 1)
    if ~any(strcmp(installed, needed{k, 1}))
        warning('atr:setup', '%s is missing (used for %s).', needed{k, 1}, needed{k, 2});
    end
end

% --- optional SPM25 ---
if ~isempty(options.SPM)
    addpath(options.SPM);
    spm('defaults', 'fmri');
end
fprintf('atr-toolbox %s ready.\n', atr.version());
end
