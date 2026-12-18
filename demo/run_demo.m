function files = run_demo(options)
%RUN_DEMO R1 maps of the demo data with the four look-ups (UNI1D, UNIw2D, DSRw2D, ATR1D) and ATR1D with B1+.
%   files = run_demo
%   files = run_demo('OutFolder', outFolder)
%
%   The demo data are 32 axial slices of a 0.9 mm complex MP2RAGE series (A900 protocol, sub-02, session 1, of
%   OpenNeuro ds009211, 3 T; see demo/README.md). R1 is looked up with the four methods of atr.lookup at a constant
%   inversion efficiency (0.96) and B1+ = 1, and once more with ATR and the Sa2RAGE B1+ map. The middle slice of
%   each map is shown side by side. Needs no SPM and runs in about a minute.
%
%   Options
%     'OutFolder'   folder for the R1 maps (default: a folder atr_demo in tempdir)
%
%   Outputs
%     files       struct of the file names written, as atr.r1_map gives them:
%       .noB1     maps with B1+ = 1 (.R1.UNI1D, .R1.UNIw2D, .R1.DSRw2D, .R1.ATR1D, .head, .outOfRange)
%       .B1       ATR1D map with the B1+ map (.R1.ATR1D, .head)
%
%   Example
%     atr_setup;
%     files = run_demo;
%
%   See also atr.r1_map, atr.lookup, make_demo_data.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    options.OutFolder (1, :) char = fullfile(tempdir, 'atr_demo')
end
outFolder = options.OutFolder;

% --- the demo series: complex INV1 and INV2, the inv-1 sidecar and the B1+ map in the same grid ---
dataFolder = fullfile(fileparts(mfilename('fullpath')), 'data');
series     = fullfile(dataFolder, 'sub-02_ses-1_acq-A900');
inv1       = {[series '_inv-1_part-real_MP2RAGE.nii.gz'], [series '_inv-1_part-imag_MP2RAGE.nii.gz']};
inv2       = {[series '_inv-2_part-real_MP2RAGE.nii.gz'], [series '_inv-2_part-imag_MP2RAGE.nii.gz']};
sidecar    = [series '_inv-1_MP2RAGE.json'];
B1File     = [series '_desc-B1inMP2RAGE_TB1map.nii.gz'];
methods    = {'UNI1D', 'UNIw2D', 'DSRw2D', 'ATR1D'};
outPrefix  = fullfile(outFolder, 'sub-02_ses-1_acq-A900');

% --- R1 with the four look-ups (B1+ = 1, eta = 0.96) ---
files.noB1 = atr.r1_map(inv1, inv2, sidecar, outPrefix, 'Method', methods);

% --- R1 with ATR and the B1+ map ---
files.B1 = atr.r1_map(inv1, inv2, sidecar, outPrefix, 'Method', {'ATR1D'}, 'B1', B1File);

% --- the middle slice of each map, side by side (rotated so the front of the head is up) ---
mapFiles  = [cellfun(@(method) files.noB1.R1.(method), methods, 'UniformOutput', false), {files.B1.R1.ATR1D}];
mapTitles = [methods, {'ATR1D with B1+'}];
fig       = figure('Name', 'ATR toolbox demo', 'Color', 'w', 'Position', [100 100 1400 340]);
layout    = tiledlayout(fig, 1, numel(mapFiles), 'TileSpacing', 'compact', 'Padding', 'compact');
for iMap = 1:numel(mapFiles)
    R1Map       = atr.io.read_image(mapFiles{iMap});
    middleSlice = rot90(R1Map(:, :, ceil(end / 2)));
    axPanel     = nexttile(layout);
    imagesc(axPanel, middleSlice, [0 1.5]);
    axis(axPanel, 'image', 'off');
    title(axPanel, mapTitles{iMap}, 'Interpreter', 'none');
end
colormap(fig, gray);
colourBar              = colorbar(axPanel);
colourBar.Label.String = 'R_1 (s^{-1})';

% --- where the maps are ---
fprintf('R1 maps written to %s\n', outFolder);
end
