function files = r1_map(inv1, inv2, sidecar, outPrefix, options)
%R1_MAP R1 maps of one MP2RAGE series from its image files (file-level entry point).
%   files = atr.r1_map(inv1, inv2, sidecar, outPrefix) reads the two inversion images (each a {real, imag} pair of
%   NIfTI files for complex data, or one magnitude file with 'ScannerUNI'), the sequence parameters (sidecar: the
%   JSON sidecar of inv-1, or a struct with TR, TI, FA, ES and nPart, both as for atr.sequence), computes the head
%   mask and the contrasts, looks up R1 and writes
%     <outPrefix>_desc-head_mask.nii.gz
%     <outPrefix>_desc-<method><variant>_R1map.nii.gz   (and a .json with the settings), for every method
%     <outPrefix>_desc-ATROutOfRange_mask.nii.gz         (ATR1D without B1+ and with constant eta)
%     <outPrefix>_desc-<method><variant>_eta.nii.gz      (with an eta(R1) line: the eta used per voxel)
%   with <variant> '' (B1+ = 1, constant eta), 'B1c' (B1+ map, constant eta), 'EtaR1' (B1+ map and eta(R1)) or
%   'EtaR1noB1' (eta(R1), B1+ = 1). Maps are float32 with the geometry of inv1; R1 is 0 outside the head.
%   files is a struct with the written file names (head, R1 per method, outOfRange, eta).
%
%   Options
%     'Method'      look-ups (default {'ATR1D'}), see atr.lookup
%     'ScannerUNI'  scanner UNI image file (inv1, inv2 are then magnitude files)
%     'B1'          relative B1+ in the grid of the series: a file name or an array (default: none, B1+ = 1)
%     'B1Valid'     voxels where B1+ is valid (file or logical array; elsewhere B1+ = 1; default B1+ > 0)
%     'Eta'         constant inversion efficiency (default 0.96) or an eta(R1) line (atr.eta_line)
%     'R1Grid'      R1 grid of the tables (default (0.02:0.0005:5)')
%     'Variant'     override the <variant> part of the names
%
%   Example
%     files = atr.r1_map({'inv1_real.nii.gz', 'inv1_imag.nii.gz'}, {'inv2_real.nii.gz', 'inv2_imag.nii.gz'}, ...
%         'inv-1.json', 'out/sub-01_acq-A900', 'B1', 'out/sub-01_acq-A900_desc-B1inMP2RAGE_TB1map.nii.gz');
%
%   From the scanner's magnitude and UNI images, with the sequence parameters from the protocol:
%     sequence = struct('TR', 5, 'TI', [0.7 2.5], 'FA', [4 5], 'ES', 0.0071, 'nPart', [48 96]);
%     files = atr.r1_map('inv1_mag.nii.gz', 'inv2_mag.nii.gz', sequence, 'out/sub-01', 'ScannerUNI', 'uni.nii.gz');
%
%   See also atr.lookup, atr.run_bids, atr.b1_to_target.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    inv1
    inv2
    sidecar                                 % JSON file name or struct of sequence parameters
    outPrefix (1, :) char
    options.Method cell = {'ATR1D'}
    options.ScannerUNI  = ''
    options.B1          = []
    options.B1Valid     = []
    options.Eta         = 0.96
    options.R1Grid (:, 1) double = (0.02:0.0005:5)'
    options.Variant              = []
end

% --- images, header of the output and sequence parameters ---
[I1, info]   = atr.read_image(inv1);
I2           = atr.read_image(inv2);
sequence     = atr.sequence(sidecar);                 % reads the file, or checks and completes the struct
outputFolder = fileparts(outPrefix);
if ~isempty(outputFolder) && ~exist(outputFolder, 'dir')
    mkdir(outputFolder);
end

% --- head mask and the contrasts of the head voxels ---
head     = atr.head_mask(I1, I2);
index    = find(head);
uniImage = [];
if ~isempty(options.ScannerUNI)
    uniImage = atr.read_image(options.ScannerUNI);
    uniImage = uniImage(index);
end
[uni, dsr, atrContrast] = atr.contrasts(I1(index), I2(index), 'ScannerUNI', uniImage);
contrasts               = struct('uni', uni, 'dsr', dsr, 'atr', atrContrast);
clear I1 I2
files.head = [outPrefix '_desc-head_mask.nii.gz'];
atr.write_image(files.head, single(head), info);

% --- B1+ of the head voxels: 1 where unknown or not valid ---
lineEta  = ~isnumeric(options.Eta);
B1Voxels = [];
if ~isempty(options.B1)
    B1    = image_or_array(options.B1);
    valid = B1 > 0;
    if ~isempty(options.B1Valid)
        valid = logical(image_or_array(options.B1Valid));
    end
    B1Voxels              = B1(index);
    B1Voxels(~valid(index)) = 1;
elseif lineEta
    B1Voxels = ones(numel(index), 1);                           % eta(R1) always uses the B1+-grid tables (as published)
end

% --- the name variant from the inputs ---
variant = options.Variant;
if isempty(variant)
    variants = {'', 'B1c'; 'EtaR1noB1', 'EtaR1'};
    variant  = variants{1 + lineEta, 1 + ~isempty(options.B1)};
end

% --- the look-up ---
[R1, eta, outOfRange] = atr.lookup(contrasts, sequence, 'Method', options.Method, 'B1', B1Voxels, 'Eta', ...
    options.Eta, 'R1Grid', options.R1Grid);

% --- write one map (and sidecar) per method ---
for iMethod = 1:numel(options.Method)
    desc                      = [options.Method{iMethod} variant];
    files.R1.(options.Method{iMethod}) = sprintf('%s_desc-%s_R1map.nii.gz', outPrefix, desc);
    atr.write_image(files.R1.(options.Method{iMethod}), to_volume(R1(:, iMethod), index, head), info);
    write_sidecar(files.R1.(options.Method{iMethod}), options, sequence, ~isempty(options.B1), inv1, sidecar);
    if lineEta
        files.eta.(options.Method{iMethod}) = sprintf('%s_desc-%s_eta.nii.gz', outPrefix, desc);
        atr.write_image(files.eta.(options.Method{iMethod}), to_volume(eta(:, iMethod), index, head), info);
    end
end

% --- the ATR values outside the valid segment (single table only) ---
if ~isempty(outOfRange)
    files.outOfRange = [outPrefix '_desc-ATROutOfRange_mask.nii.gz'];
    atr.write_image(files.outOfRange, to_volume(outOfRange, index, head), info);
end
end

function volumeData = to_volume(values, index, head)
% Head-voxel values in a single-precision volume, 0 elsewhere.
volumeData        = zeros(size(head), 'single');
volumeData(index) = single(values);
end

function x = image_or_array(x)
% A file name is read; an array is returned as it is.
if ischar(x) || isstring(x)
    x = atr.read_image(char(x));
end
end

function write_sidecar(niftiFile, options, sequence, hasB1, inv1, sidecar)
% JSON next to an R1 map: how it was made.
% --- what the map is and the look-up settings ---
s.Description = 'R1 map from MP2RAGE contrasts with a closed-form signal look-up (atr-toolbox)';
s.Units       = '1/s';
s.Method      = '';
s.B1Corrected = hasB1;
if isnumeric(options.Eta)
    s.InversionEfficiency = options.Eta;
else
    s.InversionEfficiency = struct('model', 'eta(R1), linear', 'anchorR1', options.Eta.anchorR1, ...
        'anchorEta', options.Eta.anchorEta);
end
% --- grid, sequence, inputs and version ---
s.R1Grid   = [options.R1Grid(1) options.R1Grid(2) - options.R1Grid(1) options.R1Grid(end)];
s.Sequence = sequence;
s.Sources  = cellstr(inv1);
if ~isstruct(sidecar)   % a hand-given struct is in s.Sequence
    s.Sources{end + 1} = sidecar;
end
s.ToolboxVersion = atr.version();
[~, name]        = fileparts(erase(niftiFile, '.gz'));
s.Method         = regexprep(name, '.*_desc-([A-Za-z0-9]+)_R1map$', '$1');
writelines(jsonencode(s, 'PrettyPrint', true), replace(niftiFile, '.nii.gz', '.json'));
end
