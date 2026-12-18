function files = r1_map(inv1, inv2, sidecar, outPrefix, options)
%R1_MAP R1 maps of one MP2RAGE series from its NIfTI files (file-level entry point).
%   files = atr.r1_map(inv1, inv2, sidecar, outPrefix)
%   files = atr.r1_map(inv1, inv2, sidecar, outPrefix, Name, Value)
%
%   Reads the images, computes the head mask and the contrasts, looks up R1 in the head (atr.lookup) and writes
%   float32 NIfTI maps with the geometry of inv1 (R1 is 0 outside the head) and a JSON sidecar per R1 map.
%
%   Inputs
%     inv1, inv2   the two inversion images: 1 x 2 cells {realFile, imagFile} of NIfTI file names (complex data),
%                  or NIfTI file names of the magnitudes (with 'ScannerUNI')
%     sidecar      BIDS JSON sidecar file name of inv-1, or a struct of sequence parameters (see atr.model.sequence)
%     outPrefix    start of the output file names, e.g. 'out/sub-01_ses-1_acq-A900' (the folder is made if needed)
%
%   Options
%     'Method'     cell of look-ups (default {'ATR1D'}), see atr.lookup
%     'ScannerUNI' NIfTI file name of the scanner's UNI image (inv1, inv2 are then magnitudes); default ''
%     'B1'         relative B1+ in the grid of the series: NIfTI file name or 3-D array (default []: B1+ = 1)
%     'B1Valid'    voxels where B1+ is valid: NIfTI file name or 3-D array, valid where > 0.5; elsewhere B1+ = 1
%                  (default: B1+ > 0)
%     'Eta'        inversion efficiency: one number (default 0.96) or an eta(R1) line (atr.eta.make_line)
%     'R1Grid'     column of R1 values of the look-up tables [1/s] (default (0.02:0.0005:5)')
%     'Variant'    text that replaces <variant> in the names (default: from the inputs, see below)
%
%   Outputs
%     files        struct of the file names written:
%       .head      <outPrefix>_desc-head_mask.nii.gz
%       .R1.<method>   <outPrefix>_desc-<method><variant>_R1map.nii.gz, one per method (and a .json next to it)
%       .eta.<method>  <outPrefix>_desc-<method><variant>_eta.nii.gz, the eta used (only with an eta(R1) line)
%       .outOfRange    <outPrefix>_desc-ATROutOfRange_mask.nii.gz (ATR1D without B1+ and with constant eta)
%     with <variant> '' (B1+ = 1, constant eta), 'B1c' (B1+, constant eta), 'EtaR1' (B1+ and eta(R1)) or
%     'EtaR1noB1' (eta(R1), B1+ = 1)
%
%   Example
%     files = atr.r1_map({'inv1_real.nii.gz', 'inv1_imag.nii.gz'}, {'inv2_real.nii.gz', 'inv2_imag.nii.gz'}, ...
%         'inv-1.json', 'out/sub-01_acq-A900', 'B1', 'out/sub-01_acq-A900_desc-B1inMP2RAGE_TB1map.nii.gz');
%
%   From the scanner's magnitude and UNI images, with the sequence parameters from the protocol:
%     sequence = struct('TR', 5, 'TI', [0.7 2.5], 'FA', [4 5], 'ES', 0.0071, 'nPart', [48 96]);
%     files    = atr.r1_map('inv1_mag.nii.gz', 'inv2_mag.nii.gz', sequence, 'out/sub-01', ...
%         'ScannerUNI', 'uni.nii.gz');
%
%   See also atr.lookup, atr.run_bids, atr.b1.to_target.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    inv1
    inv2
    sidecar                                          % JSON file name or struct of sequence parameters
    outPrefix (1, :) char
    options.Method cell          = {'ATR1D'}
    options.ScannerUNI           = ''
    options.B1                   = []
    options.B1Valid              = []
    options.Eta                  = 0.96
    options.R1Grid (:, 1) double = (0.02:0.0005:5)'
    options.Variant              = []
end

% --- images, header of the output and sequence parameters ---
[I1, info]   = atr.io.read_image(inv1);
I2           = atr.io.read_image(inv2);
sequence     = atr.model.sequence(sidecar);
outputFolder = fileparts(outPrefix);
if ~isempty(outputFolder) && ~exist(outputFolder, 'dir')
    mkdir(outputFolder);
end

% --- head mask and the contrasts of the head voxels ---
head       = atr.tissue.head_mask(I1, I2);
headVoxels = find(head);
uniImage   = [];
if ~isempty(options.ScannerUNI)
    uniImage = atr.io.read_image(options.ScannerUNI);
    uniImage = uniImage(headVoxels);
end
[uni, dsr, atrContrast] = atr.model.contrasts(I1(headVoxels), I2(headVoxels), 'ScannerUNI', uniImage);
contrasts               = struct('uni', uni, 'dsr', dsr, 'atr', atrContrast);
clear I1 I2
files.head = [outPrefix '_desc-head_mask.nii.gz'];
atr.io.write_image(files.head, single(head), info);

% --- B1+ of the head voxels: 1 where unknown or not valid ---
hasEtaLine = ~isnumeric(options.Eta);
B1Voxels   = [];
if ~isempty(options.B1)
    B1Map = image_or_array(options.B1);
    valid = B1Map > 0;
    if ~isempty(options.B1Valid)
        valid = image_or_array(options.B1Valid) > 0.5;
    end
    B1Voxels                     = B1Map(headVoxels);
    B1Voxels(~valid(headVoxels)) = 1;
elseif hasEtaLine
    % eta(R1) always uses the tables on the B1+ grid (as published)
    B1Voxels = ones(numel(headVoxels), 1);
end

% --- the name variant from the inputs ---
variant = options.Variant;
if isempty(variant)
    variants = {'', 'B1c'; 'EtaR1noB1', 'EtaR1'};
    variant  = variants{1 + hasEtaLine, 1 + ~isempty(options.B1)};
end

% --- the look-up ---
[R1, eta, outOfRange] = atr.lookup(contrasts, sequence, 'Method', options.Method, 'B1', B1Voxels, ...
    'Eta', options.Eta, 'R1Grid', options.R1Grid);

% --- one map (and sidecar) per method, and the eta map with a line ---
for iMethod = 1:numel(options.Method)
    method             = options.Method{iMethod};
    description        = [method variant];
    files.R1.(method)  = sprintf('%s_desc-%s_R1map.nii.gz', outPrefix, description);
    atr.io.write_image(files.R1.(method), to_volume(R1(:, iMethod), headVoxels, head), info);
    write_sidecar(files.R1.(method), description, options, sequence, inv1, sidecar);
    if hasEtaLine
        files.eta.(method) = sprintf('%s_desc-%s_eta.nii.gz', outPrefix, description);
        atr.io.write_image(files.eta.(method), to_volume(eta(:, iMethod), headVoxels, head), info);
    end
end

% --- the ATR values outside the valid segment (single table only) ---
if ~isempty(outOfRange)
    files.outOfRange = [outPrefix '_desc-ATROutOfRange_mask.nii.gz'];
    atr.io.write_image(files.outOfRange, to_volume(outOfRange, headVoxels, head), info);
end
end

% =====================================================================================================================

function volumeData = to_volume(values, headVoxels, head)
% Head-voxel values in a single-precision volume, 0 elsewhere.
volumeData             = zeros(size(head), 'single');
volumeData(headVoxels) = single(values);
end

function imageData = image_or_array(imageData)
% A file name is read; an array is returned as it is.
if ischar(imageData) || isstring(imageData)
    imageData = atr.io.read_image(char(imageData));
end
end

function write_sidecar(niftiFile, description, options, sequence, inv1, sidecar)
% JSON next to an R1 map: what it is and how it was made.

% --- what the map is and the look-up settings ---
metadata.Description = 'R1 map from MP2RAGE contrasts with a closed-form signal look-up (atr-toolbox)';
metadata.Units       = '1/s';
metadata.Method      = description;
metadata.B1Corrected = ~isempty(options.B1);
if isnumeric(options.Eta)
    metadata.InversionEfficiency = options.Eta;
else
    metadata.InversionEfficiency = struct('model', 'eta(R1), linear', 'anchorR1', options.Eta.anchorR1, ...
        'anchorEta', options.Eta.anchorEta);
end

% --- grid and sequence ---
metadata.R1Grid   = [options.R1Grid(1) options.R1Grid(2) - options.R1Grid(1) options.R1Grid(end)];
metadata.Sequence = sequence;

% --- input files: images, sidecar (a hand-given struct is in Sequence), scanner UNI and B1+ map files ---
metadata.Sources = cellstr(inv1);
for source = {sidecar, options.ScannerUNI, options.B1}
    if ischar(source{1}) && ~isempty(source{1}) || isstring(source{1})
        metadata.Sources{end + 1} = char(source{1});
    end
end
metadata.ToolboxVersion = atr.version();
writelines(jsonencode(metadata, 'PrettyPrint', true), replace(niftiFile, '.nii.gz', '.json'));
end
