function files = recon_mp2rage(rawFile, outPrefix, options)
%RECON_MP2RAGE Complex, FatNav motion-corrected INV1/INV2 images of an MP2RAGE or Sa2RAGE series (optional).
%   files = atr.recon_mp2rage(rawFile, outPrefix) reconstructs the Siemens raw data rawFile (twix, read only) with
%   retroMoCoBox (Gallichan): GRAPPA, zero-filled partial Fourier, FatNav motion correction and the 'lowres' coil
%   combination, whose coil weights (low-resolution INV2 per coil) are the same for INV1 and INV2, so the relative
%   phase of the two images is kept. The patched retroMoCoBox files in recon_patch/ (GPL-3) keep the complex
%   coil-combined images, which retroMoCoBox itself discards. The voxel-to-world matrix is set from the raw-data
%   header (slab angulation, in-plane rotation, position), because retroMoCoBox writes none.
%   Writes, with BIDS names, <outPrefix>_inv-<1|2>_part-<real|imag>_<Kind>.nii.gz, one JSON sidecar per inversion
%   (sequence parameters and header facts, no file names or dates), and the FatNav transforms
%   (<MotionPrefix>_desc-FatNav_motion.json). files is a struct with the written file names.
%   One series at a time: retroMoCoBox starts its own parallel pool with a large memory use (about 64 GB at 0.6 mm).
%
%   Options
%     'Kind'            'MP2RAGE' (default) or 'TB1SRGE' (Sa2RAGE)
%     'RetroMoCoBox'    folder of retroMoCoBox 1.0.2dev (required)
%     'MIRT'            folder with the MIRT table MEX files for this platform (required)
%     'SPM'             folder of SPM (required)
%     'MotionPrefix'    where the FatNav transforms go (default outPrefix; derivatives folder recommended)
%     'WorkDir'         retroMoCoBox's working folder (default a temporary folder; deleted afterwards)
%     'FatNavRes_mm'    FatNav resolution (default 4, the 3 T FatNavs; retroMoCoBox would choose 2)
%     'RamLevel'        retroMoCoBox RAM level (default 'highRAM')
%     'ParpoolSize'     workers (default [] = all cores)
%     'GrappaThreads'   GRAPPA slice loop on a thread pool (default true; same result, about 4x faster)
%     'GrappaSolver'    'normal' (default; normal equations, 18x faster, images within 1e-6) or 'pinv'
%                       (retroMoCoBox's pseudo-inverse, bit-identical to retroMoCoBox)
%     'Metal'           gridding of the motion-correcting NUFFT on the Apple GPU (default false; build_metal first)
%     'Compress'        write .nii.gz (default true)
%     'HeaderOnly'      only read the raw-data header and return the voxel-to-world matrix (files.affine) and the
%                       two sidecars (files.sidecar1, files.sidecar2, structs); nothing is reconstructed or written
%
%   Example
%     atr.recon_mp2rage('meas_MID00042_MP2RAGE.dat', 'bids/sub-01/ses-1/anat/sub-01_ses-1_acq-A900', ...
%         'RetroMoCoBox', '~/retroMoCoBox', 'MIRT', '~/mirt_mex', 'SPM', '~/spm25');
%
%   See also atr.bids, atr.run_bids.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    rawFile (1, :) char
    outPrefix (1, :) char
    options.Kind (1, :) char {mustBeMember(options.Kind, {'MP2RAGE', 'TB1SRGE'})}             = 'MP2RAGE'
    options.RetroMoCoBox (1, :) char
    options.MIRT (1, :) char
    options.SPM (1, :) char
    options.MotionPrefix (1, :) char     = ''
    options.WorkDir (1, :) char          = ''
    options.FatNavRes_mm (1, 1) double   = 4
    options.RamLevel (1, :) char         = 'highRAM'
    options.ParpoolSize double           = []
    options.GrappaThreads (1, 1) logical = true
    options.GrappaSolver (1, :) char {mustBeMember(options.GrappaSolver, {'normal', 'pinv'})} = 'normal'
    options.Metal (1, 1) logical      = false
    options.Compress (1, 1) logical   = true
    options.HeaderOnly (1, 1) logical = false
end

% --- retroMoCoBox, SPM, MIRT and the patch (first on the path) ---
root = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(options.RetroMoCoBox));

% --- header only: geometry and sidecars without reconstruction ---
if options.HeaderOnly
    header       = twix_hdr_lastmeas(rawFile);
    files.affine = retromocobox_affine(header);
    for inversion = 1:2
        files.(sprintf('sidecar%d', inversion)) = bids_sidecar(header, inversion, options.Kind, ...
            retroMocoBoxVersion(), options.FatNavRes_mm);
    end
    return
end
addpath(options.SPM);
addpath(fullfile(root, 'recon_patch'), options.MIRT, '-begin');
assert(exist('interp3_table_adj_mex', 'file') == 3, 'atr:recon', 'MIRT MEX files not found for %s.', mexext);
assert(contains(which('reconstructSiemensMPRAGEvolume'), 'recon_patch'), 'atr:recon', ...
    'The patched reconstructSiemensMPRAGEvolume is not first on the path.');

% --- working folder ---
work = options.WorkDir;
if isempty(work)
    work = tempname;
end
if ~exist(work, 'dir')
    mkdir(work);
end
[~, tag] = fileparts(outPrefix);

% --- retroMoCoBox settings ---
reconParameters = getDefaultReconPars(options.RamLevel);
if ~isempty(options.ParpoolSize)
    reconParameters.parpoolSize = options.ParpoolSize;
end
reconParameters.bZipNIFTIs        = 0;
reconParameters.rawDataFile       = rawFile;
reconParameters.outRoot           = work;
reconParameters.tempRoot          = work;
reconParameters.outFolderPrefix   = tag;
reconParameters.coilCombineMethod = 'lowres';
reconParameters.FatNavRes_mm      = options.FatNavRes_mm;
% retroMoCoBox's neck mask exists only for 2 mm FatNavs
reconParameters.bApplyFatNavNeckMasking = 0;

% --- options of the patch: retroMoCoBox rejects unknown reconPars fields, so they go through root appdata ---
setappdata(groot, 'atrUseMetal', options.Metal);
setappdata(groot, 'atrGrappaThreads', options.GrappaThreads);
setappdata(groot, 'atrGrappaSolve', options.GrappaSolver);
setappdata(groot, 'atrExportMotion', false);
cleanApp = onCleanup(@() cellfun(@(n) rmappdata(groot, n), ...
    {'atrUseMetal', 'atrGrappaThreads', 'atrGrappaSolve', 'atrExportMotion'}));
reconstructSiemensMP2RAGEwithFatNavs(reconParameters);
clear cleanApp

% --- the newest output folder of this series ---
existing    = dir(fullfile(work, [tag '_*']));
existing    = existing([existing.isdir]);
[~, newest] = max([existing.datenum]);
reconFolder = fullfile(existing(newest).folder, existing(newest).name);

% --- complex images with the voxel-to-world matrix from the raw-data header ---
header               = twix_hdr_lastmeas(rawFile);
[affine, dimensions] = retromocobox_affine(header);
outputFolder         = fileparts(outPrefix);
if ~isempty(outputFolder) && ~exist(outputFolder, 'dir')
    mkdir(outputFolder);
end
% BIDS entities of the two images: inv-1/2, for a Sa2RAGE also flip-1/2
inversionEntities = @(inversion) sprintf('_inv-%d', inversion);
if strcmp(options.Kind, 'TB1SRGE')
    inversionEntities = @(inversion) sprintf('_flip-%d_inv-%d', inversion, inversion);
end
for inversion = 1:2
    for part = {'real', 'imag'}
        source      = fullfile(reconFolder, 'complex', sprintf('moco_inv-%d_part-%s.nii', inversion, part{1}));
        destination = sprintf('%s%s_part-%s_%s.nii', outPrefix, inversionEntities(inversion), part{1}, options.Kind);
        movefile(source, destination);
        writtenVolume = spm_vol(destination);
        assert(isequal(writtenVolume.dim, dimensions(:)'), 'atr:recon', 'Dimension mismatch in %s.', destination);
        spm_get_space(destination, affine);
        % optional compression
        if options.Compress
            gzip(destination);
            delete(destination);
            destination = [destination '.gz'];
        end
        files.(sprintf('inv%d_%s', inversion, part{1})) = destination;
    end
end

% --- BIDS sidecars (one per inversion) ---
for inversion = 1:2
    files.(sprintf('sidecar%d', inversion)) = sprintf('%s%s_%s.json', outPrefix, inversionEntities(inversion), ...
        options.Kind);
    side = bids_sidecar(header, inversion, options.Kind, reconParameters.retroMocoBoxVersion, options.FatNavRes_mm);
    writelines(jsonencode(side, 'PrettyPrint', true), files.(sprintf('sidecar%d', inversion)));
end

% --- FatNav transforms (MP2RAGE only) ---
motion = dir(fullfile(reconFolder, 'motion_parameters_spm_*.mat'));
if ~isempty(motion) && strcmp(options.Kind, 'MP2RAGE')
    motionData   = load(fullfile(motion(1).folder, motion(1).name), 'MPos', 'fitpars');
    output = struct('Description', ['FatNav rigid transforms (4 x 4, one per navigator, retroMoCoBox MPos.mats) ' ...
        'and fit parameters (translations mm, rotations deg)'], 'mats', permute(motionData.MPos.mats, [3 1 2]), ...
        'fitpars', motionData.fitpars');
    motionPrefix = options.MotionPrefix;
    if isempty(motionPrefix)
        motionPrefix = outPrefix;
    end
    if ~exist(fileparts(motionPrefix), 'dir')
        mkdir(fileparts(motionPrefix));
    end
    files.motion = [motionPrefix '_desc-FatNav_motion.json'];
    writelines(jsonencode(output), files.motion);
end

% --- retroMoCoBox's working output is not kept ---
rmdir(reconFolder, 's');
end

function output = bids_sidecar(header, inversion, kind, version, fatNavResolution)
% BIDS sidecar of one inversion from the twix header: seconds and degrees, header facts, reconstruction.
measYaps = header.MeasYaps;
slab     = measYaps.sSliceArray.asSlice{1};
kSpace   = measYaps.sKSpace;
partialFourierFraction = containers.Map({1, 2, 4, 8, 16}, {0.5, 5 / 8, 0.75, 7 / 8, 1});
partialFourierSlice    = partialFourierFraction(kSpace.ucSlicePartialFourier);
% --- scanner and sequence ---
output                        = struct();
output.MagneticFieldStrength  = 3;
output.Manufacturer           = 'Siemens';
output.ManufacturersModelName = 'Prisma_fit';
output.ProtocolName           = measYaps.tProtocolName;
output.PulseSequenceType      = kind;
output.MRAcquisitionType      = '3D';
% --- timing and flip angles (ms -> s as in the published sidecars) ---
output.RepetitionTimePreparation = measYaps.alTR{1} / 1e6;
output.RepetitionTimeExcitation  = (header.Config.EchoSpacing / 1e3) / 1e3;
TI = [measYaps.alTI{1} measYaps.alTI{2}] / 1e3;
FA = [measYaps.adFlipAngleDegree{1} measYaps.adFlipAngleDegree{2}];
output.InversionTime = TI(inversion) / 1e3;
output.FlipAngle     = FA(inversion);
output.EchoTime      = (measYaps.alTE{1} / 1e3) / 1e3;
% --- acceleration, matrix, field of view ---
output.ParallelReductionFactorInPlane = field(measYaps.sPat, 'lAccelFactPE', 1);
output.PartialFourier          = partialFourierSlice;
output.PartialFourierDirection = 'partition';
output.NumberShots             = kSpace.lPartitions * partialFourierSlice;
output.AcquisitionMatrix       = [kSpace.lBaseResolution kSpace.lPhaseEncodingLines kSpace.lPartitions];
output.FieldOfView_mm          = [slab.dReadoutFOV slab.dPhaseFOV slab.dThickness];
output.DwellTime               = (measYaps.sRXSPEC.alDwellTime{1} / 1e3) / 1e6;
output.TurboFactor             = field(measYaps.sFastImaging, 'lTurboFactor', NaN);
output.ExcitationMode          = 'non-selective';
if strcmp(kind, 'TB1SRGE')
    output.Preparation = 'saturation (InversionTime is the saturation delay)';
else
    output.InversionPulse = 'adiabatic';
end
% --- header facts that are not in the images (the raw data are not shared) ---
pulses                              = measYaps.sTXSPEC.aRFPULSE;
output.ReceiveCoilChannels         = numel(measYaps.sCoilSelectMeas.aRxCoilSelectData{1}.asList);
output.TotalScanTime               = measYaps.lTotalScanTimeSec;
output.PreparationPulseAmplitude_V = pulses{1}.flAmplitude;
output.ExcitationPulseAmplitude_V  = pulses{end}.flAmplitude;
output.TransmitterReferenceAmplitude_V = header.Dicom.flTransRefAmpl;
output.ProtocolReferenceAmplitude_V    = measYaps.sTXSPEC.asNucleusInfo{1}.flReferenceAmplitude;
% --- reconstruction ---
output.Reconstruction = struct('Software', sprintf('retroMoCoBox %s with the ATR patch (complex coil combination)', ...
    version), 'CoilCombination', ['retroMoCoBox lowres: sum_c I_c conj(w_c)/sqrt(sum_c |w_c|^2), w_c = ' ...
    'low-res INV2 (Tukey, filterFrac 0.05), per series, same w for INV1 and INV2'], ...
    'MotionCorrection', 'FatNav, retroMoCoBox', 'FatNavResolution_mm', fatNavResolution, ...
    'PartialFourierReconstruction', 'zero-fill (retroMoCoBox default)', ...
    'VoxelToWorld', 'from the raw-data header (slab orientation, in-plane rotation and position)');
end

function [affine, matrixXyz] = retromocobox_affine(header)
% SPM voxel-to-world matrix (1-based voxels, RAS mm) of retroMoCoBox's volumes, from the raw-data header.
% Slab normal sNormal (Siemens patient coordinates = DICOM LPS), in-plane rotation, FOV centre sPosition;
% axis permutation as in retroMoCoBox's reconstructSiemensVolume, flipAxes_xyz [0 0 1]; offset of the FFT
% centre [0 0 0.5] voxel (read, phase, slab), verified against scanner DICOM (0.9 mm data).
measYaps = header.MeasYaps;
slab     = measYaps.sSliceArray.asSlice{1};
normal   = vec3(slab.sNormal);
centre   = [0 0 0]';
if isfield(slab, 'sPosition')
    centre = vec3(slab.sPosition);
end
inPlaneRotation = 0;
if isfield(slab, 'dInPlaneRot')
    inPlaneRotation = slab.dInPlaneRot;
end
% --- read and phase directions (Siemens GSL convention) ---
normalReordered            = [normal(2) normal(3) normal(1)];
% 1 coronal, 2 transverse, 3 sagittal (retroMoCoBox)
baseOrientation       = find(normalReordered == max(normalReordered), 1);
[~, orientationClass] = max(abs(normal));                                 % 1 sag, 2 cor, 3 tra (Siemens)
P0s            = {[-normal(2) normal(1) 0]', [normal(2) -normal(1) 0]', [0 normal(3) -normal(2)]'};
P0             = P0s{orientationClass} / norm(P0s{orientationClass});
R0             = cross(P0, normal);
phaseDirection = cos(inPlaneRotation) * P0 + sin(inPlaneRotation) * R0;
readDirection  = -sin(inPlaneRotation) * P0 + cos(inPlaneRotation) * R0;
% --- axis permutation of retroMoCoBox ---
axisOrders = {[2 3 1], [1 3 2]; [1 2 3], [2 1 3]; [3 2 1], [3 1 2]};
axisOrder  = axisOrders{baseOrientation, 1 + ((inPlaneRotation * 180 / pi) >= 45)};
% --- raw voxel (read, phase, slab) -> LPS ---
matrixRps    = [measYaps.sKSpace.lBaseResolution measYaps.sKSpace.lPhaseEncodingLines measYaps.sKSpace.lPartitions]';
voxelSizeRps = [slab.dReadoutFOV slab.dPhaseFOV slab.dThickness]' ./ matrixRps;
A            = [readDirection, -phaseDirection, -normal] * diag(voxelSizeRps);
translation  = centre - A * (matrixRps / 2 + 1 + [0 0 0.5]');
% --- output voxel (x, y, z) -> raw voxel; z flipped (flipAxes_xyz [0 0 1]) ---
matrixXyz         = matrixRps(axisOrder);
permutation       = zeros(4);
permutation(4, 4) = 1;
flipAxes          = [0 0 1];
for k = 1:3
    axisIndex       = axisOrder(k);
    permutation(axisIndex, k) = 1 - 2 * flipAxes(k);
    permutation(axisIndex, 4) = flipAxes(k) * (matrixXyz(k) + 2);
end
% --- LPS -> RAS ---
affine = diag([-1 -1 1 1]) * [A translation; 0 0 0 1] * permutation;
end

function header = twix_hdr_lastmeas(fileName)
% Header of the last measurement of a multi-raid twix file (the image measurement; the first is AdjCoilSens).
% retroMoCoBox's mapVBVD_hdrOnly returns the first header for every measurement. read_twix_hdr is from mapVBVD.
fileId    = fopen(fileName, 'r', 'l', 'US-ASCII');
closeFile = onCleanup(@() fclose(fileId));
fread(fileId, 1, 'uint32');
nMeasurements = fread(fileId, 1, 'uint32');                            % number of measurements
fseek(fileId, 8 + 152 * (nMeasurements - 1) + 8, 'bof');
offset = fread(fileId, 1, 'uint64');                       % start of the last one
fseek(fileId, offset, 'bof');
fread(fileId, 1, 'uint32');
header = read_twix_hdr(fileId);
end

function vector = vec3(coordinates)
% [Sag; Cor; Tra] of a Siemens vector struct (missing components are 0).
names  = {'dSag', 'dCor', 'dTra'};
vector = zeros(3, 1);
for k = 1:3
    if isfield(coordinates, names{k})
        vector(k) = coordinates.(names{k});
    end
end
end

function value = field(structure, name, default)
% A header field, or the default when it is absent.
value = default;
if isstruct(structure) && isfield(structure, name)
    value = structure.(name);
    if iscell(value)
        value = value{1};
    end
end
end
