function files = recon_mp2rage(rawFile, outPrefix, opts)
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
    opts.Kind (1, :) char {mustBeMember(opts.Kind, {'MP2RAGE', 'TB1SRGE'})} = 'MP2RAGE'
    opts.RetroMoCoBox (1, :) char
    opts.MIRT (1, :) char
    opts.SPM (1, :) char
    opts.MotionPrefix (1, :) char     = ''
    opts.WorkDir (1, :) char          = ''
    opts.FatNavRes_mm (1, 1) double   = 4
    opts.RamLevel (1, :) char         = 'highRAM'
    opts.ParpoolSize double           = []
    opts.GrappaThreads (1, 1) logical = true
    opts.GrappaSolver (1, :) char {mustBeMember(opts.GrappaSolver, {'normal', 'pinv'})} = 'normal'
    opts.Metal (1, 1) logical      = false
    opts.Compress (1, 1) logical   = true
    opts.HeaderOnly (1, 1) logical = false
end

% --- retroMoCoBox, SPM, MIRT and the patch (first on the path) ---
root = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(opts.RetroMoCoBox));

% --- header only: geometry and sidecars without reconstruction ---
if opts.HeaderOnly
    hdr          = twix_hdr_lastmeas(rawFile);
    files.affine = retromocobox_affine(hdr);
    for inv = 1:2
        files.(sprintf('sidecar%d', inv)) = bids_sidecar(hdr, inv, opts.Kind, retroMocoBoxVersion(), opts.FatNavRes_mm);
    end
    return
end
addpath(opts.SPM);
addpath(fullfile(root, 'recon_patch'), opts.MIRT, '-begin');
assert(exist('interp3_table_adj_mex', 'file') == 3, 'atr:recon', 'MIRT MEX files not found for %s.', mexext);
assert(contains(which('reconstructSiemensMPRAGEvolume'), 'recon_patch'), 'atr:recon', ...
    'The patched reconstructSiemensMPRAGEvolume is not first on the path.');

% --- working folder ---
work = opts.WorkDir;
if isempty(work)
    work = tempname;
end
if ~exist(work, 'dir'), mkdir(work); end
[~, tag] = fileparts(outPrefix);

% --- retroMoCoBox settings ---
rp = getDefaultReconPars(opts.RamLevel);
if ~isempty(opts.ParpoolSize)
    rp.parpoolSize = opts.ParpoolSize;
end
rp.bZipNIFTIs              = 0;
rp.rawDataFile             = rawFile;
rp.outRoot                 = work;
rp.tempRoot                = work;
rp.outFolderPrefix         = tag;
rp.coilCombineMethod       = 'lowres';
rp.FatNavRes_mm            = opts.FatNavRes_mm;
rp.bApplyFatNavNeckMasking = 0;                         % retroMoCoBox's neck mask exists only for 2 mm FatNavs

% --- options of the patch: retroMoCoBox rejects unknown reconPars fields, so they go through root appdata ---
setappdata(groot, 'atrUseMetal', opts.Metal);
setappdata(groot, 'atrGrappaThreads', opts.GrappaThreads);
setappdata(groot, 'atrGrappaSolve', opts.GrappaSolver);
setappdata(groot, 'atrExportMotion', false);
cleanApp = onCleanup(@() cellfun(@(n) rmappdata(groot, n), ...
    {'atrUseMetal', 'atrGrappaThreads', 'atrGrappaSolve', 'atrExportMotion'}));
reconstructSiemensMP2RAGEwithFatNavs(rp);
clear cleanApp

% --- the newest output folder of this series ---
d           = dir(fullfile(work, [tag '_*']));
d           = d([d.isdir]);
[~, newest] = max([d.datenum]);
reconDir    = fullfile(d(newest).folder, d(newest).name);

% --- complex images with the voxel-to-world matrix from the raw-data header ---
hdr       = twix_hdr_lastmeas(rawFile);
[M, dims] = retromocobox_affine(hdr);
outDir    = fileparts(outPrefix);
if ~isempty(outDir) && ~exist(outDir, 'dir'), mkdir(outDir); end
for inv = 1:2
    for part = {'real', 'imag'}
        src = fullfile(reconDir, 'complex', sprintf('moco_inv-%d_part-%s.nii', inv, part{1}));
        dst = sprintf('%s_inv-%d_part-%s_%s.nii', outPrefix, inv, part{1}, opts.Kind);
        movefile(src, dst);
        V = spm_vol(dst);
        assert(isequal(V.dim, dims(:)'), 'atr:recon', 'Dimension mismatch in %s.', dst);
        spm_get_space(dst, M);
        % optional compression
        if opts.Compress
            gzip(dst);
            delete(dst);
            dst = [dst '.gz'];
        end
        files.(sprintf('inv%d_%s', inv, part{1})) = dst;
    end
end

% --- BIDS sidecars (one per inversion) ---
for inv = 1:2
    files.(sprintf('sidecar%d', inv)) = sprintf('%s_inv-%d_%s.json', outPrefix, inv, opts.Kind);
    side = bids_sidecar(hdr, inv, opts.Kind, rp.retroMocoBoxVersion, opts.FatNavRes_mm);
    writelines(jsonencode(side, 'PrettyPrint', true), files.(sprintf('sidecar%d', inv)));
end

% --- FatNav transforms (MP2RAGE only) ---
motion = dir(fullfile(reconDir, 'motion_parameters_spm_*.mat'));
if ~isempty(motion) && strcmp(opts.Kind, 'MP2RAGE')
    m   = load(fullfile(motion(1).folder, motion(1).name), 'MPos', 'fitpars');
    out = struct('Description', ['FatNav rigid transforms (4 x 4, one per navigator, retroMoCoBox MPos.mats) ' ...
        'and fit parameters (translations mm, rotations deg)'], 'mats', permute(m.MPos.mats, [3 1 2]), ...
        'fitpars', m.fitpars');
    motionPrefix = opts.MotionPrefix;
    if isempty(motionPrefix)
        motionPrefix = outPrefix;
    end
    if ~exist(fileparts(motionPrefix), 'dir'), mkdir(fileparts(motionPrefix)); end
    files.motion = [motionPrefix '_desc-FatNav_motion.json'];
    writelines(jsonencode(out), files.motion);
end

% --- retroMoCoBox's working output is not kept ---
rmdir(reconDir, 's');
end

function out = bids_sidecar(hdr, inv, kind, version, fatNavRes)
% BIDS sidecar of one inversion from the twix header: seconds and degrees, header facts, reconstruction.
MY      = hdr.MeasYaps;
sl      = MY.sSliceArray.asSlice{1};
ks      = MY.sKSpace;
pf      = containers.Map({1, 2, 4, 8, 16}, {0.5, 5 / 8, 0.75, 7 / 8, 1});
pfSlice = pf(ks.ucSlicePartialFourier);
% --- scanner and sequence ---
out                        = struct();
out.MagneticFieldStrength  = 3;
out.Manufacturer           = 'Siemens';
out.ManufacturersModelName = 'Prisma_fit';
out.ProtocolName           = MY.tProtocolName;
out.PulseSequenceType      = kind;
out.MRAcquisitionType      = '3D';
% --- timing and flip angles (ms -> s as in the published sidecars) ---
out.RepetitionTimePreparation = MY.alTR{1} / 1e6;
out.RepetitionTimeExcitation  = (hdr.Config.EchoSpacing / 1e3) / 1e3;
TI                            = [MY.alTI{1} MY.alTI{2}] / 1e3;
FA                            = [MY.adFlipAngleDegree{1} MY.adFlipAngleDegree{2}];
out.InversionTime             = TI(inv) / 1e3;
out.FlipAngle                 = FA(inv);
out.EchoTime                  = (MY.alTE{1} / 1e3) / 1e3;
% --- acceleration, matrix, field of view ---
out.ParallelReductionFactorInPlane = field(MY.sPat, 'lAccelFactPE', 1);
out.PartialFourier                 = pfSlice;
out.PartialFourierDirection        = 'partition';
out.NumberShots                    = ks.lPartitions * pfSlice;
out.AcquisitionMatrix              = [ks.lBaseResolution ks.lPhaseEncodingLines ks.lPartitions];
out.FieldOfView_mm                 = [sl.dReadoutFOV sl.dPhaseFOV sl.dThickness];
out.DwellTime                      = (MY.sRXSPEC.alDwellTime{1} / 1e3) / 1e6;
out.TurboFactor                    = field(MY.sFastImaging, 'lTurboFactor', NaN);
out.ExcitationMode                 = 'non-selective';
if strcmp(kind, 'TB1SRGE')
    out.Preparation = 'saturation (InversionTime is the saturation delay)';
else
    out.InversionPulse = 'adiabatic';
end
% --- header facts that are not in the images (the raw data are not shared) ---
pulses                              = MY.sTXSPEC.aRFPULSE;
out.ReceiveCoilChannels             = numel(MY.sCoilSelectMeas.aRxCoilSelectData{1}.asList);
out.TotalScanTime                   = MY.lTotalScanTimeSec;
out.PreparationPulseAmplitude_V     = pulses{1}.flAmplitude;
out.ExcitationPulseAmplitude_V      = pulses{end}.flAmplitude;
out.TransmitterReferenceAmplitude_V = hdr.Dicom.flTransRefAmpl;
out.ProtocolReferenceAmplitude_V    = MY.sTXSPEC.asNucleusInfo{1}.flReferenceAmplitude;
% --- reconstruction ---
out.Reconstruction = struct('Software', sprintf('retroMoCoBox %s with the ATR patch (complex coil combination)', ...
    version), 'CoilCombination', ['retroMoCoBox lowres: sum_c I_c conj(w_c)/sqrt(sum_c |w_c|^2), w_c = ' ...
    'low-res INV2 (Tukey, filterFrac 0.05), per series, same w for INV1 and INV2'], ...
    'MotionCorrection', 'FatNav, retroMoCoBox', 'FatNavResolution_mm', fatNavRes, ...
    'PartialFourierReconstruction', 'zero-fill (retroMoCoBox default)', ...
    'VoxelToWorld', 'from the raw-data header (slab orientation, in-plane rotation and position)');
end

function [M, Hxyz] = retromocobox_affine(hdr)
% SPM voxel-to-world matrix (1-based voxels, RAS mm) of retroMoCoBox's volumes, from the raw-data header.
% Slab normal sNormal (Siemens patient coordinates = DICOM LPS), in-plane rotation, FOV centre sPosition;
% axis permutation as in retroMoCoBox's reconstructSiemensVolume, flipAxes_xyz [0 0 1]; offset of the FFT
% centre [0 0 0.5] voxel (read, phase, slab), verified against scanner DICOM (0.9 mm data).
MY = hdr.MeasYaps;
sl = MY.sSliceArray.asSlice{1};
n  = vec3(sl.sNormal);
c  = [0 0 0]';
if isfield(sl, 'sPosition'), c = vec3(sl.sPosition); end
th = 0;
if isfield(sl, 'dInPlaneRot'), th = sl.dInPlaneRot; end
% --- read and phase directions (Siemens GSL convention) ---
allN            = [n(2) n(3) n(1)];
baseOrientation = find(allN == max(allN), 1);           % 1 coronal, 2 transverse, 3 sagittal (retroMoCoBox)
[~, cls]        = max(abs(n));                                 % 1 sag, 2 cor, 3 tra (Siemens)
P0s             = {[-n(2) n(1) 0]', [n(2) -n(1) 0]', [0 n(3) -n(2)]'};
P0              = P0s{cls} / norm(P0s{cls});
R0              = cross(P0, n);
phaseDir        = cos(th) * P0 + sin(th) * R0;
readDir         = -sin(th) * P0 + cos(th) * R0;
% --- axis permutation of retroMoCoBox ---
perms       = {[2 3 1], [1 3 2]; [1 2 3], [2 1 3]; [3 2 1], [3 1 2]};
permutedims = perms{baseOrientation, 1 + ((th * 180 / pi) >= 45)};
% --- raw voxel (read, phase, slab) -> LPS ---
Hrps   = [MY.sKSpace.lBaseResolution MY.sKSpace.lPhaseEncodingLines MY.sKSpace.lPartitions]';
voxRps = [sl.dReadoutFOV sl.dPhaseFOV sl.dThickness]' ./ Hrps;
A      = [readDir, -phaseDir, -n] * diag(voxRps);
t      = c - A * (Hrps / 2 + 1 + [0 0 0.5]');
% --- output voxel (x, y, z) -> raw voxel; z flipped (flipAxes_xyz [0 0 1]) ---
Hxyz    = Hrps(permutedims);
P       = zeros(4);
P(4, 4) = 1;
flip    = [0 0 1];
for k = 1:3
    a       = permutedims(k);
    P(a, k) = 1 - 2 * flip(k);
    P(a, 4) = flip(k) * (Hxyz(k) + 2);
end
% --- LPS -> RAS ---
M = diag([-1 -1 1 1]) * [A t; 0 0 0 1] * P;
end

function hdr = twix_hdr_lastmeas(filename)
% Header of the last measurement of a multi-raid twix file (the image measurement; the first is AdjCoilSens).
% retroMoCoBox's mapVBVD_hdrOnly returns the first header for every measurement. read_twix_hdr is from mapVBVD.
fid       = fopen(filename, 'r', 'l', 'US-ASCII');
closeFile = onCleanup(@() fclose(fid));
fread(fid, 1, 'uint32');
n = fread(fid, 1, 'uint32');                            % number of measurements
fseek(fid, 8 + 152 * (n - 1) + 8, 'bof');
offset = fread(fid, 1, 'uint64');                       % start of the last one
fseek(fid, offset, 'bof');
fread(fid, 1, 'uint32');
hdr = read_twix_hdr(fid);
end

function v = vec3(s)
% [Sag; Cor; Tra] of a Siemens vector struct (missing components are 0).
names = {'dSag', 'dCor', 'dTra'};
v     = zeros(3, 1);
for k = 1:3
    if isfield(s, names{k}), v(k) = s.(names{k}); end
end
end

function v = field(s, name, default)
% A header field, or the default when it is absent.
v = default;
if isstruct(s) && isfield(s, name)
    v = s.(name);
    if iscell(v)
        v = v{1};
    end
end
end
