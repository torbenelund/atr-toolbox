classdef recon
%RECON Optional complex reconstruction of MP2RAGE and Sa2RAGE raw data with retroMoCoBox (FatNav motion correction).
%   atr.recon.reconstruct   complex, motion-corrected INV1/INV2 images with BIDS names, sidecars and FatNav motion
%   atr.recon.read_header   voxel-to-world matrix and BIDS sidecars from the raw-data header only
%   help atr.recon.<name> gives the details of each.
%   The patched retroMoCoBox files in recon_patch/ (GPL-3) keep the complex coil-combined images.
%
%   Example
%     atr.recon.reconstruct('meas_MID00042_MP2RAGE.dat', 'bids/sub-01/ses-1/anat/sub-01_ses-1_acq-A900', ...
%         'RetroMoCoBox', '/path/to/retroMoCoBox', 'MIRT', '/path/to/mirt_mex', 'SPM', '/path/to/spm25');
%
%   See also atr.io.find_series, atr.run_bids.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function files = reconstruct(rawFile, outPrefix, options)
        %RECONSTRUCT Complex, FatNav motion-corrected INV1/INV2 images of an MP2RAGE or Sa2RAGE series.
        %   files = atr.recon.reconstruct(rawFile, outPrefix, 'RetroMoCoBox', folder, 'MIRT', folder, 'SPM', folder)
        %   files = atr.recon.reconstruct(..., Name, Value)
        %
        %   The raw data are reconstructed with retroMoCoBox (Gallichan): GRAPPA, zero-filled partial Fourier, FatNav
        %   motion correction and the 'lowres' coil combination, whose coil weights (low-resolution INV2 per coil) are
        %   the same for INV1 and INV2, so the relative phase of the two images is kept. The patched files in
        %   recon_patch/
        %   (GPL-3) keep the complex coil-combined images, which retroMoCoBox itself discards. The voxel-to-world matrix
        %   is set from the raw-data header, because retroMoCoBox writes none. One series at a time: retroMoCoBox starts
        %   its own parallel pool with a large memory use (about 64 GB at 0.6 mm).
        %
        %   Inputs
        %     rawFile         file name of the Siemens raw data (twix .dat; read only)
        %     outPrefix       start of the output file names, e.g. 'bids/sub-01/ses-1/anat/sub-01_ses-1_acq-A900'
        %
        %   Options
        %     'RetroMoCoBox'  folder of retroMoCoBox 1.0.2dev (required)
        %     'MIRT'          folder with the MIRT table MEX files for this platform (required)
        %     'SPM'           folder of SPM (required)
        %     'Kind'          'MP2RAGE' (default) or 'TB1SRGE' (Sa2RAGE; adds the flip entity to the names)
        %     'MotionPrefix'  start of the name of the FatNav motion file (default outPrefix; a derivatives folder
        %                     is recommended)
        %     'WorkDir'       retroMoCoBox's working folder (default: a temporary folder, deleted afterwards; a given
        %                     folder is kept, only the series' output folder in it is deleted)
        %     'FatNavRes_mm'  FatNav resolution [mm] (default 4, the 3 T FatNavs; retroMoCoBox would choose 2)
        %     'RamLevel'      retroMoCoBox RAM level (default 'highRAM')
        %     'ParpoolSize'   number of workers (default []: all cores)
        %     'GrappaThreads' GRAPPA slice loop on a thread pool (default true; same result, about 4x faster)
        %     'GrappaSolver'  'normal' (default; normal equations, 18x faster, images within 1e-6) or 'pinv'
        %                     (retroMoCoBox's pseudo-inverse, bit-identical to retroMoCoBox)
        %     'Metal'         gridding of the motion-correcting NUFFT on the Apple GPU (default false; needs
        %                     build_metal)
        %     'Compress'      write .nii.gz (default true)
        %
        %   Outputs
        %     files           struct of the file names written:
        %       .inv1_real, .inv1_imag, .inv2_real, .inv2_imag
        %                     NIfTI file names <outPrefix>_inv-<1|2>_part-<real|imag>_<Kind>.nii.gz (float32)
        %       .sidecar1, .sidecar2
        %                     BIDS JSON sidecar file names <outPrefix>_inv-<1|2>_<Kind>.json (sequence parameters and
        %                     header facts, no file names or dates)
        %       .motion       JSON file name <MotionPrefix>_desc-FatNav_motion.json of the FatNav transforms (MP2RAGE)
        %
        %   Example
        %     files = atr.recon.reconstruct('meas_MID00042_MP2RAGE.dat', ...
        %         'bids/sub-01/ses-1/anat/sub-01_ses-1_acq-A900', 'RetroMoCoBox', '/path/to/retroMoCoBox', 'MIRT',
        %         '/path/to/mirt_mex', 'SPM', '/path/to/spm25');
        %
        %   See also atr.recon.read_header, atr.run_bids.

        arguments
            rawFile (1, :) char {mustBeFile}
            outPrefix (1, :) char
            options.RetroMoCoBox (1, :) char {mustBeFolder}
            options.MIRT (1, :) char {mustBeFolder}
            options.SPM (1, :) char {mustBeFolder}
            options.Kind (1, :) char {mustBeMember(options.Kind, {'MP2RAGE', 'TB1SRGE'})}             = 'MP2RAGE'
            options.MotionPrefix (1, :) char                                                          = ''
            options.WorkDir (1, :) char                                                               = ''
            options.FatNavRes_mm (1, 1) double                                                        = 4
            options.RamLevel (1, :) char                                                              = 'highRAM'
            options.ParpoolSize double                                                                = []
            options.GrappaThreads (1, 1) logical                                                      = true
            options.GrappaSolver (1, :) char {mustBeMember(options.GrappaSolver, {'normal', 'pinv'})} = 'normal'
            options.Metal (1, 1) logical                                                              = false
            options.Compress (1, 1) logical                                                           = true
        end

        % --- the three folders are needed; a missing one is named before anything runs ---
        for required = {'RetroMoCoBox', 'MIRT', 'SPM'}
            if ~isfield(options, required{1})
                error('atr:recon', 'Option ''%s'' is required (the folder of %s).', required{1}, required{1});
            end
        end

        % --- retroMoCoBox, SPM, MIRT and the patch (first on the path) ---
        toolboxRoot = fileparts(fileparts(mfilename('fullpath')));
        addpath(genpath(options.RetroMoCoBox));
        addpath(options.SPM);
        addpath(fullfile(toolboxRoot, 'recon_patch'), options.MIRT, '-begin');
        assert(exist('interp3_table_adj_mex', 'file') == 3, 'atr:recon', 'MIRT MEX files not found for %s.', mexext);
        assert(contains(which('reconstructSiemensMPRAGEvolume'), 'recon_patch'), 'atr:recon', ...
            'The patched reconstructSiemensMPRAGEvolume is not first on the path.');

        % --- working folder: a temporary one is deleted afterwards ---
        workFolder = options.WorkDir;
        if isempty(workFolder)
            workFolder    = tempname;
            removeWorkDir = onCleanup(@() rmdir(workFolder, 's'));
        end
        if ~exist(workFolder, 'dir')
            mkdir(workFolder);
        end
        [~, tag] = fileparts(outPrefix);

        % --- retroMoCoBox settings ---
        reconParameters = getDefaultReconPars(options.RamLevel);
        if ~isempty(options.ParpoolSize)
            reconParameters.parpoolSize = options.ParpoolSize;
        end
        reconParameters.bZipNIFTIs        = 0;
        reconParameters.rawDataFile       = rawFile;
        reconParameters.outRoot           = workFolder;
        reconParameters.tempRoot          = workFolder;
        reconParameters.outFolderPrefix   = tag;
        reconParameters.coilCombineMethod = 'lowres';
        reconParameters.FatNavRes_mm      = options.FatNavRes_mm;

        % retroMoCoBox's neck mask exists only for 2 mm FatNavs
        reconParameters.bApplyFatNavNeckMasking = 0;

        % --- options of the patch: retroMoCoBox rejects unknown reconPars fields, so they go through groot ---
        appNames = {'atrUseMetal', 'atrGrappaThreads', 'atrGrappaSolve', 'atrExportMotion'};
        setappdata(groot, 'atrUseMetal', options.Metal);
        setappdata(groot, 'atrGrappaThreads', options.GrappaThreads);
        setappdata(groot, 'atrGrappaSolve', options.GrappaSolver);
        setappdata(groot, 'atrExportMotion', false);
        cleanAppData = onCleanup(@() cellfun(@(appName) rmappdata(groot, appName), appNames));
        reconstructSiemensMP2RAGEwithFatNavs(reconParameters);
        clear cleanAppData

        % --- the newest output folder of this series ---
        outputFolders = dir(fullfile(workFolder, [tag '_*']));
        outputFolders = outputFolders([outputFolders.isdir]);
        if isempty(outputFolders)
            error('atr:recon', 'retroMoCoBox wrote no output folder %s_* in %s.', tag, workFolder);
        end
        [~, iNewest] = max([outputFolders.datenum]);
        reconFolder  = fullfile(outputFolders(iNewest).folder, outputFolders(iNewest).name);

        % --- voxel-to-world matrix from the raw-data header, and the output folder ---
        header               = twix_last_header(rawFile);
        [affine, dimensions] = siemens_affine(header);
        outputFolder         = fileparts(outPrefix);
        if ~isempty(outputFolder) && ~exist(outputFolder, 'dir')
            mkdir(outputFolder);
        end

        % --- BIDS entities of the two images: inv-1/2, for a Sa2RAGE also flip-1/2 ---
        inversionEntities = @(inversion) sprintf('_inv-%d', inversion);
        if strcmp(options.Kind, 'TB1SRGE')
            inversionEntities = @(inversion) sprintf('_flip-%d_inv-%d', inversion, inversion);
        end

        % --- complex images under BIDS names, with the matrix from the header ---
        for inversion = 1:2
            for part = {'real', 'imag'}
                source      = fullfile(reconFolder, 'complex', sprintf('moco_inv-%d_part-%s.nii', inversion, part{1}));
                destination = sprintf('%s%s_part-%s_%s.nii', outPrefix, inversionEntities(inversion), part{1}, ...
                    options.Kind);
                movefile(source, destination);
                writtenVolume = spm_vol(destination);
                assert(isequal(writtenVolume.dim, dimensions(:)'), 'atr:recon', 'Dimension mismatch in %s.', ...
                    destination);
                spm_get_space(destination, affine);
                set_nifti_units(destination);

                % optional compression
                if options.Compress
                    gzip(destination);
                    delete(destination);
                    destination = [destination '.gz']; %#ok<AGROW> the name of the compressed file
                end
                files.(sprintf('inv%d_%s', inversion, part{1})) = destination;
            end
        end

        % --- BIDS sidecars (one per inversion) ---
        for inversion = 1:2
            sidecarField         = sprintf('sidecar%d', inversion);
            files.(sidecarField) = sprintf('%s%s_%s.json', outPrefix, inversionEntities(inversion), options.Kind);
            sidecar = bids_sidecar(header, inversion, options.Kind, reconParameters.retroMocoBoxVersion, ...
                options.FatNavRes_mm);
            writelines(jsonencode(sidecar, 'PrettyPrint', true), files.(sidecarField));
        end

        % --- FatNav transforms (MP2RAGE only) ---
        motionFiles = dir(fullfile(reconFolder, 'motion_parameters_spm_*.mat'));
        if ~isempty(motionFiles) && strcmp(options.Kind, 'MP2RAGE')
            motionData = load(fullfile(motionFiles(1).folder, motionFiles(1).name), 'MPos', 'fitpars');
            motion     = struct('Description', ['FatNav rigid transforms (4 x 4, one per navigator, ' ...
                'retroMoCoBox MPos.mats) and fit parameters (translations mm, rotations deg)'], ...
                'mats', permute(motionData.MPos.mats, [3 1 2]), 'fitpars', motionData.fitpars');

            % next to the images, or under 'MotionPrefix'
            motionPrefix = options.MotionPrefix;
            if isempty(motionPrefix)
                motionPrefix = outPrefix;
            end
            motionFolder = fileparts(motionPrefix);
            if ~isempty(motionFolder) && ~exist(motionFolder, 'dir')
                mkdir(motionFolder);
            end
            files.motion = [motionPrefix '_desc-FatNav_motion.json'];
            writelines(jsonencode(motion), files.motion);
        end

        % --- retroMoCoBox's working output is not kept ---
        rmdir(reconFolder, 's');
        end

        function result = read_header(rawFile, options)
        %READ_HEADER Voxel-to-world matrix and BIDS sidecars of a series from its raw-data header only.
        %   result = atr.recon.read_header(rawFile)
        %   result = atr.recon.read_header(rawFile, Name, Value)
        %
        %   Nothing is reconstructed: only the header of the image measurement is read, with mapVBVD's
        %   read_twix_hdr, which retroMoCoBox contains.
        %
        %   Inputs
        %     rawFile          file name of the Siemens raw data (twix .dat; read only)
        %
        %   Options
        %     'RetroMoCoBox'   folder of retroMoCoBox (default '': already on the path)
        %     'Kind'           'MP2RAGE' (default) or 'TB1SRGE'
        %     'FatNavRes_mm'   FatNav resolution [mm] written to the sidecars (default 4)
        %
        %   Outputs
        %     result           struct:
        %       .affine        4 x 4 SPM voxel-to-world matrix (1-based voxels, RAS mm) of the images
        %                      atr.recon.reconstruct writes
        %       .matrix        3 x 1, their dimensions in voxels
        %       .sidecar1, .sidecar2   structs of the BIDS sidecars of the two inversions
        %
        %   Example
        %     result = atr.recon.read_header('meas_MID00042_MP2RAGE.dat', 'RetroMoCoBox', '/path/to/retroMoCoBox');
        %
        %   See also atr.recon.reconstruct.

        arguments
            rawFile (1, :) char {mustBeFile}
            options.RetroMoCoBox (1, :) char                                          = ''
            options.Kind (1, :) char {mustBeMember(options.Kind, {'MP2RAGE', 'TB1SRGE'})} = 'MP2RAGE'
            options.FatNavRes_mm (1, 1) double                                        = 4
        end

        % --- mapVBVD's header reader from retroMoCoBox ---
        if ~isempty(options.RetroMoCoBox)
            addpath(genpath(options.RetroMoCoBox));
        end
        if exist('read_twix_hdr', 'file') ~= 2
            error('atr:recon', 'read_twix_hdr (mapVBVD in retroMoCoBox) is not on the path: give ''RetroMoCoBox''.');
        end

        % --- geometry and the two sidecars ---
        header                          = twix_last_header(rawFile);
        [result.affine, result.matrix] = siemens_affine(header);
        for inversion = 1:2
            result.(sprintf('sidecar%d', inversion)) = bids_sidecar(header, inversion, options.Kind, ...
                retroMocoBoxVersion(), options.FatNavRes_mm);
        end
        end

    end
end

% =====================================================================================================================

function sidecar = bids_sidecar(header, inversion, kind, version, fatNavResolution)
% BIDS sidecar of one inversion from the twix header: seconds and degrees, header facts, reconstruction.
measYaps                = header.MeasYaps;
slab                    = measYaps.sSliceArray.asSlice{1};
kSpace                  = measYaps.sKSpace;
partialFourierFractions = containers.Map({1, 2, 4, 8, 16}, {0.5, 5 / 8, 0.75, 7 / 8, 1});
partialFourierSlice     = partialFourierFractions(kSpace.ucSlicePartialFourier);

% --- scanner and sequence (nominal field strength and model from the header) ---
sidecar                        = struct();
sidecar.MagneticFieldStrength  = nominal_field_strength(header);
sidecar.Manufacturer           = 'Siemens';
sidecar.ManufacturersModelName = header_field(header.Dicom, 'ManufacturersModelName', 'unknown');
sidecar.ProtocolName           = measYaps.tProtocolName;
sidecar.PulseSequenceType      = kind;
sidecar.MRAcquisitionType      = '3D';

% --- timing and flip angles (ms -> s as in the published sidecars) ---
sidecar.RepetitionTimePreparation = measYaps.alTR{1} / 1e6;
sidecar.RepetitionTimeExcitation  = (header.Config.EchoSpacing / 1e3) / 1e3;
TI                                = [measYaps.alTI{1} measYaps.alTI{2}] / 1e3;
FA                                = [measYaps.adFlipAngleDegree{1} measYaps.adFlipAngleDegree{2}];
sidecar.InversionTime             = TI(inversion) / 1e3;
sidecar.FlipAngle                 = FA(inversion);
sidecar.EchoTime                  = (measYaps.alTE{1} / 1e3) / 1e3;

% --- acceleration, matrix, field of view ---
sidecar.ParallelReductionFactorInPlane    = header_field(measYaps.sPat, 'lAccelFactPE', 1);
sidecar.ParallelReductionFactorOutOfPlane = header_field(measYaps.sPat, 'lAccelFact3D', 1);
sidecar.PartialFourier                    = partialFourierSlice;
sidecar.PartialFourierDirection           = 'partition';
sidecar.NumberShots                       = kSpace.lPartitions * partialFourierSlice;
sidecar.AcquisitionMatrix                 = [kSpace.lBaseResolution kSpace.lPhaseEncodingLines kSpace.lPartitions];
sidecar.FieldOfView_mm                    = [slab.dReadoutFOV slab.dPhaseFOV slab.dThickness];
sidecar.DwellTime                         = (measYaps.sRXSPEC.alDwellTime{1} / 1e3) / 1e6;
sidecar.TurboFactor                       = header_field(measYaps.sFastImaging, 'lTurboFactor', NaN);
sidecar.ExcitationMode                    = 'non-selective';

% --- preparation: saturation (Sa2RAGE) or the adiabatic inversion of Siemens' MP2RAGE ---
if strcmp(kind, 'TB1SRGE')
    sidecar.Preparation = 'saturation (InversionTime is the saturation delay)';
else
    sidecar.InversionPulse = 'adiabatic';
end

% --- header facts that are not in the images ---
pulses                                  = measYaps.sTXSPEC.aRFPULSE;
sidecar.ReceiveCoilChannels             = numel(measYaps.sCoilSelectMeas.aRxCoilSelectData{1}.asList);
sidecar.TotalScanTime                   = measYaps.lTotalScanTimeSec;
sidecar.PreparationPulseAmplitude_V     = pulses{1}.flAmplitude;
sidecar.ExcitationPulseAmplitude_V      = pulses{end}.flAmplitude;
sidecar.TransmitterReferenceAmplitude_V = header.Dicom.flTransRefAmpl;
sidecar.ProtocolReferenceAmplitude_V    = measYaps.sTXSPEC.asNucleusInfo{1}.flReferenceAmplitude;

% --- recommended BIDS keys from the header (no address, serial number or station name of the scanner) ---
sidecar.InstitutionName = ['Center of Functionally Integrative Neuroscience (CFIN), ' ...
    'Aarhus University, Denmark'];
sidecar.SoftwareVersions             = header_field(header.Dicom, 'SoftwareVersions', 'unknown');
sidecar.SequenceName                 = header_field(header.Config, 'SequenceString', 'unknown');
sidecar.PulseSequenceDetails         = header_field(measYaps, 'tSequenceFileName', 'unknown');
sidecar.ScanningSequence             = header_field(header.Dicom, 'tScanningSequence', 'unknown');
sidecar.SequenceVariant              = header_field(header.Dicom, 'tSequenceVariant', 'unknown');
sidecar.ScanOptions                  = header_field(header.Dicom, 'tScanOptions', 'unknown');
sidecar.ReceiveCoilName              = receive_coil_name(measYaps);
sidecar.ReceiveCoilActiveElements    = header_field(header.Dicom, 'atCoilSelectInfoText', 'unknown');
sidecar.ParallelAcquisitionTechnique = parallel_technique(measYaps);
sidecar.CoilCombinationMethod        = 'retroMoCoBox lowres (adaptive weights from low-resolution INV2)';
sidecar.NonlinearGradientCorrection  = false;

% --- reconstruction ---
sidecar.Reconstruction = struct( ...
    'Software', sprintf('retroMoCoBox %s with the ATR patch (complex coil combination)', version), ...
    'CoilCombination', ['retroMoCoBox lowres: sum_c I_c conj(w_c)/sqrt(sum_c |w_c|^2), w_c = ' ...
    'low-res INV2 (Tukey, filterFrac 0.05), per series, same w for INV1 and INV2'], ...
    'MotionCorrection', 'FatNav, retroMoCoBox', 'FatNavResolution_mm', fatNavResolution, ...
    'PartialFourierReconstruction', 'zero-fill (retroMoCoBox default)', ...
    'VoxelToWorld', 'from the raw-data header (slab orientation, in-plane rotation and position)');
end

function coilName = receive_coil_name(measYaps)
% Name(s) of the receive coil from the coil selection of the measurement, e.g. 'Head_32'.
elements = measYaps.sCoilSelectMeas.aRxCoilSelectData{1}.asList;
coilName = strjoin(unique(cellfun(@(element) string(element.sCoilElementID.tCoilID), elements)), ', ');
coilName = char(coilName);
end

function technique = parallel_technique(measYaps)
% Parallel imaging technique of the measurement (Siemens ucPATMode: 1 none, 2 GRAPPA, 3 mSENSE).
techniques = containers.Map({1, 2, 3}, {'none', 'GRAPPA', 'mSENSE'});
technique  = 'unknown';
patMode    = header_field(measYaps.sPat, 'ucPATMode', NaN);
if isKey(techniques, patMode)
    technique = techniques(patMode);
end
end

function set_nifti_units(file)
% Spatial unit mm and time unit s in a NIfTI-1 header (xyzt_units, byte 123), which retroMoCoBox leaves at 0.
fileId    = fopen(file, 'r+', 'l');
closeFile = onCleanup(@() fclose(fileId));
fseek(fileId, 123, 'bof');
fwrite(fileId, 2 + 8, 'uint8');
clear closeFile
end

function fieldStrength = nominal_field_strength(header)
% Nominal field strength [T] (BIDS) from the header's measured value, e.g. 2.89 T -> 3 T.
nominalValues = [0.55 1.5 3 5 7 9.4 10.5 11.7];
measured      = header_field(header.Dicom, 'flMagneticFieldStrength', NaN);
if isnan(measured)
    fieldStrength = NaN;
    return
end
[~, iNearest] = min(abs(nominalValues - measured));
fieldStrength = nominalValues(iNearest);
end

function [affine, matrixXyz] = siemens_affine(header)
% SPM voxel-to-world matrix (1-based voxels, RAS mm) of retroMoCoBox's volumes, from the raw-data header.
% Slab normal sNormal (Siemens patient coordinates = DICOM LPS), in-plane rotation, FOV centre sPosition; axis
% permutation as in the patched reconstructSiemensMPRAGEvolume, flipAxes_xyz [0 0 1]; offset of the FFT centre
% [0 0 0.5] voxel (read, phase, slab), verified against scanner DICOM (0.9 mm data).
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

% --- main orientation as Siemens' fGSLClassOri: largest |component|, ties go to transverse, then coronal ---
[~, iLargest]    = max(abs(normal([3 2 1])));
orientationClass = 4 - iLargest;                                % 1 sagittal, 2 coronal, 3 transverse

% --- phase and read directions (Siemens GSL convention) ---
P0s            = {[-normal(2) normal(1) 0]', [normal(2) -normal(1) 0]', [0 normal(3) -normal(2)]'};
P0             = P0s{orientationClass} / norm(P0s{orientationClass});
R0             = cross(P0, normal);
phaseDirection = cos(inPlaneRotation) * P0 + sin(inPlaneRotation) * R0;
readDirection  = -sin(inPlaneRotation) * P0 + cos(inPlaneRotation) * R0;

% --- axis permutation of the patched retroMoCoBox: swapped when |rotation| is between 45 and 135 degrees ---
axisOrders        = {[3 2 1], [3 1 2]; [2 3 1], [1 3 2]; [1 2 3], [2 1 3]};
rotationDegrees   = abs(inPlaneRotation * 180 / pi);
isSwapped         = ~(rotationDegrees < 45 || rotationDegrees > 135);
axisOrder         = axisOrders{orientationClass, 1 + isSwapped};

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
for iAxis = 1:3
    rawAxis                 = axisOrder(iAxis);
    permutation(rawAxis, iAxis) = 1 - 2 * flipAxes(iAxis);
    permutation(rawAxis, 4)     = flipAxes(iAxis) * (matrixXyz(iAxis) + 2);
end

% --- LPS -> RAS ---
affine = diag([-1 -1 1 1]) * [A translation; 0 0 0 1] * permutation;
end

function header = twix_last_header(fileName)
% Header of the last measurement of a multi-raid twix file (the image measurement; the first is AdjCoilSens).
% retroMoCoBox's mapVBVD_hdrOnly returns the first header for every measurement. read_twix_hdr is from mapVBVD.
fileId    = fopen(fileName, 'r', 'l', 'US-ASCII');
closeFile = onCleanup(@() fclose(fileId));

% number of measurements, then the offset of the last one in the multi-raid table
fread(fileId, 1, 'uint32');
nMeasurements = fread(fileId, 1, 'uint32');
fseek(fileId, 8 + 152 * (nMeasurements - 1) + 8, 'bof');
offset = fread(fileId, 1, 'uint64');

% its header
fseek(fileId, offset, 'bof');
fread(fileId, 1, 'uint32');
header = read_twix_hdr(fileId);
clear closeFile
end

function vector = vec3(coordinates)
% [Sag; Cor; Tra] of a Siemens vector struct (missing components are 0).
names  = {'dSag', 'dCor', 'dTra'};
vector = zeros(3, 1);
for iComponent = 1:3
    if isfield(coordinates, names{iComponent})
        vector(iComponent) = coordinates.(names{iComponent});
    end
end
end

function value = header_field(structure, name, default)
% A header field, or the default when it is absent.
value = default;
if isstruct(structure) && isfield(structure, name)
    value = structure.(name);
    if iscell(value)
        value = value{1};
    end
end
end
