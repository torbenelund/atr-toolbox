function files = segment_r1(R1File, outputFolder, options)
%SEGMENT_R1 SPM unified segmentation of an R1 map into grey matter, white matter and CSF.
%   files = atr.segment_r1(R1File, outputFolder) segments the R1 map R1File (.nii or .nii.gz, s^-1) with SPM and writes
%   the native tissue maps c1 (GM), c2 (WM) and c3 (CSF) to outputFolder as <name>_c1.nii, <name>_c2.nii, <name>_c3.nii,
%   where <name> is the file name of R1File without extension. files is a 1-by-3 cell of the written file names.
%   R1 has grey/white contrast without receive bias, so the bias field is strongly regularised; the input is clipped
%   to [0 3] s^-1 first, because fat and noise above 3 s^-1 would otherwise dominate the intensity model.
%   Segmenting R1 (not |INV2|, UNI or a T1-weighted image) keeps the deep, strongly myelinated cortex in GM.
%   The maps are uint8 with scaling 1/255, as SPM writes them; read them with atr.read_image.
%
%   Options
%     'Clip'      intensity range of the input [s^-1] (default [0 3])
%     'BiasReg'   SPM bias regularisation (default 10)
%     'BiasFWHM'  SPM bias FWHM [mm] (default 150)
%     'NGauss'    Gaussians per tissue class of the TPM (default [1 1 2 3 4 2])
%     'TPM'       tissue probability map (default TPM.nii of the SPM on the path)
%
%   Example
%     files = atr.segment_r1('sub-01_desc-ATR1DB1c_R1map.nii', 'seg');
%     gm = atr.read_image(files{1});
%
%   See also atr.lookup, atr.read_image.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    R1File (1, :) char
    outputFolder (1, :) char
    options.Clip (1, 2) double     = [0 3]
    options.BiasReg (1, 1) double  = 10
    options.BiasFWHM (1, 1) double = 150
    options.NGauss (1, 6) double   = [1 1 2 3 4 2]
    options.TPM (1, :) char        = ''
end

% --- SPM must be on the path ---
if exist('spm_jobman', 'file') ~= 2
    error('atr:spm', 'SPM is needed: run atr_setup(''SPM'', folder) first.');
end
spm('defaults', 'fmri');
spm_jobman('initcfg');
tissueProbabilityMap = options.TPM;
if isempty(tissueProbabilityMap)
    tissueProbabilityMap = fullfile(spm('dir'), 'tpm', 'TPM.nii');
end

% --- clipped copy of the R1 map in a temporary folder (SPM writes next to its input) ---
work = tempname;
mkdir(work);
cleanup          = onCleanup(@() rmdir(work, 's'));
input            = fullfile(work, 'R1seg.nii');
info             = niftiinfo(R1File);
info.Filename    = input;
info.Filemoddate = '';
niftiwrite(single(min(max(niftiread(R1File), options.Clip(1)), options.Clip(2))), input, info);

% --- one channel, no bias-corrected output ---
job.spm.spatial.preproc.channel.vols     = {[input ',1']};
job.spm.spatial.preproc.channel.biasreg  = options.BiasReg;
job.spm.spatial.preproc.channel.biasfwhm = options.BiasFWHM;
job.spm.spatial.preproc.channel.write    = [0 0];

% --- six tissue classes; native maps of GM, WM and CSF only ---
for k = 1:6
    job.spm.spatial.preproc.tissue(k).tpm    = {sprintf('%s,%d', tissueProbabilityMap, k)};
    job.spm.spatial.preproc.tissue(k).ngaus  = options.NGauss(k);
    job.spm.spatial.preproc.tissue(k).native = [k <= 3, 0];
    job.spm.spatial.preproc.tissue(k).warped = [0 0];
end

% --- SPM's default warping, no deformation fields written ---
job.spm.spatial.preproc.warp.mrf     = 1;
job.spm.spatial.preproc.warp.cleanup = 1;
job.spm.spatial.preproc.warp.reg     = [0 0.001 0.5 0.05 0.2];
job.spm.spatial.preproc.warp.affreg  = 'mni';
job.spm.spatial.preproc.warp.fwhm    = 0;
job.spm.spatial.preproc.warp.samp    = 3;
job.spm.spatial.preproc.warp.write   = [0 0];
spm_jobman('run', {job});

% --- move c1-c3 to the output folder under the input's name ---
if ~exist(outputFolder, 'dir')
    mkdir(outputFolder);
end
[~, name] = fileparts(R1File);
name      = erase(name, '.nii');
files     = cell(1, 3);
for k = 1:3
    files{k} = fullfile(outputFolder, sprintf('%s_c%d.nii', name, k));
    movefile(fullfile(work, sprintf('c%dR1seg.nii', k)), files{k});
end
end
