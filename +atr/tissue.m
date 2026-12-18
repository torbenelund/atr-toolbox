classdef tissue
%TISSUE Masks and tissue maps: the head mask of a series and the SPM segmentation of an R1 map.
%   atr.tissue.head_mask   head mask from the signal power of the two images
%   atr.tissue.segment     SPM25 unified segmentation of an R1 map into GM, WM and CSF
%   help atr.tissue.<name> gives the details of each.
%
%   Example
%     head  = atr.tissue.head_mask(I1, I2);
%     files = atr.tissue.segment('sub-01_desc-ATR1DB1c_R1map.nii.gz', 'seg');
%
%   See also atr.run_bids.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function head = head_mask(I1, I2, options)
        %HEAD_MASK Head mask of an MP2RAGE (or Sa2RAGE) series from the signal power of its two images.
        %   head = atr.tissue.head_mask(I1, I2)
        %   head = atr.tissue.head_mask(I1, I2, 'Factor', factor, 'Percentile', percentile)
        %
        %   Inputs
        %     I1, I2         3-D arrays of the two inversion images (equal sizes), complex or real
        %
        %   Options
        %     'Factor'       the head is where the power exceeds this times the background (default 4)
        %     'Percentile'   the background is the median power of the voxels below this percentile (default 30)
        %
        %   Outputs
        %     head           3-D logical array, the size of I1: true where sqrt(|I1|^2 + |I2|^2) > Factor x background
        %
        %   Example
        %     head = atr.tissue.head_mask(I1, I2);
        %
        %   See also atr.r1_map, atr.b1.sa2rage.

        arguments
            I1 {mustBeNumeric}
            I2 {mustBeNumeric}
            options.Factor (1, 1) double     = 4
            options.Percentile (1, 1) double = 30
        end

        % --- signal power of the pair ---
        signalPower = sqrt(abs(I1) .^ 2 + abs(I2) .^ 2);

        % --- background level: median of the weakest voxels ---
        background = median(signalPower(signalPower < prctile(signalPower(:), options.Percentile)));

        % --- head: clearly above the background ---
        head = signalPower > options.Factor * background;
        end

        function files = segment(R1File, outputFolder, options)
        %SEGMENT SPM unified segmentation of an R1 map into grey matter, white matter and CSF.
        %   files = atr.tissue.segment(R1File, outputFolder)
        %   files = atr.tissue.segment(R1File, outputFolder, Name, Value)
        %
        %   R1 has grey/white contrast without receive bias, so the bias field is strongly regularised; the input is
        %   clipped to [0 3] s^-1 first, because fat and noise above 3 s^-1 would dominate the intensity model.
        %   Segmenting R1 (not |INV2|, UNI or a T1-weighted image) keeps the deep, strongly myelinated cortex in GM.
        %
        %   Inputs
        %     R1File         NIfTI file name (.nii or .nii.gz) of the R1 map [1/s]
        %     outputFolder   folder of the tissue maps (made if needed)
        %
        %   Options
        %     'Clip'      1 x 2, intensity range of the input [1/s] (default [0 3])
        %     'BiasReg'   SPM bias regularisation (default 10)
        %     'BiasFWHM'  SPM bias FWHM [mm] (default 150)
        %     'NGauss'    1 x 6, Gaussians per tissue class of the TPM (default [1 1 2 3 4 2])
        %     'TPM'       NIfTI file name of the tissue probability map (default TPM.nii of the SPM on the path)
        %
        %   Outputs
        %     files       1 x 3 cell of the NIfTI file names written, <name>_c1.nii (GM), <name>_c2.nii (WM) and
        %                 <name>_c3.nii (CSF) in outputFolder (<name>: R1File without extension); uint8 with scaling
        %                 1/255, as SPM writes them: read them with atr.io.read_image
        %
        %   Example
        %     files         = atr.tissue.segment('sub-01_desc-ATR1DB1c_R1map.nii.gz', 'seg');
        %     gmProbability = atr.io.read_image(files{1});
        %
        %   See also atr.lookup, atr.io.read_image.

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
        workFolder = tempname;
        mkdir(workFolder);
        cleanup = onCleanup(@() rmdir(workFolder, 's'));
        clippedFile        = fullfile(workFolder, 'R1seg.nii');
        [R1Map, R1Header]  = atr.io.read_image(R1File);
        atr.io.write_image(clippedFile, min(max(R1Map, options.Clip(1)), options.Clip(2)), R1Header);

        % --- one channel, no bias-corrected output ---
        job.spm.spatial.preproc.channel.vols     = {[clippedFile ',1']};
        job.spm.spatial.preproc.channel.biasreg  = options.BiasReg;
        job.spm.spatial.preproc.channel.biasfwhm = options.BiasFWHM;
        job.spm.spatial.preproc.channel.write    = [0 0];

        % --- six tissue classes; native maps of GM, WM and CSF only ---
        for iClass = 1:6
            job.spm.spatial.preproc.tissue(iClass).tpm    = {sprintf('%s,%d', tissueProbabilityMap, iClass)};
            job.spm.spatial.preproc.tissue(iClass).ngaus  = options.NGauss(iClass);
            job.spm.spatial.preproc.tissue(iClass).native = [iClass <= 3, 0];
            job.spm.spatial.preproc.tissue(iClass).warped = [0 0];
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
        for iClass = 1:3
            files{iClass} = fullfile(outputFolder, sprintf('%s_c%d.nii', name, iClass));
            movefile(fullfile(workFolder, sprintf('c%dR1seg.nii', iClass)), files{iClass});
        end
        clear cleanup
        end

    end
end
