function run_bids(root, options)
%RUN_BIDS All R1, B1+ and tissue maps of a BIDS data set with MP2RAGE (and Sa2RAGE) series.
%   atr.run_bids(root) processes every MP2RAGE series that atr.bids finds in the BIDS data set root and writes the
%   derivatives to root/derivatives/atr-toolbox/<sub>/<ses>/anat:
%     per session with a Sa2RAGE:   <sub>_<ses>_desc-Sa2RAGE_TB1map, _desc-Sa2RAGEhead_mask (atr.sa2rage_b1)
%     per series (<stem>_...):      desc-head_mask; desc-<method>_R1map for 'Methods' (B1+ = 1, eta 0.96) and
%                                   desc-ATROutOfRange_mask (atr.r1_map)
%     with a Sa2RAGE in the session: desc-B1inMP2RAGE_TB1map, desc-B1valid_mask, desc-B1coreg_xfm.json
%                                   (atr.b1_to_target); desc-ATR1DB1c_R1map (eta 0.96); label-GM/WM/CSF_probseg
%                                   (atr.segment_r1 of the ATR1DB1c map); desc-ATR1DEtaR1_R1map and _eta
%                                   (B1+ and eta(R1))
%     always:                       desc-ATR1DEtaR1noB1_R1map and _eta (eta(R1), B1+ = 1)
%     with 'NLMSeries':              desc-<map>NLM_R1map (atr.nlm_filter, strength from atr.nlm_match)
%   Existing outputs are kept unless 'Overwrite' is true. Needs SPM for the B1+ coregistration and segmentation.
%
%   Options
%     'Subjects', 'Sessions', 'Acq'  restrict the series (see atr.bids)
%     'Sa2RAGEAcq'  acq labels of the session's Sa2RAGE, tried in order (default {'', 'post'}); see atr.bids
%     'OutDir'      derivatives folder (default root/derivatives/atr-toolbox)
%     'Methods'     look-ups at B1+ = 1 (default {'UNI1D', 'UNIw2D', 'DSRw2D', 'ATR1D'})
%     'EtaLine'     function of the series struct that returns its eta(R1) line (default: atr.eta_line() for all)
%     'NLMSeries'   acq labels of the series to filter with NLM (default {}: none)
%     'NLMReference' acq labels (any session of the subject) whose mean WM robust SD the filtered maps get
%     'NLMMaps'     desc of the maps to filter (default {'UNI1D', 'UNIw2D', 'DSRw2D', 'ATR1D', 'ATR1DB1c',
%                   'ATR1DEtaR1'})
%     'NLMKappa'    function of the series struct that returns a fixed kappa (default: none, atr.nlm_match
%                   finds it); use it to reproduce maps made with known kappas
%     'Backend'     NLM on 'cpu' (default) or 'metal'
%     'Overwrite'   recompute existing outputs (default false)
%
%   Example
%     atr_setup('SPM', '/path/to/spm25');
%     atr.run_bids('/data/ds-atr-mp2rage', 'Subjects', {'sub-01'});
%
%   See also atr.bids, atr.r1_map, atr.sa2rage_b1, atr.b1_to_target, atr.segment_r1, atr.nlm_match.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    root (1, :) char
    options.Subjects cell       = {}
    options.Sessions cell       = {}
    options.Acq cell            = {}
    options.Sa2RAGEAcq cell     = {'', 'post'}
    options.OutDir (1, :) char  = fullfile(root, 'derivatives', 'atr-toolbox')
    options.Methods cell        = {'UNI1D', 'UNIw2D', 'DSRw2D', 'ATR1D'}
    options.EtaLine             = @(entry) atr.eta_line()
    options.NLMSeries cell      = {}
    options.NLMReference cell   = {}
    options.NLMMaps cell        = {'UNI1D', 'UNIw2D', 'DSRw2D', 'ATR1D', 'ATR1DB1c', 'ATR1DEtaR1'}
    options.NLMKappa            = []
    options.Backend (1, :) char = 'cpu'
    options.Overwrite (1, 1) logical = false
end

% --- the series, a scratch folder for SPM's uncompressed inputs, the dataset description ---
series  = atr.bids(root, 'Subjects', options.Subjects, 'Sessions', options.Sessions, 'Acq', options.Acq, ...
    'Sa2RAGEAcq', options.Sa2RAGEAcq);
scratch = tempname;
mkdir(scratch);
cleanup = onCleanup(@() rmdir(scratch, 's'));
write_description(options.OutDir);
todo = @(file) options.Overwrite || ~isfile(file);

for k = 1:numel(series)
    entry   = series(k);
    started = tic;
    output  = fullfile(options.OutDir, entry.folder, 'anat');
    prefix  = fullfile(output, entry.stem);
    name    = @(desc, suffix) sprintf('%s_desc-%s_%s.nii.gz', prefix, desc, suffix);

    % --- 1. look-ups at B1+ = 1, eta 0.96 (fine R1 grid: a single table is cheap) ---
    if todo(name('ATR1D', 'R1map'))
        atr.r1_map(entry.inv1, entry.inv2, entry.sidecar, prefix, 'Method', options.Methods, 'ScannerUNI', ...
            entry.uni, ...
            'R1Grid', (0.02:0.0001:5)');
    end

    % --- 2. B1+ from the session's Sa2RAGE, in the grid of the series ---
    hasB1 = ~isempty(entry.sa2rage);
    if hasB1
        B1Source = session_b1(entry, options, scratch);
        B1       = [];
        valid    = [];
        if todo(name('B1inMP2RAGE', 'TB1map')) || todo(name('ATR1DB1c', 'R1map'))
            % rigid coregistration of the Sa2RAGE |INV2| to the series' |INV2| and trilinear sampling
            [B1, valid, coregistration] = atr.b1_to_target(series_inv2(entry, scratch), B1Source.mag, B1Source.B1, ...
                B1Source.head);
            atr.write_image(name('B1inMP2RAGE', 'TB1map'), single(B1 .* valid), first(entry.inv1));
            atr.write_image(name('B1valid', 'mask'), single(valid), first(entry.inv1));
            coregistration.source         = B1Source.files.mag;
            coregistration.ToolboxVersion = atr.version();
            writelines(jsonencode(coregistration, 'PrettyPrint', true), [prefix '_desc-B1coreg_xfm.json']);
        end
        % step 3 uses the unmasked double-precision B1+ and the valid mask (as published)

        % --- 3. ATR with B1+, eta 0.96 ---
        if todo(name('ATR1DB1c', 'R1map'))
            atr.r1_map(entry.inv1, entry.inv2, entry.sidecar, prefix, 'ScannerUNI', entry.uni, 'B1', B1, 'B1Valid', ...
                valid);
        end

        % --- 4. segmentation of the ATR1DB1c map ---
        labels = {'GM', 'WM', 'CSF'};
        if todo(sprintf('%s_label-CSF_probseg.nii.gz', prefix))
            segmentationFiles = atr.segment_r1(name('ATR1DB1c', 'R1map'), scratch);
            for iTissue = 1:3
                gzip(segmentationFiles{iTissue}, scratch);
                movefile([segmentationFiles{iTissue} '.gz'], sprintf('%s_label-%s_probseg.nii.gz', prefix, ...
                    labels{iTissue}));
            end
        end

        % --- 5. eta(R1) with the stored (single-precision, masked) B1+ map, as published ---
        if todo(name('ATR1DEtaR1', 'R1map'))
            atr.r1_map(entry.inv1, entry.inv2, entry.sidecar, prefix, 'ScannerUNI', entry.uni, 'B1', ...
                name('B1inMP2RAGE', 'TB1map'), ...
                'Eta', options.EtaLine(entry));
        end
    end

    % --- 6. eta(R1) without B1+ ---
    if todo(name('ATR1DEtaR1noB1', 'R1map'))
        atr.r1_map(entry.inv1, entry.inv2, entry.sidecar, prefix, 'ScannerUNI', entry.uni, 'Eta', ...
            options.EtaLine(entry));
    end
    fprintf('%s done (%.0f s)\n', entry.stem, toc(started));
end

% --- 7. optional NLM of selected series, noise matched to reference series of the same subject ---
if ~isempty(options.NLMSeries)
    nlm_series(series, options);
end
end

function B1Source = session_b1(series, options, scratch)
% Sa2RAGE B1+ map of the session (computed once), and uncompressed copies for SPM.
output         = fullfile(options.OutDir, series.folder, 'anat');
prefix         = fullfile(output, series.sa2rage.stem);
B1Source.files = struct('B1', [prefix '_desc-Sa2RAGE_TB1map.nii.gz'], 'head', ...
    [prefix '_desc-Sa2RAGEhead_mask.nii.gz'], ...
    'mag', [prefix '_desc-Sa2RAGEinv2_mag.nii.gz']);
doneMarker = fullfile(scratch, [series.sa2rage.stem '_done']);     % made once per run, also with Overwrite
if ~isfile(B1Source.files.B1) || (options.Overwrite && ~isfile(doneMarker))
    % B1+ map, head mask and |INV2| (the coregistration source) of the Sa2RAGE
    if ~exist(output, 'dir')
        mkdir(output);
    end
    [J1, info] = atr.read_image(series.sa2rage.inv1);
    J2         = atr.read_image(series.sa2rage.inv2);
    [B1, head] = atr.sa2rage_b1(J1, J2, atr.sequence(series.sa2rage.sidecar));
    atr.write_image(B1Source.files.B1, single(B1), info);
    atr.write_image(B1Source.files.head, single(head), info);
    atr.write_image(B1Source.files.mag, single(abs(J2)), info);
    writelines('', doneMarker);
end
% SPM reads no .nii.gz: uncompressed copies in the scratch folder
for field = {'B1', 'head', 'mag'}
    B1Source.(field{1}) = gunzip_to(B1Source.files.(field{1}), scratch);
end
end

function file = series_inv2(series, scratch)
% |INV2| of the series as an uncompressed single-precision file (the coregistration target).
[I2, info] = atr.read_image(series.inv2);
file       = fullfile(scratch, [series.stem '_inv2.nii']);
atr.write_image(file, single(abs(I2)), info);
end

function nlm_series(series, options)
% NLM of the 'NLMSeries' of each subject, kappa matched to the mean WM SD of its 'NLMReference' series.
% --- one subject at a time ---
for subject = unique({series.subject})
    mine = series(strcmp({series.subject}, subject{1}));
    file = @(entry, desc, suffix) fullfile(options.OutDir, entry.folder, 'anat', sprintf('%s_%s_%s.nii.gz', ...
        entry.stem, desc, suffix));
    % reference noise: robust SD of the ATR map (B1+ = 1) in the WM core of each reference series
    reference = mine(ismember({mine.acq}, options.NLMReference));
    sd        = zeros(1, numel(reference));
    for iReference = 1:numel(reference)
        R1             = atr.read_image(file(reference(iReference), 'desc-ATR1D', 'R1map'));
        x              = R1(atr.read_image(file(reference(iReference), 'label-WM', 'probseg')) > 0.95);
        sd(iReference) = 1.4826 * median(abs(x - median(x)));
    end
    % match and filter each selected series
    for entry = mine(ismember({mine.acq}, options.NLMSeries))
        gmProbability = atr.read_image(file(entry, 'label-GM', 'probseg'));
        wmProbability = atr.read_image(file(entry, 'label-WM', 'probseg'));
        head          = logical(atr.read_image(file(entry, 'desc-head', 'mask')));
        [R1, info]    = atr.read_image(file(entry, 'desc-ATR1D', 'R1map'), 'Class', 'single');
        % kappa that gives the reference noise, then every selected map with it
        if isempty(options.NLMKappa)
            kappa = atr.nlm_match(R1, gmProbability, wmProbability, mean(sd), 'Head', head, 'Backend', options.Backend);
        else
            kappa = options.NLMKappa(entry);                   % given, e.g. the kappas of a published analysis
        end
        for mapName = options.NLMMaps
            outFile = file(entry, ['desc-' mapName{1} 'NLM'], 'R1map');
            if options.Overwrite || ~isfile(outFile)
                R1         = atr.read_image(file(entry, ['desc-' mapName{1}], 'R1map'), 'Class', 'single');
                R1Filtered = atr.nlm_filter(R1, gmProbability, wmProbability, 'Kappa', kappa, 'Head', head, ...
                    'Backend', options.Backend);
                atr.write_image(outFile, R1Filtered, info);
            end
        end
        fprintf('%s NLM: kappa %.3f\n', entry.stem, kappa);
    end
end
end

function unzippedFile = gunzip_to(file, folder)
% Uncompressed copy of a .nii.gz in folder.
unzippedFiles = gunzip(file, folder);
unzippedFile  = unzippedFiles{1};
end

function value = first(x)
% The first file of a {real, imag} pair, or the file itself.
value = x;
if iscell(x)
    value = x{1};
end
end

function write_description(outputFolder)
% BIDS dataset_description.json of the derivatives folder.
if ~exist(outputFolder, 'dir')
    mkdir(outputFolder);
end
description = struct('Name', 'atr-toolbox derivatives', 'BIDSVersion', '1.10.0', 'DatasetType', 'derivative', ...
    'GeneratedBy', {{struct('Name', 'atr-toolbox', 'Version', atr.version())}});
writelines(jsonencode(description, 'PrettyPrint', true), fullfile(outputFolder, 'dataset_description.json'));
end
