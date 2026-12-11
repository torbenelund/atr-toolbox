function run_bids(root, opts)
%RUN_BIDS All R1, B1+ and tissue maps of a BIDS data set with MP2RAGE (and Sa2RAGE) series.
%   atr.run_bids(root) processes every MP2RAGE series that atr.bids finds in the BIDS data set root and writes the
%   derivatives to root/derivatives/atr-toolbox/<sub>/<ses>/anat:
%     per session with a Sa2RAGE:   <sub>_<ses>_desc-Sa2RAGE_TB1map, _desc-Sa2RAGEhead_mask (atr.sa2rage_b1)
%     per series (<stem>_...):      desc-head_mask; desc-<method>_R1map for 'Methods' (B1+ = 1, eta 0.96) and
%                                   desc-ATROutOfRange_mask (atr.r1map)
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
%     'OutDir'      derivatives folder (default root/derivatives/atr-toolbox)
%     'Methods'     look-ups at B1+ = 1 (default {'UNI1D', 'UNIw2D', 'DSRw2D', 'ATR1D'})
%     'EtaLine'     function of the series struct that returns its eta(R1) line (default: atr.eta_line() for all)
%     'NLMSeries'   acq labels of the series to filter with NLM (default {}: none)
%     'NLMReference' acq labels (any session of the subject) whose mean WM robust SD the filtered maps get
%     'NLMMaps'     desc of the maps to filter (default {'UNI1D', 'UNIw2D', 'DSRw2D', 'ATR1D', 'ATR1DB1c', 'ATR1DEtaR1'})
%     'NLMKappa'    function of the series struct that returns a fixed kappa (default: none, atr.nlm_match
%                   finds it); use it to reproduce maps made with known kappas
%     'Backend'     NLM on 'cpu' (default) or 'metal'
%     'Overwrite'   recompute existing outputs (default false)
%
%   Example
%     atr_setup('SPM', '/path/to/spm25');
%     atr.run_bids('/data/ds-atr-mp2rage', 'Subjects', {'sub-01'});
%
%   See also atr.bids, atr.r1map, atr.sa2rage_b1, atr.b1_to_target, atr.segment_r1, atr.nlm_match.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    root (1, :) char
    opts.Subjects cell            = {}
    opts.Sessions cell            = {}
    opts.Acq cell                 = {}
    opts.OutDir (1, :) char       = fullfile(root, 'derivatives', 'atr-toolbox')
    opts.Methods cell             = {'UNI1D', 'UNIw2D', 'DSRw2D', 'ATR1D'}
    opts.EtaLine                  = @(s) atr.eta_line()
    opts.NLMSeries cell           = {}
    opts.NLMReference cell        = {}
    opts.NLMMaps cell             = {'UNI1D', 'UNIw2D', 'DSRw2D', 'ATR1D', 'ATR1DB1c', 'ATR1DEtaR1'}
    opts.NLMKappa                 = []
    opts.Backend (1, :) char      = 'cpu'
    opts.Overwrite (1, 1) logical = false
end

% --- the series, a scratch folder for SPM's uncompressed inputs, the dataset description ---
series  = atr.bids(root, 'Subjects', opts.Subjects, 'Sessions', opts.Sessions, 'Acq', opts.Acq);
scratch = tempname;
mkdir(scratch);
cleanup = onCleanup(@() rmdir(scratch, 's'));
write_description(opts.OutDir);
todo = @(f) opts.Overwrite || ~isfile(f);

for k = 1:numel(series)
    s       = series(k);
    started = tic;
    out     = fullfile(opts.OutDir, s.folder, 'anat');
    prefix  = fullfile(out, s.stem);
    name    = @(desc, suffix) sprintf('%s_desc-%s_%s.nii.gz', prefix, desc, suffix);

    % --- 1. look-ups at B1+ = 1, eta 0.96 (fine R1 grid: a single table is cheap) ---
    if todo(name('ATR1D', 'R1map'))
        atr.r1map(s.inv1, s.inv2, s.sidecar, prefix, 'Method', opts.Methods, 'ScannerUNI', s.uni, ...
            'R1Grid', (0.02:0.0001:5)');
    end

    % --- 2. B1+ from the session's Sa2RAGE, in the grid of the series ---
    hasB1 = ~isempty(s.sa2rage);
    if hasB1
        b1    = session_b1(s, opts, scratch);
        B1    = [];
        valid = [];
        if todo(name('B1inMP2RAGE', 'TB1map')) || todo(name('ATR1DB1c', 'R1map'))
            % rigid coregistration of the Sa2RAGE |INV2| to the series' |INV2| and trilinear sampling
            [B1, valid, coreg] = atr.b1_to_target(series_inv2(s, scratch), b1.mag, b1.B1, b1.head);
            atr.write_image(name('B1inMP2RAGE', 'TB1map'), single(B1 .* valid), first(s.inv1));
            atr.write_image(name('B1valid', 'mask'), single(valid), first(s.inv1));
            coreg.source         = b1.files.mag;
            coreg.ToolboxVersion = atr.version();
            writelines(jsonencode(coreg, 'PrettyPrint', true), [prefix '_desc-B1coreg_xfm.json']);
        end
        % step 3 uses the unmasked double-precision B1+ and the valid mask (as published)

        % --- 3. ATR with B1+, eta 0.96 ---
        if todo(name('ATR1DB1c', 'R1map'))
            atr.r1map(s.inv1, s.inv2, s.sidecar, prefix, 'ScannerUNI', s.uni, 'B1', B1, 'B1Valid', valid);
        end

        % --- 4. segmentation of the ATR1DB1c map ---
        labels = {'GM', 'WM', 'CSF'};
        if todo(sprintf('%s_label-CSF_probseg.nii.gz', prefix))
            c = atr.segment_r1(name('ATR1DB1c', 'R1map'), scratch);
            for t = 1:3
                gzip(c{t}, scratch);
                movefile([c{t} '.gz'], sprintf('%s_label-%s_probseg.nii.gz', prefix, labels{t}));
            end
        end

        % --- 5. eta(R1) with the stored (single-precision, masked) B1+ map, as published ---
        if todo(name('ATR1DEtaR1', 'R1map'))
            atr.r1map(s.inv1, s.inv2, s.sidecar, prefix, 'ScannerUNI', s.uni, 'B1', name('B1inMP2RAGE', 'TB1map'), ...
                'Eta', opts.EtaLine(s));
        end
    end

    % --- 6. eta(R1) without B1+ ---
    if todo(name('ATR1DEtaR1noB1', 'R1map'))
        atr.r1map(s.inv1, s.inv2, s.sidecar, prefix, 'ScannerUNI', s.uni, 'Eta', opts.EtaLine(s));
    end
    fprintf('%s done (%.0f s)\n', s.stem, toc(started));
end

% --- 7. optional NLM of selected series, noise matched to reference series of the same subject ---
if ~isempty(opts.NLMSeries)
    nlm_series(series, opts);
end
end

function b1 = session_b1(s, opts, scratch)
% Sa2RAGE B1+ map of the session (computed once), and uncompressed copies for SPM.
out      = fullfile(opts.OutDir, s.folder, 'anat');
p        = fullfile(out, s.sa2rage.stem);
b1.files = struct('B1', [p '_desc-Sa2RAGE_TB1map.nii.gz'], 'head', [p '_desc-Sa2RAGEhead_mask.nii.gz'], ...
    'mag', [p '_desc-Sa2RAGEinv2_mag.nii.gz']);
doneMarker = fullfile(scratch, [s.sa2rage.stem '_done']);     % made once per run, also with Overwrite
if ~isfile(b1.files.B1) || (opts.Overwrite && ~isfile(doneMarker))
    % B1+ map, head mask and |INV2| (the coregistration source) of the Sa2RAGE
    if ~exist(out, 'dir'), mkdir(out); end
    [J1, info] = atr.read_image(s.sa2rage.inv1);
    J2         = atr.read_image(s.sa2rage.inv2);
    [B1, head] = atr.sa2rage_b1(J1, J2, atr.sequence(s.sa2rage.sidecar));
    atr.write_image(b1.files.B1, single(B1), info);
    atr.write_image(b1.files.head, single(head), info);
    atr.write_image(b1.files.mag, single(abs(J2)), info);
    writelines('', doneMarker);
end
% SPM reads no .nii.gz: uncompressed copies in the scratch folder
for f = {'B1', 'head', 'mag'}
    b1.(f{1}) = gunzip_to(b1.files.(f{1}), scratch);
end
end

function file = series_inv2(s, scratch)
% |INV2| of the series as an uncompressed single-precision file (the coregistration target).
[I2, info] = atr.read_image(s.inv2);
file       = fullfile(scratch, [s.stem '_inv2.nii']);
atr.write_image(file, single(abs(I2)), info);
end

function nlm_series(series, opts)
% NLM of the 'NLMSeries' of each subject, kappa matched to the mean WM SD of its 'NLMReference' series.
% --- one subject at a time ---
for sub = unique({series.subject})
    mine = series(strcmp({series.subject}, sub{1}));
    file = @(s, desc, suffix) fullfile(opts.OutDir, s.folder, 'anat', sprintf('%s_%s_%s.nii.gz', s.stem, desc, suffix));
    % reference noise: robust SD of the ATR map (B1+ = 1) in the WM core of each reference series
    ref = mine(ismember({mine.acq}, opts.NLMReference));
    sd  = zeros(1, numel(ref));
    for r = 1:numel(ref)
        R     = atr.read_image(file(ref(r), 'desc-ATR1D', 'R1map'));
        x     = R(atr.read_image(file(ref(r), 'label-WM', 'probseg')) > 0.95);
        sd(r) = 1.4826 * median(abs(x - median(x)));
    end
    % match and filter each selected series
    for s = mine(ismember({mine.acq}, opts.NLMSeries))
        c1        = atr.read_image(file(s, 'label-GM', 'probseg'));
        c2        = atr.read_image(file(s, 'label-WM', 'probseg'));
        head      = logical(atr.read_image(file(s, 'desc-head', 'mask')));
        [R, info] = atr.read_image(file(s, 'desc-ATR1D', 'R1map'), 'Class', 'single');
        % kappa that gives the reference noise, then every selected map with it
        if isempty(opts.NLMKappa)
            kappa = atr.nlm_match(R, c1, c2, mean(sd), 'Head', head, 'Backend', opts.Backend);
        else
            kappa = opts.NLMKappa(s);                   % given, e.g. the kappas of a published analysis
        end
        for m = opts.NLMMaps
            outFile = file(s, ['desc-' m{1} 'NLM'], 'R1map');
            if opts.Overwrite || ~isfile(outFile)
                R = atr.read_image(file(s, ['desc-' m{1}], 'R1map'), 'Class', 'single');
                F = atr.nlm_filter(R, c1, c2, 'Kappa', kappa, 'Head', head, 'Backend', opts.Backend);
                atr.write_image(outFile, F, info);
            end
        end
        fprintf('%s NLM: kappa %.3f\n', s.stem, kappa);
    end
end
end

function f = gunzip_to(file, folder)
% Uncompressed copy of a .nii.gz in folder.
c = gunzip(file, folder);
f = c{1};
end

function f = first(x)
% The first file of a {real, imag} pair, or the file itself.
f = x;
if iscell(x)
    f = x{1};
end
end

function write_description(outDir)
% BIDS dataset_description.json of the derivatives folder.
if ~exist(outDir, 'dir'), mkdir(outDir); end
d = struct('Name', 'atr-toolbox derivatives', 'BIDSVersion', '1.10.0', 'DatasetType', 'derivative', ...
    'GeneratedBy', {{struct('Name', 'atr-toolbox', 'Version', atr.version())}});
writelines(jsonencode(d, 'PrettyPrint', true), fullfile(outDir, 'dataset_description.json'));
end
