function series = bids(root, options)
%BIDS Find the MP2RAGE series and the Sa2RAGE B1+ acquisitions of a BIDS data set.
%   series = atr.bids(root) lists every MP2RAGE series in root/sub-*/[ses-*/]anat and returns a struct array with
%     subject, session   e.g. 'sub-01', 'ses-1' (session '' when the data set has no sessions)
%     acq                the acq label ('' when absent)
%     stem               e.g. 'sub-01_ses-1_acq-A900', the start of every derivative name of the series
%     folder             the session folder relative to root, e.g. 'sub-01/ses-1'
%     inv1, inv2         the images: a {real, imag} cell (complex data, part-real/part-imag) or a magnitude file
%     uni                the scanner's UNI image (UNIT1) for magnitude data, '' for complex data
%     sidecar            the JSON sidecar of inv-1 (inv-2 is found next to it by atr.sequence)
%     sa2rage            the Sa2RAGE of the same session, or [] if none: a struct with inv1, inv2 ({real, imag}
%                        cells), sidecar and stem (the session stem, e.g. 'sub-01_ses-2', start of the derivative
%                        names). The first of the 'Sa2RAGEAcq' labels with complex images in fmap/ is used; the
%                        images are named *_flip-1_inv-1_part-real_TB1SRGE.nii.gz etc. (BIDS), or, without the
%                        flip entity, *_inv-1_part-real_TB1SRGE.nii.gz
%
%   Options
%     'Subjects'   subjects to include, e.g. {'sub-01'} (default all)
%     'Sessions'   sessions to include (default all)
%     'Acq'        acq labels to include (default all)
%     'Sa2RAGEAcq' acq labels of the session's Sa2RAGE, tried in order ('' = no acq label; default {'', 'post'})
%
%   Example
%     series = atr.bids('/data/ds-atr-mp2rage', 'Subjects', {'sub-02'});
%     I1 = atr.read_image(s(1).inv1);
%
%   See also atr.run_bids, atr.r1_map, atr.sequence.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    root (1, :) char
    options.Subjects cell = {}
    options.Sessions cell = {}
    options.Acq cell        = {}
    options.Sa2RAGEAcq cell = {'', 'post'}
end

% --- every inv-1 sidecar of an MP2RAGE series ---
files  = dir(fullfile(root, 'sub-*', '**', 'anat', '*_inv-1_*MP2RAGE.json'));
series = struct('subject', {}, 'session', {}, 'acq', {}, 'stem', {}, 'folder', {}, 'inv1', {}, 'inv2', {}, ...
    'uni', {}, 'sidecar', {}, 'sa2rage', {});
for entry = files'
    % entities of the file name
    subject     = entity(entry.name, 'sub');
    session     = entity(entry.name, 'ses');
    acquisition = entity(entry.name, 'acq');
    if ~keep(subject, options.Subjects) || ~keep(session, options.Sessions) || ~keep(acquisition, options.Acq)
        continue
    end
    s.subject = ['sub-' subject];
    s.session = prefixed('ses-', session);
    s.acq     = acquisition;
    s.stem    = strjoin([{s.subject}, non_empty({s.session, prefixed('acq-', acquisition)})], '_');
    s.folder  = strjoin(non_empty({s.subject, s.session}), '/');

    % complex images (part-real/imag), or magnitude images with the scanner's UNI
    imageFile = @(inversion, part) fullfile(entry.folder, ...
        sprintf('%s_inv-%d%s_MP2RAGE.nii.gz', s.stem, inversion, part));
    if isfile(imageFile(1, '_part-real'))
        s.inv1 = {imageFile(1, '_part-real'), imageFile(1, '_part-imag')};
        s.inv2 = {imageFile(2, '_part-real'), imageFile(2, '_part-imag')};
        s.uni  = '';
    else
        s.inv1 = first_existing({imageFile(1, '_part-mag'), imageFile(1, '')});
        s.inv2 = first_existing({imageFile(2, '_part-mag'), imageFile(2, '')});
        s.uni  = fullfile(entry.folder, [s.stem '_UNIT1.nii.gz']);
    end

    s.sidecar = fullfile(entry.folder, entry.name);

    % the session's Sa2RAGE (no acq label, or the first of 'Sa2RAGEAcq')
    s.sa2rage = sa2rage_files(root, s, options.Sa2RAGEAcq);
    series(end + 1) = s; %#ok<AGROW>
end
end

function s2 = sa2rage_files(root, series, acquisitions)
% Complex Sa2RAGE images of the session in fmap/, or [] when there are none.
stem   = strjoin([{series.subject}, non_empty({series.session})], '_');
folder = fullfile(root, series.folder, 'fmap');
s2     = [];
for acquisition = acquisitions
    % BIDS names (flip and inv entities) first, then names without the flip entity
    fileStem = strjoin([{stem}, non_empty({prefixed('acq-', acquisition{1})})], '_');
    for flipEntity = {@(inversion) sprintf('_flip-%d', inversion), @(inversion) ''}
        name      = @(inversion) sprintf('%s%s_inv-%d', fileStem, flipEntity{1}(inversion), inversion);
        imageFile = @(inversion, part) fullfile(folder, sprintf('%s_part-%s_TB1SRGE.nii.gz', name(inversion), part));
        if isfile(imageFile(1, 'real'))
            s2 = struct('inv1', {{imageFile(1, 'real'), imageFile(1, 'imag')}}, ...
                'inv2', {{imageFile(2, 'real'), imageFile(2, 'imag')}}, ...
                'sidecar', fullfile(folder, [name(1) '_TB1SRGE.json']), 'stem', stem);
            return
        end
    end
end
end

function value = entity(name, key)
% Value of a BIDS entity in a file name ('' when absent).
match = regexp(name, ['(?:^|_)' key '-([a-zA-Z0-9]+)'], 'tokens', 'once');
value = '';
if ~isempty(match)
    value = match{1};
end
end

function isKept = keep(value, wanted)
% True when no selection is given or the value (with or without its prefix) is selected.
isKept = isempty(wanted) || any(strcmp(value, wanted)) || any(endsWith(wanted, ['-' value]));
end

function prefixedValue = prefixed(prefix, value)
% 'ses-1' from '1', '' from ''.
prefixedValue = '';
if ~isempty(value)
    prefixedValue = [prefix value];
end
end

function cells = non_empty(cells)
% Drop empty strings from a cell.
cells = cells(~cellfun(@isempty, cells));
end

function file = first_existing(candidates)
% The first file that exists (error if none).
k = find(cellfun(@isfile, candidates), 1);
if isempty(k)
    error('atr:bids', 'None of these files exists: %s', strjoin(candidates, ', '));
end
file = candidates{k};
end
