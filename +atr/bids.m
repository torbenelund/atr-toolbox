function series = bids(root, opts)
%BIDS Find the MP2RAGE series and the Sa2RAGE B1+ acquisitions of a BIDS data set.
%   series = atr.bids(root) lists every MP2RAGE series in root/sub-*/[ses-*/]anat and returns a struct array with
%     subject, session   e.g. 'sub-01', 'ses-1' (session '' when the data set has no sessions)
%     acq                the acq label ('' when absent)
%     stem               e.g. 'sub-01_ses-1_acq-A900', the start of every derivative name of the series
%     folder             the session folder relative to root, e.g. 'sub-01/ses-1'
%     inv1, inv2         the images: a {real, imag} cell (complex data, part-real/part-imag) or a magnitude file
%     uni                the scanner's UNI image (UNIT1) for magnitude data, '' for complex data
%     sidecar            the JSON sidecar of inv-1 (inv-2 is found next to it by atr.sequence)
%     sa2rage            the Sa2RAGE of the same session (fmap/*_TB1SRGE without an acq label), or [] if none:
%                        a struct with inv1, inv2 ({real, imag} cells) and sidecar
%
%   Options
%     'Subjects'   subjects to include, e.g. {'sub-01'} (default all)
%     'Sessions'   sessions to include (default all)
%     'Acq'        acq labels to include (default all)
%
%   Example
%     s = atr.bids('/data/ds-atr-mp2rage', 'Subjects', {'sub-02'});
%     I1 = atr.read_image(s(1).inv1);
%
%   See also atr.run_bids, atr.r1map, atr.sequence.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    root (1, :) char
    opts.Subjects cell = {}
    opts.Sessions cell = {}
    opts.Acq cell      = {}
end

% --- every inv-1 sidecar of an MP2RAGE series ---
files  = dir(fullfile(root, 'sub-*', '**', 'anat', '*_inv-1_*MP2RAGE.json'));
series = struct('subject', {}, 'session', {}, 'acq', {}, 'stem', {}, 'folder', {}, 'inv1', {}, 'inv2', {}, ...
    'uni', {}, 'sidecar', {}, 'sa2rage', {});
for f = files'
    % entities of the file name
    sub = entity(f.name, 'sub');
    ses = entity(f.name, 'ses');
    acq = entity(f.name, 'acq');
    if ~keep(sub, opts.Subjects) || ~keep(ses, opts.Sessions) || ~keep(acq, opts.Acq)
        continue
    end
    s.subject = ['sub-' sub];
    s.session = prefixed('ses-', ses);
    s.acq     = acq;
    s.stem    = strjoin([{s.subject}, nonempty({s.session, prefixed('acq-', acq)})], '_');
    s.folder  = strjoin(nonempty({s.subject, s.session}), '/');

    % complex images (part-real/imag), or magnitude images with the scanner's UNI
    image = @(inv, part) fullfile(f.folder, sprintf('%s_inv-%d%s_MP2RAGE.nii.gz', s.stem, inv, part));
    if isfile(image(1, '_part-real'))
        s.inv1 = {image(1, '_part-real'), image(1, '_part-imag')};
        s.inv2 = {image(2, '_part-real'), image(2, '_part-imag')};
        s.uni  = '';
    else
        s.inv1 = first_existing({image(1, '_part-mag'), image(1, '')});
        s.inv2 = first_existing({image(2, '_part-mag'), image(2, '')});
        s.uni  = fullfile(f.folder, [s.stem '_UNIT1.nii.gz']);
    end

    s.sidecar = fullfile(f.folder, f.name);

    % the session's Sa2RAGE (main acquisition, no acq label)
    s.sa2rage = sa2rage_files(root, s);
    series(end + 1) = s; %#ok<AGROW>
end
end

function s2 = sa2rage_files(root, s)
% Complex Sa2RAGE images of the session in fmap/, or [] when there are none.
stem  = strjoin([{s.subject}, nonempty({s.session})], '_');
d     = fullfile(root, s.folder, 'fmap');
image = @(inv, part) fullfile(d, sprintf('%s_inv-%d_part-%s_TB1SRGE.nii.gz', stem, inv, part));
if ~isfile(image(1, 'real'))
    s2 = [];
    return
end
s2 = struct('inv1', {{image(1, 'real'), image(1, 'imag')}}, 'inv2', {{image(2, 'real'), image(2, 'imag')}}, ...
    'sidecar', fullfile(d, sprintf('%s_inv-1_TB1SRGE.json', stem)), 'stem', stem);
end

function v = entity(name, key)
% Value of a BIDS entity in a file name ('' when absent).
t = regexp(name, ['(?:^|_)' key '-([a-zA-Z0-9]+)'], 'tokens', 'once');
v = '';
if ~isempty(t)
    v = t{1};
end
end

function ok = keep(value, wanted)
% True when no selection is given or the value (with or without its prefix) is selected.
ok = isempty(wanted) || any(strcmp(value, wanted)) || any(endsWith(wanted, ['-' value]));
end

function p = prefixed(prefix, value)
% 'ses-1' from '1', '' from ''.
p = '';
if ~isempty(value)
    p = [prefix value];
end
end

function c = nonempty(c)
% Drop empty strings from a cell.
c = c(~cellfun(@isempty, c));
end

function f = first_existing(candidates)
% The first file that exists (error if none).
k = find(cellfun(@isfile, candidates), 1);
if isempty(k)
    error('atr:bids', 'None of these files exists: %s', strjoin(candidates, ', '));
end
f = candidates{k};
end
