classdef io
%IO Files: NIfTI images with scaling, float32 maps with a reference geometry, and the series of a BIDS data set.
%   atr.io.read_image    read a NIfTI image (or a real/imaginary pair) with its header scaling applied
%   atr.io.write_image   write a map as float32 NIfTI with the geometry of a reference image
%   atr.io.find_series   the MP2RAGE series and Sa2RAGE B1+ acquisitions of a BIDS data set
%   help atr.io.<name> gives the details of each.
%
%   Example
%     series = atr.io.find_series('/data/ds-atr-mp2rage', 'Subjects', {'sub-02'});
%     I1     = atr.io.read_image(series(1).inv1);
%
%   See also atr.run_bids, atr.r1_map.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function [imageData, info] = read_image(file, options)
        %READ_IMAGE Read a NIfTI file (.nii or .nii.gz) with its header scaling applied.
        %   [imageData, info] = atr.io.read_image(file)
        %   [imageData, info] = atr.io.read_image({realFile, imagFile})
        %   [imageData, info] = atr.io.read_image(..., 'Class', 'single')
        %
        %   Inputs
        %     file                  NIfTI file name (.nii or .nii.gz)
        %     {realFile, imagFile}  1 x 2 cell of the NIfTI file names of a real and an imaginary part
        %
        %   Options
        %     'Class'     class of the output, 'double' (default) or 'single'
        %
        %   Outputs
        %     imageData   array (usually 3-D) of scl_slope * data + scl_inter, complex for a real/imaginary pair. SPM's
        %                 tissue maps (c1-c3) are uint8 with slope 1/255, so they must be read with the scaling
        %     info        niftiinfo header of the (first) file
        %
        %   Example
        %     gmProbability = atr.io.read_image('sub-01_ses-1_acq-A900_label-GM_probseg.nii.gz');
        %
        %   See also atr.io.write_image.

        arguments
            file
            options.Class (1, :) char {mustBeMember(options.Class, {'double', 'single'})} = 'double'
        end

        % --- a real/imaginary pair: read both and combine ---
        if iscell(file)
            [realPart, info] = atr.io.read_image(file{1}, 'Class', options.Class);
            imaginaryPart    = atr.io.read_image(file{2}, 'Class', options.Class);
            imageData        = complex(realPart, imaginaryPart);
            return
        end

        % --- one image, converted to the requested class ---
        info      = niftiinfo(file);
        imageData = cast(niftiread(info), options.Class);

        % --- header scaling, only when it is not the identity ---
        slope = info.MultiplicativeScaling;
        if slope ~= 0 && isfinite(slope) && (slope ~= 1 || info.AdditiveOffset ~= 0)
            imageData = imageData * slope + info.AdditiveOffset;
        end
        end

        function write_image(file, imageData, reference, options)
        %WRITE_IMAGE Write an array as float32 NIfTI with the geometry of a reference image.
        %   atr.io.write_image(file, imageData, reference)
        %   atr.io.write_image(file, imageData, reference, 'Description', description)
        %
        %   Inputs
        %     file          NIfTI file name to write; .nii.gz is compressed; the folder is made if needed
        %     imageData     array (usually 3-D) of the voxel values, the size of the reference; written as single
        %                   without scaling
        %     reference     niftiinfo struct, or a NIfTI file name, whose voxel-to-world matrix and voxel size are used
        %
        %   Options
        %     'Description' text of the header's description field, at most 80 characters (default '')
        %
        %   Example
        %     atr.io.write_image('sub-01_ses-1_acq-A900_desc-ATR1D_R1map.nii.gz', R1Map, reference);
        %
        %   See also atr.io.read_image.

        arguments
            file (1, :) char
            imageData {mustBeNumeric}
            reference
            options.Description (1, :) char = ''
        end

        % --- the NIfTI header has room for 80 characters of description ---
        if numel(options.Description) > 80
            error('atr:io', 'Description has %d characters; NIfTI allows 80.', numel(options.Description));
        end

        % --- header of the reference, changed to float32 without scaling ---
        if ~isstruct(reference)
            reference = niftiinfo(reference);
        end
        header                       = reference;
        header.Datatype              = 'single';
        header.BitsPerPixel          = 32;
        header.MultiplicativeScaling = 1;
        header.AdditiveOffset        = 0;
        header.Description           = options.Description;

        % --- output folder ---
        folder = fileparts(file);
        if ~isempty(folder) && ~exist(folder, 'dir')
            mkdir(folder);
        end

        % --- niftiwrite wants the name without extension; .gz decides the compression ---
        compressed = endsWith(file, '.nii.gz');
        baseName   = regexprep(file, '\.nii(\.gz)?$', '');
        niftiwrite(single(imageData), baseName, header, 'Compressed', compressed);
        end

        function series = find_series(root, options)
        %FIND_SERIES Find the MP2RAGE series and the Sa2RAGE B1+ acquisitions of a BIDS data set.
        %   series = atr.io.find_series(root)
        %   series = atr.io.find_series(root, Name, Value)
        %
        %   Inputs
        %     root            folder of the BIDS data set; MP2RAGE series are looked for in root/sub-*/[ses-*/]anat
        %
        %   Options
        %     'Subjects'      cell of subjects to include, e.g. {'sub-01'} or {'01'} (default {}: all)
        %     'Sessions'      cell of sessions to include (default {}: all)
        %     'Acq'           cell of acq labels to include (default {}: all)
        %     'Sa2RAGEAcq'    cell of acq labels of the session's Sa2RAGE in fmap/, tried in order
        %                     ('' = no acq label; default {'', 'post'})
        %
        %   Outputs
        %     series          struct array, one element per MP2RAGE series:
        %       .subject, .session  e.g. 'sub-01', 'ses-1' (session '' when the data set has no sessions)
        %       .acq          the acq label ('' when absent)
        %       .stem         the inv-1 file name before _inv-1, e.g. 'sub-01_ses-1_acq-A900' (with run- or rec-entities
        %                     if present): the start of every derivative name of the series
        %       .folder       the session folder relative to root, e.g. 'sub-01/ses-1'
        %       .inv1, .inv2  the inversion images: 1 x 2 cells {realFile, imagFile} of NIfTI file names (complex data,
        %                     part-real/part-imag), or NIfTI file names of the magnitudes
        %       .uni          NIfTI file name of the scanner's UNI image (UNIT1) for magnitude data, '' for complex data
        %       .sidecar      BIDS JSON sidecar file name of inv-1 (atr.model.sequence finds inv-2 next to it)
        %       .sa2rage      the session's Sa2RAGE, or [] if none: a struct with .inv1, .inv2 (1 x 2 cells of NIfTI
        %                     file names, *_flip-1_inv-1_part-real_TB1SRGE.nii.gz etc., or without the flip entity),
        %                     .sidecar (BIDS JSON sidecar file name) and .stem (the session stem, e.g. 'sub-01_ses-2')
        %
        %   Example
        %     series = atr.io.find_series('/data/ds-atr-mp2rage', 'Subjects', {'sub-02'});
        %     I1     = atr.io.read_image(series(1).inv1);
        %
        %   See also atr.run_bids, atr.r1_map, atr.model.sequence.

        arguments
            root (1, :) char
            options.Subjects cell   = {}
            options.Sessions cell   = {}
            options.Acq cell        = {}
            options.Sa2RAGEAcq cell = {'', 'post'}
        end

        % --- every inv-1 sidecar of an MP2RAGE series (one per part, if the converter wrote that) ---
        files     = dir(fullfile(root, 'sub-*', '**', 'anat', '*_inv-1_*MP2RAGE.json'));
        seenStems = {};
        series    = struct('subject', {}, 'session', {}, 'acq', {}, 'stem', {}, 'folder', {}, 'inv1', {}, ...
            'inv2', {}, 'uni', {}, 'sidecar', {}, 'sa2rage', {});
        for entry = files'
            % entities of the file name, and the selection
            subject     = entity(entry.name, 'sub');
            session     = entity(entry.name, 'ses');
            acquisition = entity(entry.name, 'acq');
            if ~keep(subject, options.Subjects) || ~keep(session, options.Sessions) ...
                    || ~keep(acquisition, options.Acq)
                continue
            end

            % the stem is everything before _inv-1; part sidecars of the same series give it once
            stem = extractBefore(entry.name, '_inv-1');
            if any(strcmp(seenStems, fullfile(entry.folder, stem)))
                continue
            end
            seenStems{end + 1} = fullfile(entry.folder, stem); %#ok<AGROW>
            current.subject = ['sub-' subject];
            current.session = prefixed('ses-', session);
            current.acq     = acquisition;
            current.stem    = stem;
            current.folder  = strjoin(non_empty({current.subject, current.session}), '/');

            % complex images (part-real/imag), or magnitude images with the scanner's UNI
            imageFile = @(inversion, part) fullfile(entry.folder, ...
                sprintf('%s_inv-%d%s_MP2RAGE.nii.gz', stem, inversion, part));
            if isfile(imageFile(1, '_part-real'))
                current.inv1 = {imageFile(1, '_part-real'), imageFile(1, '_part-imag')};
                current.inv2 = {imageFile(2, '_part-real'), imageFile(2, '_part-imag')};
                current.uni  = '';
                must_exist([current.inv1, current.inv2]);
            else
                current.inv1 = first_existing({imageFile(1, '_part-mag'), imageFile(1, '')});
                current.inv2 = first_existing({imageFile(2, '_part-mag'), imageFile(2, '')});
                current.uni  = fullfile(entry.folder, [stem '_UNIT1.nii.gz']);
                must_exist({current.uni});
            end

            % the inv-1 sidecar without a part entity, if there is one
            current.sidecar = first_existing({fullfile(entry.folder, [stem '_inv-1_MP2RAGE.json']), ...
                fullfile(entry.folder, entry.name)});

            % the session's Sa2RAGE (no acq label, or the first of 'Sa2RAGEAcq')
            current.sa2rage = sa2rage_files(root, current, options.Sa2RAGEAcq);
            series(end + 1) = current; %#ok<AGROW>
        end
        end

    end
end

% --- local functions of find_series ---

function sa2rage = sa2rage_files(root, series, acquisitions)
% Complex Sa2RAGE images of the session in fmap/, or [] when there are none.
sessionStem = strjoin([{series.subject}, non_empty({series.session})], '_');
folder      = fullfile(root, series.folder, 'fmap');
sa2rage     = [];
for acquisition = acquisitions
    % BIDS names (flip and inv entities) first, then names without the flip entity
    fileStem = strjoin([{sessionStem}, non_empty({prefixed('acq-', acquisition{1})})], '_');
    for flipEntity = {@(inversion) sprintf('_flip-%d', inversion), @(inversion) ''}
        name      = @(inversion) sprintf('%s%s_inv-%d', fileStem, flipEntity{1}(inversion), inversion);
        imageFile = @(inversion, part) fullfile(folder, sprintf('%s_part-%s_TB1SRGE.nii.gz', name(inversion), part));
        if isfile(imageFile(1, 'real'))
            sa2rage = struct('inv1', {{imageFile(1, 'real'), imageFile(1, 'imag')}}, ...
                'inv2', {{imageFile(2, 'real'), imageFile(2, 'imag')}}, ...
                'sidecar', fullfile(folder, [name(1) '_TB1SRGE.json']), 'stem', sessionStem);
            must_exist([sa2rage.inv1, sa2rage.inv2, {sa2rage.sidecar}]);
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
iFound = find(cellfun(@isfile, candidates), 1);
if isempty(iFound)
    error('atr:io', 'None of these files exists: %s', strjoin(candidates, ', '));
end
file = candidates{iFound};
end

function must_exist(files)
% Error naming the first missing file of a series.
missing = files(~cellfun(@isfile, files));
if ~isempty(missing)
    error('atr:io', 'Missing file of a series: %s', missing{1});
end
end
