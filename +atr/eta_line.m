function etaLine = eta_line(varargin)
%ETA_LINE The tissue-dependent effective inversion efficiency eta(R1), a straight line in R1.
%   etaLine = atr.eta_line() returns the line calibrated in the companion paper (pooled over three subjects, 3 T,
%   adiabatic inversion, Siemens MP2RAGE): eta(R1) = intercept + slope R1 between R1 = 0.05 and 2 s^-1, constant
%   outside.
%   etaLine = atr.eta_line('Anchors', {anchorR1, anchorEta}) defines the line by its values anchorEta (1 x 2) at
%   anchorR1 (1 x 2).
%   etaLine = atr.eta_line('Coefficients', [intercept slope]) defines it by its coefficients ('Range' sets the R1
%   range, default [0.05 2]).
%
%   The struct line has the fields anchorR1, anchorEta, intercept, slope and the function handle eta, so that
%   etaLine.eta(R1) evaluates it (any array of R1). Pass it to atr.lookup or atr.r1_map with 'Eta', etaLine.
%
%   Example
%     etaLine = atr.eta_line();
%     etaLine.eta([0.3 0.7 1.1])          % CSF, GM, WM
%
%   See also atr.lookup, atr.r1_map.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

% --- calibrated default: anchors of the pooled line of the companion paper (config eta_line.json, pooled) ---
parser = inputParser;
parser.addParameter('Anchors', {});
parser.addParameter('Coefficients', []);
parser.addParameter('Range', [0.05 2]);
parser.parse(varargin{:});
anchorR1  = [0.05 2];
anchorEta = [1.0103050971037744 0.616188987465633];

% --- user-defined anchors ---
if ~isempty(parser.Results.Anchors)
    anchorR1  = parser.Results.Anchors{1}(:)';
    anchorEta = parser.Results.Anchors{2}(:)';
end

% --- user-defined coefficients over a range ---
if ~isempty(parser.Results.Coefficients)
    anchorR1  = parser.Results.Range(:)';
    anchorEta = parser.Results.Coefficients(1) + parser.Results.Coefficients(2) * anchorR1;
end

% --- the struct: anchors, coefficients and the evaluating function ---
etaLine.anchorR1  = anchorR1;
etaLine.anchorEta = anchorEta;
etaLine.slope     = diff(anchorEta) / diff(anchorR1);
etaLine.intercept = anchorEta(1) - etaLine.slope * anchorR1(1);
% linear between the anchors, constant outside (as interpolated in the published maps)
etaLine.eta = @(R1) reshape(interp1(anchorR1(:), anchorEta(:), ...
    min(max(R1(:), anchorR1(1)), anchorR1(2)), 'linear'), size(R1));
end
