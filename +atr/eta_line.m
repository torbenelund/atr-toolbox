function line = eta_line(varargin)
%ETA_LINE The tissue-dependent effective inversion efficiency eta(R1), a straight line in R1.
%   line = atr.eta_line() returns the line calibrated in the companion paper (pooled over three subjects, 3 T,
%   adiabatic inversion, Siemens MP2RAGE): eta(R1) = intercept + slope R1 between R1 = 0.05 and 2 s^-1, constant
%   outside.
%   line = atr.eta_line('Anchors', {anchorR1, anchorEta}) defines the line by its values anchorEta (1 x 2) at
%   anchorR1 (1 x 2).
%   line = atr.eta_line('Coefficients', [intercept slope]) defines it by its coefficients ('Range' sets the R1
%   range, default [0.05 2]).
%
%   The struct line has the fields anchorR1, anchorEta, intercept, slope and the function handle eta, so that
%   line.eta(R1) evaluates it (any array of R1). Pass it to atr.lookup or atr.r1map with 'Eta', line.
%
%   Example
%     line = atr.eta_line();
%     line.eta([0.3 0.7 1.1])          % CSF, GM, WM
%
%   See also atr.lookup, atr.r1map.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

% --- calibrated default: anchors of the pooled line of the companion paper (config eta_line.json, pooled) ---
p = inputParser;
p.addParameter('Anchors', {});
p.addParameter('Coefficients', []);
p.addParameter('Range', [0.05 2]);
p.parse(varargin{:});
anchorR1  = [0.05 2];
anchorEta = [1.0103050971037744 0.616188987465633];

% --- user-defined anchors ---
if ~isempty(p.Results.Anchors)
    anchorR1  = p.Results.Anchors{1}(:)';
    anchorEta = p.Results.Anchors{2}(:)';
end

% --- user-defined coefficients over a range ---
if ~isempty(p.Results.Coefficients)
    anchorR1  = p.Results.Range(:)';
    anchorEta = p.Results.Coefficients(1) + p.Results.Coefficients(2) * anchorR1;
end

% --- the struct: anchors, coefficients and the evaluating function ---
line.anchorR1  = anchorR1;
line.anchorEta = anchorEta;
line.slope     = diff(anchorEta) / diff(anchorR1);
line.intercept = anchorEta(1) - line.slope * anchorR1(1);
% linear between the anchors, constant outside (as interpolated in the published maps)
line.eta = @(R1) reshape(interp1(anchorR1(:), anchorEta(:), ...
    min(max(R1(:), anchorR1(1)), anchorR1(2)), 'linear'), size(R1));
end
