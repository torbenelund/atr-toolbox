function versionText = version()
%VERSION Version of atr-toolbox (semantic versioning), written to the JSON sidecar of every derivative.
%   versionText = atr.version()
%
%   Outputs
%     versionText   the version as text, e.g. '2.0.0'; the release tag on GitHub is 'v' followed by it
%
%   See also atr_setup.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

% --- set by hand at each release; the release tag on GitHub is 'v' followed by this text ---
versionText = '2.0.0';
end
