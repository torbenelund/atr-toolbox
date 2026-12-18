function output = atr_tukeyfilt3d(data, kc, w, isRadial)
%ATR_TUKEYFILT3D retroMoCoBox's tukeyfilt3d with the window kept between calls (same result).
%   tukeyfilt3d builds its window on every call (for the radial window: ndgrid and sqrt over the whole volume, about
%   0.1 s at 0.6 mm, called four times per coil). Here the window is built once per size and parameters, with the
%   same operations, and applied as tukeyfilt3d does.
%
%   See also tukeyfilt3d.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. GPL-3 (part of recon_patch), see recon_patch/LICENSE.

% --- the window of the last size and parameters, rebuilt only when they change ---
persistent windowKey window
volumeSize = size(data);
newKey     = [volumeSize(1:3), kc, w, isRadial];
if isempty(windowKey) || ~isequal(windowKey, newKey)
    % tukeyfilt3d of ones is the window itself
    window    = tukeyfilt3d(ones(volumeSize(1:3)), kc, w, isRadial);
    windowKey = newKey;
end

% --- applied to every volume beyond the first three dimensions ---
repeats      = volumeSize;
repeats(1:3) = 1;
output       = repmat(window, repeats) .* data;
end
