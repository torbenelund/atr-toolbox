function W = atr_grappa_weights(source, target, method)
%ATR_GRAPPA_WEIGHTS GRAPPA weights: retroMoCoBox's pinv(src) * targ, or the normal equations in double.
%   W = atr_grappa_weights(src, targ, 'normal') solves (src' src) W = src' targ: about 18x faster than pinv at 0.6 mm
%   (src 6460 x 384, condition number about 200), weights within about 1e-11, images within about 1e-6 of the
%   pinv reconstruction (single-precision output). 'pinv' is retroMoCoBox's original solver.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. GPL-3 (part of recon_patch), see recon_patch/LICENSE.

switch method
    case 'pinv'
        W = pinv(source) * target;
    case 'normal'
        W = (source' * source) \ (source' * target);
    otherwise
        error('atr:grappa', 'Unknown solver %s.', method);
end
end
