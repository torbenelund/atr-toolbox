function x = atr_nufft_adj_metal(X, st)
%ATR_NUFFT_ADJ_METAL Adjoint NUFFT of retroMoCoBox (nufft_adj_single) with the gridding on the Apple GPU.
%   atr_nufft_adj_metal('init', st) uploads the NUFFT structure st of nufft_init (table, order 0, 3D) to the GPU:
%   the neighbour offsets and table indices of every sample are computed here in double precision, as MIRT's
%   interp3_table0_complex_per_adj does, so the GPU uses the same neighbours and table entries.
%   x = atr_nufft_adj_metal(X, st) then gives nufft_adj_single(X, st): gridding on the GPU
%   (nufft_adj_grid_metal, single-precision accumulation), inverse FFT, crop and scaling on the CPU, as in
%   nufft_adj_single. The gridding is about 95 % of the time of nufft_adj_single at 0.6 mm.
%
%   See also nufft_adj_grid_metal, build_metal.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. GPL-3 (part of recon_patch), see recon_patch/LICENSE.

if ischar(X)
    assert(strcmp(X, 'init') && numel(st.Nd) == 3, 'atr:nufft_metal', 'Usage: atr_nufft_adj_metal(''init'', st), 3D.');
    Kd = double(st.Kd(:)');
    J  = double(st.Jd(:)');
    L  = double(st.Ld(:)');
    tm = zeros(size(st.om));                            % t = omega / gamma exactly as nufft_table_adj: in the class
    for d = 1:3                                         % of st.om (single in retroMoCoBox), then stored as double
        tm(:, d) = st.om(:, d) / (2 * pi / Kd(d));
    end
    koff = 1 + floor(tm - J / 2);
    n0   = floor((tm - koff) .* L + 0.5);                 % MIRT's iround; neighbour j uses n0 - j L
    clear tm
    assert(all(koff(:) >= intmin('int16') & koff(:) <= intmax('int16')) && all(n0(:) <= intmax('int16')), ...
        'atr:nufft_metal', 'Offsets out of int16 range.');
    ps = complex(ones(st.M, 1));
    if isfield(st, 'phase_shift') && ~isempty(st.phase_shift)
        ps = st.phase_shift;
    end
    nufft_adj_grid_metal('init', int16(koff), int16(n0), st.h{1}, st.h{2}, st.h{3}, ps, J, L, Kd);
    x = [];
    return
end
Xk = nufft_adj_grid_metal(single(X(:)));
Kd = st.Kd;
Nd = st.Nd;
x  = prod(Kd) * ifftn_fast(reshape(Xk, [Kd 1]));
x  = x(1:Nd(1), 1:Nd(2), 1:Nd(3));
x  = x .* reshape(conj(st.sn), Nd);
end
