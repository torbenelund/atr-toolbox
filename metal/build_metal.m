function build_metal()
%BUILD_METAL Compile the optional Apple-GPU (Metal) MEX files (macOS on Apple Silicon).
%   build_metal()
%
%   Compiles nlm_c1_metal.mm (NLM filter) and nufft_adj_grid_metal.mm (gridding of the motion-correcting NUFFT in
%   the reconstruction) into MEX files in metal/. The Metal kernels are compiled at run time from source strings,
%   so only Xcode's command-line tools (clang) and the Metal and Foundation frameworks are needed. No inputs or
%   outputs. Afterwards atr.nlm.denoise(..., 'Backend', 'metal') and atr.recon.reconstruct(..., 'Metal', true)
%   use them.
%
%   See also atr.nlm.denoise, atr.recon.reconstruct, atr_setup.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

% --- Objective-C++ with ARC, linked against Metal and Foundation ---
folder = fileparts(mfilename('fullpath'));
flags  = {'-R2018a', 'CXXFLAGS=$CXXFLAGS -x objective-c++ -fobjc-arc -O3', ...
    'LDFLAGS=$LDFLAGS -framework Metal -framework Foundation', 'LINKEXPORTCPP=', '-outdir', folder};
for name = {'nlm_c1_metal', 'nufft_adj_grid_metal'}
    mex(flags{:}, fullfile(folder, [name{1} '.mm']));
end
end
