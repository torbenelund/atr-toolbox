function build_metal()
%BUILD_METAL Compile the optional Apple-GPU (Metal) MEX files (macOS on Apple Silicon).
%   build_metal() compiles nlm_c1_metal.mm (NLM filter) and nufft_adj_grid_metal.mm (gridding of the motion-correcting
%   NUFFT in the reconstruction) into MEX files in this folder. The Metal kernel is compiled at run time
%   from a source string, so only Xcode's command-line tools (clang) and the Metal and Foundation frameworks are
%   needed. Afterwards atr.nlm_filter(..., 'Backend', 'metal') and atr.recon_mp2rage(..., 'Metal', true) use them.
%
%   See also atr.nlm_filter, atr.recon_mp2rage, atr_setup.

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
