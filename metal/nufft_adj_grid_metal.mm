/*
 * nufft_adj_grid_metal.mm - adjoint table interpolation (gridding) of the MIRT NUFFT on the Apple GPU (Metal MEX)
 *
 * GPU version of interp3_table0_complex_per_adj (MIRT, Fessler; order 0, periodic, complex tables), which is
 * the slow part of nufft_adj_single in retroMoCoBox's motion correction (about 95 % of each NUFFT):
 *   Xk[k1,k2,k3] += conj(h1[n1] h2[n2] h3[n3]) * X[m] * conj(phase_shift[m])
 * for the J1 x J2 x J3 grid points around each sample m, with periodic wrap-around. The integer offsets koff and
 * the table indices n0 are computed once in double precision on the CPU (atr_nufft_adj_metal('init', st)), so the
 * kernel uses exactly MIRT's neighbours and table entries; only the accumulation is in single precision
 * (atomic adds, so the order of the additions varies from run to run).
 *
 * syntax:
 *   nufft_adj_grid_metal('init', koff, n0, h1, h2, h3, ps, J, L, Kd)
 *       koff, n0  int16 M x 3 (koff = 1 + floor(t - J/2), n0 = round((t - koff) L), MIRT's rounding)
 *       h1..h3    complex tables (J L + 1), ps complex M x 1 (st.phase_shift), J, L, Kd 1 x 3
 *   [Xk, tim] = nufft_adj_grid_metal(X)    X complex single M x 1 -> Xk complex single prod(Kd) x 1
 *   nufft_adj_grid_metal('clear')
 * tim = [t_in t_gpu t_out t_total] seconds.
 *
 * Build: build_metal.m
 *
 * Torben Ellegaard Lund
 * Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.
 */
#include "gm_common.h"
#include <math.h>

static const char *src =
"#include <metal_stdlib>\n"
"using namespace metal;\n"
"struct P { uint M; int J1, J2, J3, L1, L2, L3, K1, K2, K3, c1, c2, c3; };\n"
"kernel void grid(device const float2* X [[buffer(0)]], device const float2* ps [[buffer(1)]],\n"
"                 device const short* koff [[buffer(2)]], device const short* n0 [[buffer(3)]],\n"
"                 device const float2* h1 [[buffer(4)]], device const float2* h2 [[buffer(5)]],\n"
"                 device const float2* h3 [[buffer(6)]], device atomic_float* out [[buffer(7)]],\n"
"                 constant P& p [[buffer(8)]], uint m [[thread_position_in_grid]]) {\n"
"  if (m >= p.M) return;\n"
"  float2 x = X[m], s = ps[m];\n"
"  float2 f = float2(x.x * s.x + x.y * s.y, x.y * s.x - x.x * s.y);   /* X * conj(ps) */\n"
"  if (f.x == 0.0f && f.y == 0.0f) return;                           /* zero samples add nothing */\n"
"  int ko1 = koff[m], ko2 = koff[p.M + m], ko3 = koff[2 * p.M + m];\n"
"  int b1  = p.c1 + n0[m], b2 = p.c2 + n0[p.M + m], b3 = p.c3 + n0[2 * p.M + m];\n"
"  for (int j3 = 0; j3 < p.J3; j3++) {\n"
"    float2 c  = h3[b3 - j3 * p.L3];\n"
"    float2 v3 = float2(c.x * f.x + c.y * f.y, c.x * f.y - c.y * f.x);\n"
"    int k3    = ko3 + j3; k3 -= p.K3 * (int)floor((float)k3 / (float)p.K3);\n"
"    for (int j2 = 0; j2 < p.J2; j2++) {\n"
"      float2 d  = h2[b2 - j2 * p.L2];\n"
"      float2 v2 = float2(d.x * v3.x + d.y * v3.y, d.x * v3.y - d.y * v3.x);\n"
"      int k2    = ko2 + j2; k2 -= p.K2 * (int)floor((float)k2 / (float)p.K2);\n"
"      uint base = (uint)((k3 * p.K2 + k2) * p.K1);\n"
"      for (int j1 = 0; j1 < p.J1; j1++) {\n"
"        float2 e = h1[b1 - j1 * p.L1];\n"
"        int k1   = ko1 + j1; k1 -= p.K1 * (int)floor((float)k1 / (float)p.K1);\n"
"        uint kk  = 2u * (base + (uint)k1);\n"
"        atomic_fetch_add_explicit(&out[kk],      e.x * v2.x + e.y * v2.y, memory_order_relaxed);\n"
"        atomic_fetch_add_explicit(&out[kk + 1u], e.x * v2.y - e.y * v2.x, memory_order_relaxed);\n"
"      }\n"
"    }\n"
"  }\n"
"}\n";

static id<MTLComputePipelineState> pso = nil;
static gm_buf bX, bPs, bKoff, bN0, bH[3], bO;
static size_t gM = 0, gK = 0;
static int gJ[3], gL[3], gKd[3], gC[3];

static void release_all(void)
{
    int i;
    bX.b = bPs.b = bKoff.b = bN0.b = bO.b = nil; bX.cap = bPs.cap = bKoff.cap = bN0.cap = bO.cap = 0;
    for (i = 0; i < 3; i++) { bH[i].b = nil; bH[i].cap = 0; }
    gM = 0; gK = 0;
}
static void cleanup(void) { release_all(); pso = nil; gm_queue = nil; gm_dev = nil; }

/* complex mxArray (double or single, interleaved) -> float2 buffer */
static void to_float2(const mxArray *A, float *dst, size_t n)
{
    size_t i;
    if (!mxIsComplex(A)) {
        if (mxIsDouble(A)) { const double *s = mxGetDoubles(A); for (i = 0; i < n; i++) { dst[2*i] = (float)s[i]; dst[2*i+1] = 0; } }
        else { const float *s = mxGetSingles(A); for (i = 0; i < n; i++) { dst[2*i] = s[i]; dst[2*i+1] = 0; } }
    } else if (mxIsDouble(A)) {
        const mxComplexDouble *s = mxGetComplexDoubles(A); for (i = 0; i < n; i++) { dst[2*i] = (float)s[i].real; dst[2*i+1] = (float)s[i].imag; }
    } else if (mxIsSingle(A)) {
        memcpy(dst, mxGetComplexSingles(A), n * 2 * sizeof(float));
    } else mexErrMsgIdAndTxt("atr:nufft_metal", "complex double or single expected");
}

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
    @autoreleasepool {
    double t0 = gm_now();
    gm_init_device();
    if (!pso) { pso = gm_pipeline(src, "grid"); mexAtExit(cleanup); }
    if (nrhs >= 1 && mxIsChar(prhs[0])) {
        char cmd[16]; mxGetString(prhs[0], cmd, sizeof(cmd));
        if (!strcmp(cmd, "clear")) { release_all(); return; }
        if (strcmp(cmd, "init") || nrhs != 10) mexErrMsgIdAndTxt("atr:nufft_metal", "usage: init, koff, n0, h1, h2, h3, ps, J, L, Kd");
        size_t M = mxGetM(prhs[1]);
        if (!mxIsInt16(prhs[1]) || !mxIsInt16(prhs[2]) || mxGetN(prhs[1]) != 3 || mxGetM(prhs[2]) != M || mxGetN(prhs[2]) != 3)
            mexErrMsgIdAndTxt("atr:nufft_metal", "koff and n0 must be int16 M x 3");
        if (mxGetNumberOfElements(prhs[6]) != M) mexErrMsgIdAndTxt("atr:nufft_metal", "ps must have M elements");
        memcpy(gm_ensure(&bKoff, M * 3 * sizeof(int16_t)), mxGetData(prhs[1]), M * 3 * sizeof(int16_t));
        memcpy(gm_ensure(&bN0, M * 3 * sizeof(int16_t)), mxGetData(prhs[2]), M * 3 * sizeof(int16_t));
        int d;
        for (d = 0; d < 3; d++) {
            size_t nh = mxGetNumberOfElements(prhs[3 + d]);
            to_float2(prhs[3 + d], (float *)gm_ensure(&bH[d], nh * 2 * sizeof(float)), nh);
            gJ[d] = (int)mxGetPr(prhs[7])[d]; gL[d] = (int)mxGetPr(prhs[8])[d]; gKd[d] = (int)mxGetPr(prhs[9])[d];
            gC[d] = (int)floor(gJ[d] * gL[d] / 2.0);
            if ((size_t)(gJ[d] * gL[d] + 1) != nh) mexErrMsgIdAndTxt("atr:nufft_metal", "table %d must have J L + 1 entries", d + 1);
        }
        to_float2(prhs[6], (float *)gm_ensure(&bPs, M * 2 * sizeof(float)), M);
        gM = M; gK = (size_t)gKd[0] * gKd[1] * gKd[2];
        gm_ensure(&bO, gK * 2 * sizeof(float));
        gm_ensure(&bX, M * 2 * sizeof(float));
        return;
    }
    if (!gM) mexErrMsgIdAndTxt("atr:nufft_metal", "call nufft_adj_grid_metal('init', ...) first");
    if (nrhs != 1 || mxGetNumberOfElements(prhs[0]) != gM) mexErrMsgIdAndTxt("atr:nufft_metal", "X must have M elements");
    to_float2(prhs[0], (float *)[bX.b contents], gM);
    double t1 = gm_now();
    struct { uint32_t M; int32_t J1, J2, J3, L1, L2, L3, K1, K2, K3, c1, c2, c3; } p =
        { (uint32_t)gM, gJ[0], gJ[1], gJ[2], gL[0], gL[1], gL[2], gKd[0], gKd[1], gKd[2], gC[0], gC[1], gC[2] };
    id<MTLCommandBuffer> cb        = [gm_queue commandBuffer];
    id<MTLBlitCommandEncoder> blit = [cb blitCommandEncoder];
    [blit fillBuffer:bO.b range:NSMakeRange(0, gK * 2 * sizeof(float)) value:0];
    [blit endEncoding];
    id<MTLComputeCommandEncoder> enc = [cb computeCommandEncoder];
    [enc setComputePipelineState:pso];
    [enc setBuffer:bX.b offset:0 atIndex:0];
    [enc setBuffer:bPs.b offset:0 atIndex:1];
    [enc setBuffer:bKoff.b offset:0 atIndex:2];
    [enc setBuffer:bN0.b offset:0 atIndex:3];
    [enc setBuffer:bH[0].b offset:0 atIndex:4];
    [enc setBuffer:bH[1].b offset:0 atIndex:5];
    [enc setBuffer:bH[2].b offset:0 atIndex:6];
    [enc setBuffer:bO.b offset:0 atIndex:7];
    [enc setBytes:&p length:sizeof(p) atIndex:8];
    NSUInteger tg = pso.maxTotalThreadsPerThreadgroup < 256 ? pso.maxTotalThreadsPerThreadgroup : 256;
    [enc dispatchThreads:MTLSizeMake(gM, 1, 1) threadsPerThreadgroup:MTLSizeMake(tg, 1, 1)];
    [enc endEncoding];
    [cb commit];
    [cb waitUntilCompleted];
    if (cb.status == MTLCommandBufferStatusError)
        mexErrMsgIdAndTxt("gm:gpu", "GPU error: %s", [[cb.error localizedDescription] UTF8String]);
    double tgpu = cb.GPUEndTime - cb.GPUStartTime, t2 = gm_now();
    plhs[0] = mxCreateNumericMatrix(gK, 1, mxSINGLE_CLASS, mxCOMPLEX);
    memcpy(mxGetComplexSingles(plhs[0]), [bO.b contents], gK * 2 * sizeof(float));
    double t3 = gm_now();
    if (nlhs > 1) {
        plhs[1] = mxCreateDoubleMatrix(1, 4, mxREAL);
        double *tt = mxGetPr(plhs[1]);
        tt[0] = t1 - t0; tt[1] = tgpu; tt[2] = t3 - t2; tt[3] = t3 - t0;
    }
    }
}
