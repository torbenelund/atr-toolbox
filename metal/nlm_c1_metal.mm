/*
 * nlm_c1_metal.mm - sigma-normalised non-local means with centre weight 1 on the Apple GPU (Metal MEX)
 *
 * GPU version of the CPU filter in atr.nlm.denoise (same operations, single precision):
 *   for each neighbour offset d in the search window (2 sR + 1)^3 without the centre,
 *     D = patch mean over 3^3 of (R_i - R_j)^2 / (S_i^2 + S_j^2),
 *     w = exp(-max(D - 1, 0) / h^2)      (a NaN D gives w = 1, as MATLAB's max ignores NaN),
 *   out = (R + sum w R_j) / (1 + sum w).
 * Outside the volume the nearest voxel is used (padarray 'replicate' in the CPU version). The offsets are summed
 * in the CPU order (dz outer, dx inner), so the result differs from the CPU only by rounding in the patch sums
 * and in exp.
 *
 * syntax:
 *   [out, tim] = nlm_c1_metal(R, S, h, searchRadius [, mask])   mask uint8: neighbours with 0 get weight 0
 * R, S 3-D, same size, double or single; out single. tim = [t_in t_gpu t_out t_total] seconds.
 *
 * Build: metal/build_metal.m; used by atr.nlm.denoise(..., 'Backend', 'metal')
 *
 * Torben Ellegaard Lund
 * Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.
 */
#include "gm_common.h"

static const char *src =
"#include <metal_stdlib>\n"
"using namespace metal;\n"
"struct P { int nx, ny, nz, z0, nzChunk, sR; float h2; };\n"
"inline uint at(constant P& p, int i, int j, int k) {\n"
"  i = clamp(i, 0, p.nx - 1); j = clamp(j, 0, p.ny - 1); k = clamp(k, 0, p.nz - 1);\n"
"  return (uint)(i + p.nx * (j + p.ny * k));\n"
"}\n"
"kernel void nlm(device const float* R [[buffer(0)]], device const float* S [[buffer(1)]],\n"
"                device float* out [[buffer(2)]], constant P& p [[buffer(3)]],\n"
"                device const uchar* mask [[buffer(4)]],\n"
"                uint g [[thread_position_in_grid]]) {\n"
"  /* this thread's voxel (i, j, k) in the current slab */\n"
"  uint nxy = (uint)(p.nx * p.ny);\n"
"  if (g >= nxy * (uint)p.nzChunk) return;\n"
"  int i = (int)(g % (uint)p.nx), j = (int)((g / (uint)p.nx) % (uint)p.ny), k = (int)(g / nxy) + p.z0;\n"
"  /* the centre patch, read once */\n"
"  float a[27], sa[27];\n"
"  int n = 0;\n"
"  for (int ez = -1; ez <= 1; ez++) for (int ey = -1; ey <= 1; ey++) for (int ex = -1; ex <= 1; ex++) {\n"
"    uint q = at(p, i + ex, j + ey, k + ez); a[n] = R[q]; sa[n] = S[q] * S[q]; n++; }\n"
"  float centre = R[at(p, i, j, k)];\n"
"  /* centre weight 1 */\n"
"  float num = centre, den = 1.0f;\n"
"  for (int dz = -p.sR; dz <= p.sR; dz++) for (int dy = -p.sR; dy <= p.sR; dy++) for (int dx = -p.sR; dx <= p.sR; dx++) {\n"
"    if (dx == 0 && dy == 0 && dz == 0) continue;\n"
"    /* patch distance to neighbour d, normalised by the noise of both voxels */\n"
"    float D = 0.0f;\n"
"    n       = 0;\n"
"    for (int ez = -1; ez <= 1; ez++) for (int ey = -1; ey <= 1; ey++) for (int ex = -1; ex <= 1; ex++) {\n"
"      uint q  = at(p, i + ex + dx, j + ey + dy, k + ez + dz);\n"
"      float b = R[q], s = S[q];\n"
"      float t = a[n] - b;\n"
"      D += (t * t) / (sa[n] + s * s) * (1.0f / 27.0f);\n"
"      n++;\n"
"    }\n"
"    /* weight, and the neighbour's contribution */\n"
"    float e = D - 1.0f;\n"
"    float w = (e > 0.0f) ? exp(-e / p.h2) : 1.0f;\n"
"    uint jn = at(p, i + dx, j + dy, k + dz);\n"
"    w *= (float)mask[jn];                                 /* neighbours outside the mask: weight 0 */\n"
"    num += w * R[jn];\n"
"    den += w;\n"
"  }\n"
"  out[g + nxy * (uint)p.z0] = num / den;\n"
"}\n";

static id<MTLComputePipelineState> pso = nil;
static gm_buf bR, bS, bO, bM;

/* release the GPU objects when MATLAB clears the MEX file */
static void cleanup(void)
{
    bR.b = bS.b = bO.b = bM.b = nil; bR.cap = bS.cap = bO.cap = bM.cap = 0;
    pso  = nil; gm_queue = nil; gm_dev = nil;
}

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
    @autoreleasepool {
    double t0 = gm_now();
    /* check the inputs */
    if (nrhs != 4 && nrhs != 5) mexErrMsgIdAndTxt("atr:nlm_metal", "usage: nlm_c1_metal(R, S, h, searchRadius [, mask uint8])");
    if (mxGetNumberOfDimensions(prhs[0]) != 3) mexErrMsgIdAndTxt("atr:nlm_metal", "R must be 3-D");
    size_t N = mxGetNumberOfElements(prhs[0]);
    if (mxGetNumberOfElements(prhs[1]) != N) mexErrMsgIdAndTxt("atr:nlm_metal", "R and S must have the same size");
    const mwSize *d = mxGetDimensions(prhs[0]);
    /* device, compiled kernel, and the inputs in shared buffers */
    gm_init_device();
    if (!pso) { pso = gm_pipeline(src, "nlm"); mexAtExit(cleanup); }
    gm_to_float(prhs[0], (float *)gm_ensure(&bR, N * sizeof(float)));
    gm_to_float(prhs[1], (float *)gm_ensure(&bS, N * sizeof(float)));
    gm_ensure(&bO, N * sizeof(float));
    unsigned char *mk = (unsigned char *)gm_ensure(&bM, N);
    if (nrhs == 5) {
        if (!mxIsUint8(prhs[4]) || mxGetNumberOfElements(prhs[4]) != N) mexErrMsgIdAndTxt("atr:nlm_metal", "mask must be uint8 with the size of R");
        memcpy(mk, mxGetData(prhs[4]), N);
    } else memset(mk, 1, N);
    /* filter parameters */
    double h = mxGetScalar(prhs[2]);
    int sR = (int)mxGetScalar(prhs[3]);
    double t1 = gm_now();

    /* slabs of slices, one command buffer each (keeps every GPU submission short) */
    int nx        = (int)d[0], ny = (int)d[1], nz = (int)d[2];
    int chunk     = (int)((4u << 20) / ((size_t)nx * ny)); if (chunk < 1) chunk = 1;
    NSUInteger tg = pso.maxTotalThreadsPerThreadgroup < 256 ? pso.maxTotalThreadsPerThreadgroup : 256;
    NSMutableArray<id<MTLCommandBuffer>> *cbs = [NSMutableArray array];
    int z0;
    for (z0 = 0; z0 < nz; z0 += chunk) {
        struct { int32_t nx, ny, nz, z0, nzChunk, sR; float h2; } p =
            { nx, ny, nz, z0, (z0 + chunk <= nz ? chunk : nz - z0), sR, (float)(h * h) };
        id<MTLCommandBuffer> cb          = [gm_queue commandBuffer];
        id<MTLComputeCommandEncoder> enc = [cb computeCommandEncoder];
        [enc setComputePipelineState:pso];
        [enc setBuffer:bR.b offset:0 atIndex:0];
        [enc setBuffer:bS.b offset:0 atIndex:1];
        [enc setBuffer:bO.b offset:0 atIndex:2];
        [enc setBytes:&p length:sizeof(p) atIndex:3];
        [enc setBuffer:bM.b offset:0 atIndex:4];
        [enc dispatchThreads:MTLSizeMake((size_t)nx * ny * p.nzChunk, 1, 1) threadsPerThreadgroup:MTLSizeMake(tg, 1, 1)];
        [enc endEncoding];
        [cb commit];
        [cbs addObject:cb];
    }
    /* wait for all slabs and add up the GPU time */
    double tg_sum = 0;
    for (id<MTLCommandBuffer> cb in cbs) {
        [cb waitUntilCompleted];
        if (cb.status == MTLCommandBufferStatusError)
            mexErrMsgIdAndTxt("gm:gpu", "GPU error: %s", [[cb.error localizedDescription] UTF8String]);
        tg_sum += cb.GPUEndTime - cb.GPUStartTime;
    }
    double t2 = gm_now();
    /* result and timings */
    plhs[0] = mxCreateUninitNumericArray(3, (mwSize *)d, mxSINGLE_CLASS, mxREAL);
    memcpy(mxGetData(plhs[0]), [bO.b contents], N * sizeof(float));
    double t3 = gm_now();
    if (nlhs > 1) {
        plhs[1] = mxCreateDoubleMatrix(1, 4, mxREAL);
        double *tt = mxGetPr(plhs[1]);
        tt[0] = t1 - t0; tt[1] = tg_sum; tt[2] = t3 - t2; tt[3] = t3 - t0;
    }
    }
}
