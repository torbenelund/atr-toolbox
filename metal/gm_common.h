/*
 * gm_common.h - shared Metal set-up for the gm_* MEX files (Apple Silicon)
 *
 * One MTLDevice / command queue per MEX file, kernels compiled at run time
 * from source strings (newLibraryWithSource: needs no offline Metal
 * toolchain), persistent shared-storage buffers that grow on demand
 * (unified memory: CPU writes, GPU reads, no blit).
 *
 * Torben Ellegaard Lund
 * Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.
 */
#pragma once
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include "mex.h"
#include <dispatch/dispatch.h>
#include <mach/mach_time.h>
#include <string.h>

static id<MTLDevice>       gm_dev   = nil;
static id<MTLCommandQueue> gm_queue = nil;

static double gm_now(void)
{
    static mach_timebase_info_data_t tb = {0, 0};
    if (tb.denom == 0) mach_timebase_info(&tb);
    return (double)mach_absolute_time() * tb.numer / tb.denom * 1e-9;
}

static void gm_init_device(void)
{
    if (gm_dev) return;
    gm_dev = MTLCreateSystemDefaultDevice();
    if (!gm_dev) mexErrMsgIdAndTxt("gm:nodevice", "no Metal device");
    gm_queue = [gm_dev newCommandQueue];
}

static id<MTLComputePipelineState> gm_pipeline(const char *src, const char *fname)
{
    NSError *err           = nil;
    MTLCompileOptions *opt = [MTLCompileOptions new];
    if (@available(macOS 15.0, *)) opt.mathMode = MTLMathModeSafe;   /* no fast-math reassociation */
    else opt.fastMathEnabled = NO;
    id<MTLLibrary> lib = [gm_dev newLibraryWithSource:[NSString stringWithUTF8String:src]
                                              options:opt error:&err];
    if (!lib) mexErrMsgIdAndTxt("gm:compile", "Metal compile failed: %s",
                                [[err localizedDescription] UTF8String]);
    id<MTLFunction> fn = [lib newFunctionWithName:[NSString stringWithUTF8String:fname]];
    if (!fn) mexErrMsgIdAndTxt("gm:compile", "kernel %s not found", fname);
    id<MTLComputePipelineState> p = [gm_dev newComputePipelineStateWithFunction:fn error:&err];
    if (!p) mexErrMsgIdAndTxt("gm:compile", "pipeline failed: %s",
                              [[err localizedDescription] UTF8String]);
    return p;
}

/* persistent shared buffer that grows on demand */
typedef struct { __strong id<MTLBuffer> b; size_t cap; } gm_buf;

static void *gm_ensure(gm_buf *B, size_t bytes)
{
    if (bytes < 16) bytes = 16;
    if (!B->b || B->cap < bytes) {
        size_t cap = bytes + bytes / 4;
        B->b = [gm_dev newBufferWithLength:cap options:MTLResourceStorageModeShared];
        if (!B->b) mexErrMsgIdAndTxt("gm:alloc", "buffer allocation (%zu bytes) failed", cap);
        B->cap = cap;
    }
    return [B->b contents];
}

/* copy an mxArray (double or single) into a float buffer, multithreaded */
typedef struct { const void *src; float *dst; size_t n; int isdouble; } gm_cvt_t;
static void gm_cvt_chunk(void *ctx, size_t c)
{
    gm_cvt_t *t  = (gm_cvt_t *)ctx;
    size_t chunk = 1 << 18, i0 = c * chunk, i1 = i0 + chunk < t->n ? i0 + chunk : t->n, i;
    if (t->isdouble) { const double *s = (const double *)t->src; for (i = i0; i < i1; i++) t->dst[i] = (float)s[i]; }
    else memcpy(t->dst + i0, (const float *)t->src + i0, (i1 - i0) * sizeof(float));
}
static void gm_to_float(const mxArray *A, float *dst)
{
    gm_cvt_t t = { mxGetData(A), dst, mxGetNumberOfElements(A), mxIsDouble(A) };
    if (!t.isdouble && !mxIsSingle(A)) mexErrMsgIdAndTxt("gm:type", "inputs must be double or single");
    size_t nch = (t.n + (1 << 18) - 1) >> 18;
    if (nch <= 1) { if (t.n) gm_cvt_chunk(&t, 0); return; }
    dispatch_apply_f(nch, dispatch_get_global_queue(QOS_CLASS_USER_INITIATED, 0), &t, gm_cvt_chunk);
}

/* run one 1-D grid of nthreads and wait; returns GPU execution time [s] */
static double gm_run(id<MTLComputePipelineState> p, NSArray<id<MTLBuffer>> *bufs,
                     const void *params, size_t psize, size_t nthreads)
{
    id<MTLCommandBuffer> cb          = [gm_queue commandBuffer];
    id<MTLComputeCommandEncoder> enc = [cb computeCommandEncoder];
    [enc setComputePipelineState:p];
    NSUInteger i;
    for (i = 0; i < [bufs count]; i++) [enc setBuffer:bufs[i] offset:0 atIndex:i];
    [enc setBytes:params length:psize atIndex:[bufs count]];
    NSUInteger tg = p.maxTotalThreadsPerThreadgroup < 256 ? p.maxTotalThreadsPerThreadgroup : 256;
    [enc dispatchThreads:MTLSizeMake(nthreads, 1, 1) threadsPerThreadgroup:MTLSizeMake(tg, 1, 1)];
    [enc endEncoding];
    [cb commit];
    [cb waitUntilCompleted];
    if (cb.status == MTLCommandBufferStatusError)
        mexErrMsgIdAndTxt("gm:gpu", "GPU error: %s", [[cb.error localizedDescription] UTF8String]);
    return cb.GPUEndTime - cb.GPUStartTime;
}
