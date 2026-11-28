// morpho.metal
//
// Metal compute kernels for morphological operations (MetalBackend).
//
// Not a stand-alone file: cmake/EmbedMSL.cmake appends it to DSTmorph_ops.h and embeds the
// result in libDSTools as one MSL source (kMorphoMSL), which MetalBackend compiles at runtime
// with newLibrary(). The per-pixel functions are those of DSTmorph_ops.h, used by the CPU and
// CUDA/HIP paths, instantiated with U = float as in morpho.cu. This file adds the dispatch and
// the conversion back to the pixel type, which follows writePixel() in morpho.comp.
//
// Buffers (same order as the Vulkan bindings):
//   0 in        pixel type          1 mask      bool[nPixels] (4-byte dummy when hasMask = 0)
//   2 out       pixel type          3 kw        float[kSize]  kernel weights
//   4 kSizes    size_t[kDim]        5 kCenter   ptrdiff_t[kDim]
//   6 imgSizes  size_t[imgDim]      7 Params    (setBytes)
//
// Kernels, per pixel type (suffix u8 i8 u16 i16 u32 i32 f32, in PixelType order):
//   morph_*    DILATE, ERODE, CORRELATE, nCORRELATE on N-D images (1-D grid)
//   fold_*     MIN, MAX, MEAN, MEDIAN, SUM, RMS, RMSE, wMEDIAN (1-D grid); kept apart so that the
//              median arrays of pixel_fold do not weigh on the other pipelines
//   morph2d_*  DILATE, ERODE, CORRELATE, nCORRELATE for a 2-D image and a 2-D kernel (2-D grid,
//              32-bit indices, no division). The loops visit the kernel elements in the order of
//              the generic functions, so the results are the same.
//
// ktype values (DSTmorpho.h; checked by static_asserts in MetalBackend.cpp):
//   MIN=0 MAX=1 MEAN=2 MEDIAN=3 SUM=4 RMS=5 RMSE=6 DILATE=7 ERODE=8 CORRELATE=13 nCORRELATE=14 wMEDIAN=15
//
// Licensed under PolyForm Noncommercial 1.0.0

using namespace metal;

namespace dst_metal {

namespace ops = DST::Morphology::ops;

constant int OP_DILATE     = 7;
constant int OP_ERODE      = 8;
constant int OP_nCORRELATE = 14;

// Must match struct Params in MetalBackend.cpp
struct Params
{
    uint nPixels;
    uint kDim;
    uint kSize;
    uint imgDim;
    int  op;
    int  normalize;
    int  hasMask;
    int  pad;
};

// ============================================================
//  float → pixel type, as writePixel() in morpho.comp: 8/16-bit types are clamped to their
//  range, uint32 at 0 only, then the value is truncated toward zero
// ============================================================
template<typename P> inline P to_pixel(float v);
template<> inline uchar  to_pixel<uchar> (float v) { return uchar (clamp(v,     0.0f,   255.0f)); }
template<> inline char   to_pixel<char>  (float v) { return char  (clamp(v,  -128.0f,   127.0f)); }
template<> inline ushort to_pixel<ushort>(float v) { return ushort(clamp(v,     0.0f, 65535.0f)); }
template<> inline short  to_pixel<short> (float v) { return short (clamp(v, -32768.0f, 32767.0f)); }
template<> inline uint   to_pixel<uint>  (float v) { return uint  (max(v, 0.0f)); }
template<> inline int    to_pixel<int>   (float v) { return int   (v); }
template<> inline float  to_pixel<float> (float v) { return v; }

// ============================================================
//  Generic N-D paths: the DSTmorph_ops.h functions, dispatched as in morpho.cu
// ============================================================
template<typename P>
inline void morph_body(device const P*         in,
                       device const bool*      mask,
                       device P*               out,
                       device const float*     kw,
                       device const size_t*    kSizes,
                       device const ptrdiff_t* kCenter,
                       device const size_t*    imgSizes,
                       constant Params&        p,
                       uint                    i)
{
    if(i >= p.nPixels) return;
    device const bool* m = (p.hasMask != 0) ? mask : nullptr;

    float r;
    if(p.op == OP_DILATE)
        r = ops::pixel_dilation<float, P>(in, m, kw, kSizes, p.kDim, p.kSize, kCenter, imgSizes, p.imgDim, i);
    else if(p.op == OP_ERODE)
        r = ops::pixel_erosion<float, P>(in, m, kw, kSizes, p.kDim, p.kSize, kCenter, imgSizes, p.imgDim, i);
    else   // CORRELATE, nCORRELATE
        r = ops::pixel_correlate<float, P>(in, m, kw, kSizes, p.kDim, p.kSize, kCenter, imgSizes, p.imgDim, i,
                                           p.op == OP_nCORRELATE || p.normalize != 0);

    out[i] = to_pixel<P>(r);
}

template<typename P>
inline void fold_body(device const P*         in,
                      device const bool*      mask,
                      device P*               out,
                      device const float*     kw,
                      device const size_t*    kSizes,
                      device const ptrdiff_t* kCenter,
                      device const size_t*    imgSizes,
                      constant Params&        p,
                      uint                    i)
{
    if(i >= p.nPixels) return;
    device const bool* m = (p.hasMask != 0) ? mask : nullptr;

    const float r = ops::pixel_fold<float, P>(in, m, kw, kSizes, p.kDim, p.kSize, kCenter, imgSizes, p.imgDim, i,
                                              static_cast<ops::fold_op>(p.op));
    out[i] = to_pixel<P>(r);
}

// ============================================================
//  2-D fast path (2-D image, 2-D kernel). Same rules as pixel_dilation / pixel_erosion /
//  pixel_correlate: weights <= 0 are outside the dilation/erosion footprint, null weights are
//  skipped by correlate, out-of-bounds and masked pixels are skipped. Kernel element kj is
//  visited in increasing order with the decode of the generic function:
//    dilation, correlate  kj = k1 * ks0 + k0   (kernel axis 0 fastest, decode_kernel_idx_asc)
//    erosion              kj = k0 * ks1 + k1   (kernel axis 1 fastest, decode_kernel_idx_desc)
// ============================================================
template<typename P>
inline void morph2d_body(device const P*         in,
                         device const bool*      mask,
                         device P*               out,
                         device const float*     kw,
                         device const size_t*    kSizes,
                         device const ptrdiff_t* kCenter,
                         device const size_t*    imgSizes,
                         constant Params&        p,
                         uint2                   gid)
{
    const int W = int(imgSizes[0]);
    const int H = int(imgSizes[1]);
    const int x = int(gid.x);
    const int y = int(gid.y);
    if(x >= W || y >= H) return;

    const int  ks0 = int(kSizes[0]),  ks1 = int(kSizes[1]);
    const int  kc0 = int(kCenter[0]), kc1 = int(kCenter[1]);
    const bool useMask = (p.hasMask != 0);
    const uint i = uint(y) * uint(W) + uint(x);

    float r = 0.0f;

    if(p.op == OP_ERODE)
    {
        float res   = FLT_MAX;
        bool  found = false;
        uint  kj    = 0;
        for(int k0 = 0; k0 < ks0; ++k0)
        {
            const int tx = x + k0 - kc0;
            for(int k1 = 0; k1 < ks1; ++k1, ++kj)
            {
                if(!(kw[kj] > 0.0f)) continue;
                const int ty = y + k1 - kc1;
                if(tx < 0 || tx >= W || ty < 0 || ty >= H) continue;
                const uint t = uint(ty) * uint(W) + uint(tx);
                if(useMask && mask[t]) continue;
                const float v = float(in[t]);
                if(!found || v < res) { res = v; found = true; }
            }
        }
        r = found ? res : 0.0f;
    }
    else if(p.op == OP_DILATE)
    {
        float res   = -FLT_MAX;
        bool  found = false;
        uint  kj    = 0;
        for(int k1 = 0; k1 < ks1; ++k1)
        {
            const int ty = y + k1 - kc1;
            for(int k0 = 0; k0 < ks0; ++k0, ++kj)
            {
                if(!(kw[kj] > 0.0f)) continue;
                const int tx = x + k0 - kc0;
                if(tx < 0 || tx >= W || ty < 0 || ty >= H) continue;
                const uint t = uint(ty) * uint(W) + uint(tx);
                if(useMask && mask[t]) continue;
                const float v = float(in[t]);
                if(!found || v > res) { res = v; found = true; }
            }
        }
        r = found ? res : 0.0f;
    }
    else   // CORRELATE, nCORRELATE
    {
        const bool norm = (p.op == OP_nCORRELATE || p.normalize != 0);
        float acc  = 0.0f;
        float wsum = 0.0f;
        uint  kj   = 0;
        for(int k1 = 0; k1 < ks1; ++k1)
        {
            const int ty = y + k1 - kc1;
            for(int k0 = 0; k0 < ks0; ++k0, ++kj)
            {
                const float w = kw[kj];
                if(w == 0.0f) continue;   // adds nothing to acc nor to wsum
                const int tx = x + k0 - kc0;
                if(tx < 0 || tx >= W || ty < 0 || ty >= H) continue;
                const uint t = uint(ty) * uint(W) + uint(tx);
                if(useMask && mask[t]) continue;
                acc += float(in[t]) * w;
                if(norm)
                {
                    const float aw = (w < 0.0f) ? -w : w;
                    if(aw == aw) wsum += aw;   // NaN guard on kernel weight
                }
            }
        }
        if(norm && wsum != 0.0f) acc /= wsum;
        r = acc;
    }

    out[i] = to_pixel<P>(r);
}

} // namespace dst_metal

// ============================================================
//  Kernel entry points, one set per pixel type
// ============================================================
#define DST_MORPHO_ARGS(P)                                          \
    device const P*         in       [[buffer(0)]],                 \
    device const bool*      mask     [[buffer(1)]],                 \
    device P*               out      [[buffer(2)]],                 \
    device const float*     kw       [[buffer(3)]],                 \
    device const size_t*    kSizes   [[buffer(4)]],                 \
    device const ptrdiff_t* kCenter  [[buffer(5)]],                 \
    device const size_t*    imgSizes [[buffer(6)]],                 \
    constant dst_metal::Params& p    [[buffer(7)]]

#define DST_MORPHO_KERNELS(SUFFIX, P)                                                               \
kernel void morph_##SUFFIX(DST_MORPHO_ARGS(P), uint i [[thread_position_in_grid]])                  \
{ dst_metal::morph_body<P>(in, mask, out, kw, kSizes, kCenter, imgSizes, p, i); }                   \
kernel void fold_##SUFFIX(DST_MORPHO_ARGS(P), uint i [[thread_position_in_grid]])                   \
{ dst_metal::fold_body<P>(in, mask, out, kw, kSizes, kCenter, imgSizes, p, i); }                    \
kernel void morph2d_##SUFFIX(DST_MORPHO_ARGS(P), uint2 gid [[thread_position_in_grid]])             \
{ dst_metal::morph2d_body<P>(in, mask, out, kw, kSizes, kCenter, imgSizes, p, gid); }

DST_MORPHO_KERNELS(u8,  uchar)
DST_MORPHO_KERNELS(i8,  char)
DST_MORPHO_KERNELS(u16, ushort)
DST_MORPHO_KERNELS(i16, short)
DST_MORPHO_KERNELS(u32, uint)
DST_MORPHO_KERNELS(i32, int)
DST_MORPHO_KERNELS(f32, float)

#undef DST_MORPHO_KERNELS
#undef DST_MORPHO_ARGS
