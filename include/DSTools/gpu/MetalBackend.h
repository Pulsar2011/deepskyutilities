//
//  MetalBackend.h
//
//  Metal compute implementation of the Backend interface (macOS 15 or later).
//
//  Architecture:
//    • No Xcode and no metallib at build time: the Metal Shading Language source is
//      DSTmorph_ops.h followed by shaders/morpho.metal, embedded in libDSTools by
//      cmake/EmbedMSL.cmake and compiled at runtime with MTL::Device::newLibrary().
//      The per-pixel functions are therefore those of the CPU and CUDA/HIP paths
//      (computation type float, as in morpho.cu).
//    • The library is compiled once per process (first MetalBackend constructed) with
//      the safe math mode, so NaN and Inf follow IEEE-754 as on the CPU.
//    • Three kernel families per pixel type, chosen inside runKernel() from the op:
//        morph_*    DILATE, ERODE, CORRELATE, nCORRELATE on N-D images
//        fold_*     MIN, MAX, MEAN, MEDIAN, SUM, RMS, RMSE, wMEDIAN
//        morph2d_*  DILATE, ERODE, CORRELATE, nCORRELATE for a 2-D image and 2-D kernel
//                   (2-D grid, 32-bit indices, same loop order as the generic functions)
//    • Device buffers are MTL::Buffer objects in shared storage: upload/download are
//      memcpy, no staging. Outputs are written in the pixel type directly; the
//      float → integer conversion follows writePixel() in morpho.comp (8/16-bit values
//      clamped to their range, uint32 at 0, then truncated toward zero).
//    • runKernel() is synchronous: it returns when the GPU has finished.
//
//  This header does not include metal-cpp: downstream projects do not need it.
//  Compile guard: USE_METAL.
//
//  Licensed under PolyForm Noncommercial 1.0.0

#ifndef __DST_MetalBackend__
#define __DST_MetalBackend__

#include "Backend.h"

#include <memory>
#include <string>

namespace DST { namespace GPU {

class MetalBackend : public Backend
{
public:
    /// Never throws: when Metal cannot be used, available() is false and compileLog() says why.
    MetalBackend();
    ~MetalBackend() override;

    // Non-copyable
    MetalBackend(const MetalBackend&)            = delete;
    MetalBackend& operator=(const MetalBackend&) = delete;

    const char* name() const override { return "metal"; }
    bool available() const override;

    // ------------------------------------------------------------------
    // Memory management — MTL::Buffer in shared (unified) storage
    // ------------------------------------------------------------------
    DeviceBuffer allocate(size_t bytes) override;
    void upload  (DeviceBuffer dst, const void* src, size_t bytes) override;
    void download(void* dst, DeviceBuffer src, size_t bytes) override;
    void free    (DeviceBuffer buf) override;

    // ------------------------------------------------------------------
    // Kernel execution
    // ------------------------------------------------------------------
    void runKernel(Morphology::ktype  op,
                   DeviceBuffer       in,
                   DeviceBuffer       mask,
                   DeviceBuffer       out,
                   DeviceBuffer       kernelW,
                   DeviceBuffer       kSizes,
                   DeviceBuffer       kCenter,
                   size_t             kDim,
                   size_t             kSize,
                   DeviceBuffer       imgSizes,
                   size_t             imgDim,
                   size_t             nPixels,
                   PixelType          pixelType,
                   bool               normalize = false) override;

    // ------------------------------------------------------------------
    // Diagnostics
    // ------------------------------------------------------------------
    /// Messages of the MSL compilation, or the reason the backend is unavailable
    /// (macOS older than 15, no Metal device, compilation error). Empty when all went well.
    const std::string& compileLog() const;

    /// Name of the Metal device (e.g. "Apple M2 Pro"); empty when there is none.
    const std::string& deviceName() const;

private:
    struct Impl;                    // metal-cpp objects, defined in MetalBackend.cpp
    std::unique_ptr<Impl> impl_;
};

}} // namespace DST::GPU

#endif // __DST_MetalBackend__
