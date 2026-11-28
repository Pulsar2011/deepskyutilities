//
//  gTest_morpho-GPU.cxx
//
//  Pixel-by-pixel validation of the GPU backend DSTools is built with:
//    USE_METAL   MetalBackend  + shaders/morpho.metal (with DSTmorph_ops.h compiled as MSL)
//    USE_VULKAN  VulkanBackend + shaders/morpho.comp
//  Without a GPU backend the tests skip.
//
//  Every test runs the operation through GPUContext on the backend built directly (never
//  through Backend::create(), which silently falls back to the CPU) and compares each output
//  pixel with a host reference: the DSTmorph_ops.h per-pixel functions computed in float
//  (U = float, as morpho.cu does), converted back to the pixel type the way writePixel() in
//  morpho.comp does (clamp, then truncate toward zero). Both shaders follow that contract, so
//  running this file in a Metal build and in a Vulkan build cross-checks the two backends.
//
//  Coverage:
//    • every GPU pixel type (8/16/32-bit integers, float) on an odd, non-square image
//      (37×23 = 851 pixels, not a multiple of 4) with asymmetric 5×3 kernels;
//    • every operation the shaders dispatch: DILATE, ERODE, CORRELATE, nCORRELATE and the
//      fold operations MIN, MAX, MEAN, MEDIAN, SUM, RMS, RMSE, wMEDIAN;
//    • masked pixels, NaN pixels, and Inf pixels under zero kernel weights (0 × Inf = NaN);
//    • two chained runs in one GPUContext: the second run writes into the buffer that held
//      the input image, so an output word left partly uncleared corrupts the last pixels;
//    • a 3-D cube with 3-D and 2-D kernels (generic N-D index decoding);
//    • 2-D images with even, thin and wider-than-image kernels (2-D fast path of Metal);
//    • MEDIAN / wMEDIAN kernels larger than MAX_KERNEL_SIZE;
//    • an image larger than 65535 × 256 pixels, the dispatch size Vulkan guarantees;
//    • Metal only: the embedded MSL compiles (the failure message is the compiler log), and
//      a buffer round trip.
//
//  When DSTools is built with a GPU backend, the tests fail (they do not skip) if that
//  backend cannot be initialised.
//
//  Licensed under PolyForm Noncommercial 1.0.0

#include <gtest/gtest.h>

#if !defined(USE_METAL) && !defined(USE_VULKAN)

TEST(GPUTest, NotBuilt)
{
    GTEST_SKIP() << "DSTools built without a GPU backend (USE_METAL and USE_VULKAN are OFF)";
}

#else

#include <DSTools/DSTmorpho.h>        // kernel<T>, ktype
#include <DSTools/DSTmorph_ops.h>     // per-pixel reference functions
#include <DSTools/gpu/GPUContext.h>
#ifdef USE_METAL
#  include <DSTools/gpu/MetalBackend.h>
#else
#  include <DSTools/gpu/VulkanBackend.h>
#endif

#include <DSTfits/FITSimg.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <memory>
#include <random>
#include <string>
#include <type_traits>
#include <utility>
#include <valarray>
#include <vector>

using DSL::FITSimg;
using DST::Morphology::kernel;
using DST::Morphology::ktype;
namespace ops = DST::Morphology::ops;

namespace {

// ============================================================
//  One backend for the whole executable: the GPU backend DSTools is built with
// ============================================================
#ifdef USE_METAL
using TestedBackend = DST::GPU::MetalBackend;
#else
using TestedBackend = DST::GPU::VulkanBackend;
#endif

class GPUEnvironment : public ::testing::Environment
{
public:
    void SetUp()    override { backend = std::make_unique<TestedBackend>(); }
    void TearDown() override { backend.reset(); }

    static inline std::unique_ptr<TestedBackend> backend;
};

[[maybe_unused]] ::testing::Environment* const gGPUEnvironment =
    ::testing::AddGlobalTestEnvironment(new GPUEnvironment);

/// Why the backend is unavailable, for the failure messages
std::string unavailableMessage()
{
#ifdef USE_METAL
    return "MetalBackend is compiled in but unavailable:\n"
         + (GPUEnvironment::backend ? GPUEnvironment::backend->compileLog() : std::string("not created"));
#else
    return "VulkanBackend is compiled in but unavailable (no Vulkan device, or morpho.spv not found); "
           "VK_LOADER_DEBUG=driver shows which drivers the Vulkan loader found";
#endif
}

// ============================================================
//  Helpers
// ============================================================

/// Vulkan guarantees maxComputeWorkGroupCount[0] >= 65535, and morpho.comp has local_size_x = 256
/// (Metal has no such small limit; the test then simply checks a large image)
constexpr size_t kGuaranteedDispatchPixels = size_t(65535) * 256;

std::string opName(ktype op)
{
    static const char* const names[] = {"MIN", "MAX", "MEAN", "MEDIAN", "SUM", "RMS", "RMSE",
                                        "DILATE", "ERODE", "OPEN", "CLOSE", "WHITE_TOPHAT",
                                        "BLACK_TOPHAT", "CORRELATE", "nCORRELATE", "wMEDIAN"};
    const int i = static_cast<int>(op);
    return (i >= 0 && i < 16) ? names[i] : std::to_string(i);
}

/// Image shape (FITScube axes 1..N)
std::vector<size_t> shapeOf(const DSL::FITScube& img)
{
    std::vector<size_t> shape(img.GetDimension());
    for(size_t d = 0; d < shape.size(); ++d) shape[d] = img.Size(d + 1);
    return shape;
}

/// Pixel range of the random images: inside the type, with negative values for signed types
template<typename K>
std::pair<double, double> pixelRange()
{
    const double lo = std::is_signed_v<K> ? -100.0 : 0.0;
    return {lo, sizeof(K) == 1 ? 120.0 : 1000.0};
}

/// Random image with values uniform in [lo, hi] (rounded for integer types)
template<typename K>
std::shared_ptr<FITSimg<K>> randomImage(const std::vector<size_t>& shape, double lo, double hi, unsigned seed)
{
    auto img = std::make_shared<FITSimg<K>>(shape);
    K* p = img->template raw_data<K>();
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> dist(lo, hi);
    for(size_t i = 0; i < img->Nelements(); ++i)
    {
        if constexpr (std::is_integral_v<K>) p[i] = static_cast<K>(std::lround(dist(rng)));
        else                                 p[i] = static_cast<K>(dist(rng));
    }
    return img;
}

/// Mask about 10 % of the pixels, always including the first and the last one
template<typename K>
void maskRandomPixels(FITSimg<K>& img, unsigned seed)
{
    std::mt19937 rng(seed);
    std::bernoulli_distribution pick(0.1);
    std::vector<size_t> idx{0, img.Nelements() - 1};
    for(size_t i = 1; i + 1 < img.Nelements(); ++i)
        if(pick(rng)) idx.push_back(i);
    img.MaskPixels(idx);
}

// ---- 5×3 kernels (kernel axis 0 has 5 elements) ----

/// All weights 1
kernel<float> denseKernel(ktype op)
{
    return kernel<float>(std::valarray<float>(1.0f, 15), std::vector<size_t>{5, 3}, op);
}

/// Mixed-sign weights with zeros
kernel<float> weightKernel(ktype op)
{
    const std::valarray<float> w = { 0.5f,  -1.0f,  2.0f,  0.0f,  1.0f,
                                     0.25f,  1.5f,  3.0f, -0.5f,  0.0f,
                                     1.0f,   2.0f, -2.0f,  0.75f, 1.0f };
    return kernel<float>(w, std::vector<size_t>{5, 3}, op);
}

/// Sparse diagonal footprint: zero weights everywhere else
kernel<float> sparseKernel(ktype op)
{
    const std::valarray<float> w = { 1.0f, 0.0f, 0.0f, 0.0f, 0.0f,
                                     0.0f, 0.0f, 1.0f, 0.0f, 0.0f,
                                     0.0f, 0.0f, 0.0f, 0.0f, 1.0f };
    return kernel<float>(w, std::vector<size_t>{5, 3}, op);
}

/// Random weights in [-1, 2]
kernel<float> randomKernel(const std::vector<size_t>& sizes, ktype op, unsigned seed)
{
    size_t n = 1;
    for(size_t s : sizes) n *= s;
    std::valarray<float> w(n);
    std::mt19937 rng(seed);
    std::uniform_real_distribution<float> dist(-1.0f, 2.0f);
    for(float& x : w) x = dist(rng);
    return kernel<float>(w, sizes, op);
}

// ---- reference ----

/// Host reference with the GPU semantics: DSTmorph_ops.h per-pixel functions in float
/// (U = float, as morpho.cu), fed with the metadata GPUContext uploads.
template<typename K>
class Reference
{
public:
    Reference(const FITSimg<K>& img, const kernel<float>& k)
        : in_(img.template raw_data<K>()), mask_(img.raw_mask()),
          imgSizes_(shapeOf(img)), kSizes_(k.sizes()), kCenter_(k.sizes().size()),
          kw_(std::begin(k.data()), std::end(k.data())), op_(k.type())
    {
        for(size_t a = 0; a < kSizes_.size(); ++a)
            kCenter_[a] = static_cast<ptrdiff_t>(kSizes_[a] / 2);
    }

    /// Float result at pixel i (dispatch as in morpho.cu)
    float operator()(size_t i) const
    {
        const size_t kDim = kSizes_.size(), kSize = kw_.size(), imgDim = imgSizes_.size();
        switch(op_)
        {
            case ktype::DILATE:
                return ops::pixel_dilation<float, K>(in_, mask_, kw_.data(), kSizes_.data(), kDim, kSize,
                                                     kCenter_.data(), imgSizes_.data(), imgDim, i);
            case ktype::ERODE:
                return ops::pixel_erosion<float, K>(in_, mask_, kw_.data(), kSizes_.data(), kDim, kSize,
                                                    kCenter_.data(), imgSizes_.data(), imgDim, i);
            case ktype::CORRELATE:
            case ktype::nCORRELATE:
                return ops::pixel_correlate<float, K>(in_, mask_, kw_.data(), kSizes_.data(), kDim, kSize,
                                                      kCenter_.data(), imgSizes_.data(), imgDim, i,
                                                      op_ == ktype::nCORRELATE);
            default:
                return ops::pixel_fold<float, K>(in_, mask_, kw_.data(), kSizes_.data(), kDim, kSize,
                                                 kCenter_.data(), imgSizes_.data(), imgDim, i,
                                                 static_cast<ops::fold_op>(op_));
        }
    }

private:
    const K*               in_;
    const bool*            mask_;
    std::vector<size_t>    imgSizes_;
    std::vector<size_t>    kSizes_;
    std::vector<ptrdiff_t> kCenter_;
    std::vector<float>     kw_;
    ktype                  op_;
};

/// float → pixel type, as writePixel() in morpho.comp: 8/16-bit types are clamped to their
/// range, uint32 at 0 only, then the value is truncated toward zero
template<typename K>
K toPixel(float v)
{
    if constexpr (std::is_floating_point_v<K>)
        return v;
    else
    {
        if(std::isnan(v)) return K(0);   // undefined on the GPU; these tests never produce it
        double c = v;
        if constexpr (sizeof(K) < 4)
            c = std::clamp(c, double(std::numeric_limits<K>::lowest()), double(std::numeric_limits<K>::max()));
        else if constexpr (std::is_unsigned_v<K>)
            c = std::max(c, 0.0);
        return static_cast<K>(c);
    }
}

template<typename K>
std::vector<K> referenceRun(const FITSimg<K>& img, const kernel<float>& k)
{
    const Reference<K> ref(img, k);
    std::vector<K> out(img.Nelements());
    for(size_t i = 0; i < out.size(); ++i) out[i] = toPixel<K>(ref(i));
    return out;
}

/// Run the kernels one after the other in one GPUContext (data stays on the device)
template<typename K>
std::vector<K> gpuRun(DST::GPU::Backend& backend, const FITSimg<K>& img, const std::vector<kernel<float>>& chain)
{
    DST::GPU::GPUContext<K> ctx(backend, img);
    for(const auto& k : chain) ctx.run(k);
    FITSimg<K> out(shapeOf(img));
    ctx.download(out);
    const K* p = out.template raw_data<K>();
    return std::vector<K>(p, p + img.Nelements());
}

// ---- comparison ----

/// max|pixel| × sum|w|: magnitude of the sums the float rounding applies to
template<typename K>
double scaleOf(const FITSimg<K>& img, const kernel<float>& k)
{
    double maxPix = 1.0, sumW = 0.0;
    const K* p = img.template raw_data<K>();
    for(size_t i = 0; i < img.Nelements(); ++i)
        if(std::isfinite(double(p[i]))) maxPix = std::max(maxPix, std::fabs(double(p[i])));
    for(float w : k.data()) sumW += std::fabs(w);
    return maxPix * std::max(sumW, 1.0);
}

/// Selections (dilate, erode, min, max, medians) must be exact. Sums may differ by float
/// rounding (1e-5 × scale), plus one unit for integer images, whose conversion truncates.
template<typename K>
double tolerance(ktype op, double scale)
{
    switch(op)
    {
        case ktype::DILATE: case ktype::ERODE: case ktype::MIN: case ktype::MAX:
        case ktype::MEDIAN: case ktype::wMEDIAN:
            return 0.0;
        default:
            return 1e-5 * scale + (std::is_integral_v<K> ? 1.0 : 0.0);
    }
}

/// Pixel-by-pixel comparison: |GPU − reference| <= tol; NaN must face NaN, an infinity the same infinity
template<typename K>
void expectSame(const std::vector<K>& gpu, const std::vector<K>& ref, double tol, const std::string& what)
{
    ASSERT_EQ(gpu.size(), ref.size()) << what;
    size_t nBad = 0, first = 0;
    for(size_t i = 0; i < gpu.size(); ++i)
    {
        const double g = static_cast<double>(gpu[i]), r = static_cast<double>(ref[i]);
        bool ok;
        if(std::isnan(g) || std::isnan(r))      ok = std::isnan(g) && std::isnan(r);
        else if(std::isinf(g) || std::isinf(r)) ok = (g == r);
        else                                    ok = std::fabs(g - r) <= tol;
        if(!ok && nBad++ == 0) first = i;
    }
    EXPECT_EQ(nBad, 0u) << what << ": " << nBad << " of " << gpu.size() << " pixels differ, first at index "
                        << first << " (GPU " << +gpu[first] << ", reference " << +ref[first]
                        << ", tolerance " << tol << ")";
}

/// One kernel on one image: GPU vs reference
template<typename K>
void checkOne(DST::GPU::Backend& backend, const FITSimg<K>& img, const kernel<float>& k, const std::string& label)
{
    const std::vector<K> gpu = gpuRun(backend, img, {k});
    const std::vector<K> ref = referenceRun(img, k);
    expectSame(gpu, ref, tolerance<K>(k.type(), scaleOf(img, k)), label + " " + opName(k.type()));
}

/// Every operation the shader dispatches, with dense, weighted and sparse 5×3 kernels
template<typename K>
void checkAllOperations(DST::GPU::Backend& backend, const FITSimg<K>& img, const std::string& label)
{
    for(ktype op : {ktype::DILATE, ktype::ERODE, ktype::MIN, ktype::MAX, ktype::MEAN,
                    ktype::MEDIAN, ktype::SUM, ktype::RMS, ktype::RMSE})
        checkOne(backend, img, denseKernel(op), label + ", dense 5x3");

    for(ktype op : {ktype::CORRELATE, ktype::nCORRELATE, ktype::MIN, ktype::MAX, ktype::MEAN,
                    ktype::MEDIAN, ktype::SUM})
        checkOne(backend, img, weightKernel(op), label + ", weighted 5x3");

    for(ktype op : {ktype::DILATE, ktype::ERODE, ktype::MEDIAN, ktype::wMEDIAN})
        checkOne(backend, img, sparseKernel(op), label + ", sparse 5x3");
}

} // namespace

// ============================================================
//  Fixtures
// ============================================================
class GPUTest : public ::testing::Test
{
protected:
    void SetUp() override
    {
        ASSERT_TRUE(GPUEnvironment::backend && GPUEnvironment::backend->available()) << unavailableMessage();
    }

    DST::GPU::Backend& gpu() { return *GPUEnvironment::backend; }
};

template<typename K>
class GPUTypedTest : public GPUTest {};

using GPUPixelTypes = ::testing::Types<uint8_t, int8_t, uint16_t, int16_t, uint32_t, int32_t, float>;
TYPED_TEST_SUITE(GPUTypedTest, GPUPixelTypes);

// ============================================================
//  All pixel types, odd non-square image
// ============================================================

// 37×23 = 851 pixels: the last 32-bit word of an 8/16-bit buffer is only partly used
TYPED_TEST(GPUTypedTest, AllOperations_OddSizeImage)
{
    using K = TypeParam;
    const auto [lo, hi] = pixelRange<K>();
    auto img = randomImage<K>({37, 23}, lo, hi, 7);
    checkAllOperations<K>(this->gpu(), *img, "odd size");
}

// Masked pixels are skipped by every operation (the shader used a NaN sentinel before)
TYPED_TEST(GPUTypedTest, AllOperations_MaskedPixels)
{
    using K = TypeParam;
    const auto [lo, hi] = pixelRange<K>();
    auto img = randomImage<K>({37, 23}, lo, hi, 11);
    maskRandomPixels(*img, 12);
    checkAllOperations<K>(this->gpu(), *img, "masked");
}

// Two runs in one GPUContext: the second one writes into the buffer that held the input
// image, so output bytes the zero-fill misses keep input bytes and corrupt the last pixels
TYPED_TEST(GPUTypedTest, ChainedRuns_OddSizeImage)
{
    using K = TypeParam;
    const auto [lo, hi] = pixelRange<K>();
    auto img = randomImage<K>({37, 23}, lo, hi, 13);

    const std::vector<std::vector<kernel<float>>> chains = {
        {denseKernel(ktype::ERODE), denseKernel(ktype::DILATE)},
        {denseKernel(ktype::MEAN),  denseKernel(ktype::MEDIAN)},
    };

    for(const auto& chain : chains)
    {
        const std::vector<K> gpu = gpuRun(this->gpu(), *img, chain);

        // Reference: each kernel on the previous result, same mask (as GPUContext)
        FITSimg<K> cur(*img);
        std::vector<K> ref;
        double tol = 0.0;
        std::string what = "chained";
        for(const auto& k : chain)
        {
            ref = referenceRun(cur, k);
            std::copy(ref.begin(), ref.end(), cur.template raw_data<K>());
            tol  = std::max(tol, tolerance<K>(k.type(), scaleOf(*img, k)));
            what += " " + opName(k.type());
        }
        expectSame(gpu, ref, tol, what);
    }
}

// ============================================================
//  NaN and Inf pixels (float)
// ============================================================

// pixel_fold skips NaN pixels; pixel_correlate lets them propagate. The shaders must do the
// same although Vulkan lets drivers assume no NaN and MoltenVK compiles with fast-math
// (MetalBackend compiles its MSL with the safe math mode).
// Dilation, erosion and wMEDIAN are left out: they have no NaN filter on the CPU either, and
// their result with a NaN depends on the comparison order.
TEST_F(GPUTest, NaNPixels_Float)
{
    auto img = randomImage<float>({37, 23}, -100.0, 1000.0, 17);
    float* p = img->raw_data<float>();
    for(size_t i : {0, 1, 40, 41, 77, 300, 425, 849, 850})
        p[i] = std::numeric_limits<float>::quiet_NaN();

    for(ktype op : {ktype::MIN, ktype::MAX, ktype::MEAN, ktype::MEDIAN, ktype::SUM, ktype::RMS, ktype::RMSE})
    {
        checkOne(gpu(), *img, denseKernel(op),  "NaN pixels, dense 5x3");
        checkOne(gpu(), *img, weightKernel(op), "NaN pixels, weighted 5x3");
    }
    for(ktype op : {ktype::CORRELATE, ktype::nCORRELATE})
        checkOne(gpu(), *img, weightKernel(op), "NaN pixels, weighted 5x3");
}

// 0 × Inf = NaN: pixel_fold skips an Inf pixel that meets a zero weight and keeps it (as ±Inf)
// under a non-zero weight. Selections only: arithmetic on Inf is undefined under the Vulkan
// "no Inf" assumption.
TEST_F(GPUTest, InfPixelsUnderZeroWeight_Float)
{
    auto img = randomImage<float>({37, 23}, -100.0, 1000.0, 19);
    float* p = img->raw_data<float>();
    p[300] =  std::numeric_limits<float>::infinity();
    p[500] = -std::numeric_limits<float>::infinity();

    for(ktype op : {ktype::MIN, ktype::MAX, ktype::MEDIAN})
    {
        checkOne(gpu(), *img, weightKernel(op), "Inf pixels, weighted 5x3");
        checkOne(gpu(), *img, sparseKernel(op), "Inf pixels, sparse 5x3");
    }
}

// ============================================================
//  Generic N-D index decoding (float)
// ============================================================

// A 3-D kernel on a 3-D cube, and a 2-D kernel, which spans the LAST two image axes
TEST_F(GPUTest, Cube3D_GenericIndexing_Float)
{
    auto img = randomImage<float>({13, 11, 5}, -100.0, 1000.0, 23);
    const std::vector<size_t> k3{3, 3, 3};

    for(ktype op : {ktype::DILATE, ktype::ERODE, ktype::MEAN, ktype::MEDIAN})
        checkOne(gpu(), *img, kernel<float>(std::valarray<float>(1.0f, 27), k3, op), "3-D cube, dense 3x3x3");
    for(ktype op : {ktype::CORRELATE, ktype::nCORRELATE})
        checkOne(gpu(), *img, randomKernel(k3, op, 29), "3-D cube, weighted 3x3x3");

    checkOne(gpu(), *img, denseKernel(ktype::ERODE),      "3-D cube, dense 5x3");
    checkOne(gpu(), *img, weightKernel(ktype::CORRELATE), "3-D cube, weighted 5x3");
}

// ============================================================
//  Dispatch size
// ============================================================

// 4097² = 16 785 409 pixels → 65 569 workgroups of 256, above the 65 535 Vulkan guarantees for
// maxComputeWorkGroupCount[0]. Checks the first rows and every pixel past the guaranteed range.
TEST_F(GPUTest, LargeImage_BeyondGuaranteedDispatch)
{
    const size_t W = 4097, H = 4097;
    FITSimg<float> img(std::vector<size_t>{W, H});
    float* p = img.raw_data<float>();
    for(size_t i = 0; i < W * H; ++i)
        p[i] = static_cast<float>((i * 2654435761u) % 1000u);
    ASSERT_GT(img.Nelements(), kGuaranteedDispatchPixels);

    const kernel<float>      k   = denseKernel(ktype::DILATE);
    const std::vector<float> out = gpuRun(gpu(), img, {k});
    const Reference<float>   ref(img, k);

    std::vector<size_t> idx;
    for(size_t i = 0; i < 2 * W; ++i) idx.push_back(i);
    for(size_t i = kGuaranteedDispatchPixels - W; i < img.Nelements(); ++i) idx.push_back(i);

    size_t nBad = 0, first = 0;
    for(size_t i : idx)
        if(out[i] != ref(i) && nBad++ == 0) first = i;
    EXPECT_EQ(nBad, 0u) << nBad << " of " << idx.size() << " checked pixels differ, first at index " << first
                        << " (GPU " << out[first] << ", reference " << ref(first) << ")";
}

// ============================================================
//  2-D images, unusual kernel shapes (2-D fast path of Metal)
// ============================================================

// With a 2-D image and a 2-D kernel, Metal runs DILATE, ERODE, CORRELATE and nCORRELATE in its
// morph2d kernels (the 5×3 tests above go through them too). Even sizes move the kernel centre,
// 1×7 and 7×1 are thin, and 41×3 / 3×29 are larger than the 37×23 image along one axis.
TYPED_TEST(GPUTypedTest, Kernel2D_UnusualShapes)
{
    using K = TypeParam;
    const auto [lo, hi] = pixelRange<K>();
    auto img = randomImage<K>({37, 23}, lo, hi, 37);
    maskRandomPixels(*img, 38);

    const std::vector<std::vector<size_t>> shapes = {{4, 6}, {1, 7}, {7, 1}, {41, 3}, {3, 29}};
    unsigned seed = 41;
    for(const auto& s : shapes)
    {
        const std::string label = "kernel " + std::to_string(s[0]) + "x" + std::to_string(s[1]);
        for(ktype op : {ktype::DILATE, ktype::ERODE, ktype::CORRELATE, ktype::nCORRELATE})
            checkOne<K>(this->gpu(), *img, randomKernel(s, op, seed++), label);
    }
}

// ============================================================
//  MEDIAN / wMEDIAN with more than MAX_KERNEL_SIZE elements
// ============================================================

// The median buffers of pixel_fold hold MAX_KERNEL_SIZE (512) values, on the CPU and on the GPU:
// with a 23×23 kernel (529 elements) both keep the first 512 in-footprint values. The GPU result
// must equal the reference computed with the same per-pixel function.
TEST_F(GPUTest, MedianOver512_SameAsReference_Float)
{
    ASSERT_GT(size_t(23 * 23), size_t(ops::MAX_KERNEL_SIZE));
    auto img = randomImage<float>({37, 23}, -100.0, 1000.0, 31);
    const std::vector<size_t> k23{23, 23};

    for(ktype op : {ktype::MEDIAN, ktype::wMEDIAN})
        checkOne(gpu(), *img, kernel<float>(std::valarray<float>(1.0f, 23 * 23), k23, op), "dense 23x23");
}

// ============================================================
//  Metal only
// ============================================================
#ifdef USE_METAL

class MetalBackendTest : public GPUTest {};

// The embedded MSL (DSTmorph_ops.h + morpho.metal) compiled: SetUp fails with the compiler
// log otherwise. Prints the device and any compiler warning.
TEST_F(MetalBackendTest, CompilesLibrary)
{
    std::cout << "[Metal] device: " << GPUEnvironment::backend->deviceName() << std::endl;
    if(!GPUEnvironment::backend->compileLog().empty())
        std::cout << "[Metal] compiler messages:\n" << GPUEnvironment::backend->compileLog() << std::endl;
    EXPECT_STREQ(gpu().name(), "metal");
}

// allocate / upload / download / free keep the bytes, sizes not a multiple of 4 included
TEST_F(MetalBackendTest, BufferRoundTrip)
{
    for(size_t n : {size_t(1), size_t(3), size_t(1027), size_t(1) << 20})
    {
        std::vector<uint8_t> src(n);
        for(size_t i = 0; i < n; ++i) src[i] = static_cast<uint8_t>(i * 37u + 11u);

        DST::GPU::DeviceBuffer b = gpu().allocate(n);
        EXPECT_EQ(b.bytes, n);
        gpu().upload(b, src.data(), n);
        std::vector<uint8_t> dst(n, 0);
        gpu().download(dst.data(), b, n);
        gpu().free(b);
        EXPECT_EQ(dst, src) << n << " bytes";
    }
}

#endif // USE_METAL

#endif // USE_METAL || USE_VULKAN
