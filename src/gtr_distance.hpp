/**
 * gtr_distance.hpp
 *
 * Pairwise maximum-likelihood distances under a fixed GTR model, optionally
 * with discrete-gamma rate heterogeneity (+G) and invariant sites (+I) (distance
 * type 7), shared by the CUDA (.cu), HIP (.cu.hip) and CPU (.cpp) builds so
 * all three compute the same counts and run the same fit.
 *
 * Counting reads two rows of the 4-bit packed alignment produced by
 * fourBitCompressor (16 sites per uint64_t; A=0, C=1, G=2, T/U=3, every other
 * symbol >= 4; unused nibbles of the last word are 0). Only columns where both
 * rows hold one of the four unambiguous bases are counted, and nibbles beyond
 * seqLen are masked out explicitly because padding decodes as A.
 *
 * Counts use the bin order documented in gtr_model.hpp. The fit maximizes
 *   l(d) = sum_b C_b log J_b(d)
 * with safeguarded Newton steps inside a [0, GTR_MAX_DISTANCE] bracket: most
 * iterations run in single precision (FP64 throughput is low on many GPUs),
 * followed by a double-precision Newton polish, so the result keeps double
 * accuracy. Decisions near a tie (sign of l' at the bound, interior maximum vs
 * bound) are confirmed in double. A log-spaced scan, golden-section refinement
 * and a bracketed Newton polish (all double) handle pairs where l is not
 * decreasing at the bound or Newton fails.
 *
 * GPU kernels process GTR_PAIR_BLOCK pairs per block: groups of
 * GTR_COUNT_LANES threads count one pair at a time with shuffle reductions,
 * then every thread fits one pair.
 *
 * On the GPU the model lives in __constant__ memory (c_gtrParams, one copy per
 * translation unit): host code calls gtrUploadParams() before launching a GTR
 * kernel, and device code reads every model table from c_gtrParams through
 * gtrTables(), ignoring the GtrParams argument (which host code uses). A
 * by-value kernel parameter would be copied into per-thread local memory as
 * soon as the fit takes its address, and every thread reads the same entry at
 * the same time, which the constant cache serves as one broadcast.
 */

#ifndef DIPPER_GTR_DISTANCE_HPP
#define DIPPER_GTR_DISTANCE_HPP

#include <stdint.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "gtr_model.hpp"

#if defined(__CUDACC__) || defined(__HIPCC__)
#define GTR_GPU_COMPILER 1
#define GTR_HD __host__ __device__
#define GTR_FORCE_INLINE __forceinline__
#if defined(__HIPCC__)
#include <hip/hip_runtime.h>
#endif
#else
#define GTR_HD
#define GTR_FORCE_INLINE inline
#endif
#if defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__)
#define GTR_DEVICE_PASS 1
#endif

namespace MashPlacement
{
    /** Search bound (expected substitutions per site); also returned for
     *  saturated pairs and pairs without comparable sites. */
    constexpr double GTR_MAX_DISTANCE = 10.0;
    /** Smallest distance in the fallback scan grid. */
    constexpr double GTR_MIN_SCAN_DISTANCE = 1e-8;
    constexpr int GTR_NEWTON_MAX_ITER = 100;
    constexpr int GTR_SCAN_POINTS = 48;
    constexpr int GTR_GOLDEN_MAX_ITER = 200;
    /** Threads per block in the GPU GTR kernels; each block fits this many
     *  pairs per batch, one per thread. */
    constexpr int GTR_PAIR_BLOCK = 128;
    /** Pairs per batched row launch (MSADeviceArrays::distConstructionOnGpu):
     *  the row cache holds this many doubles (64 MiB), and a launch of this
     *  size fills any current GPU many times over. */
    constexpr long long GTR_ROW_BATCH_PAIRS = 1ll << 23;
    /** Threads that cooperatively count one pair (power of two, <= 32 so a
     *  group never spans two NVIDIA warps; also divides AMD's 64-wide waves). */
    constexpr int GTR_COUNT_LANES = 16;
    static_assert(GTR_PAIR_BLOCK % GTR_COUNT_LANES == 0, "GTR_COUNT_LANES must divide GTR_PAIR_BLOCK");

    /** Fit outcome, reported through the optional status argument. */
    enum GtrFitStatus {
        GTR_FIT_OK = 0,         // interior maximum found by Newton
        GTR_FIT_NO_SITES = 1,   // no column with two unambiguous bases
        GTR_FIT_IDENTICAL = 2,  // comparable sites, no mismatches: d = 0
        GTR_FIT_SATURATED = 3,  // likelihood maximized at the search bound
        GTR_FIT_SCAN = 4,       // interior maximum found by the scan fallback
        GTR_FIT_FAILED = 5      // no finite likelihood on the search interval
    };

    /** Accumulate the 10 unordered pair counts of one packed word pair.
     *  laneMask selects the valid nibbles (bit 0 of each nibble). */
    GTR_HD GTR_FORCE_INLINE void gtrAccumulateWord(uint64_t x, uint64_t y, uint64_t laneMask, int counts[GTR_NUM_BINS]) {
        const uint64_t ONE = 0x1111111111111111ull;
        const uint64_t xl = x & ONE, xh = (x >> 1) & ONE;
        const uint64_t yl = y & ONE, yh = (y >> 1) & ONE;
        const uint64_t valid = ~(((x >> 2) | (x >> 3) | (y >> 2) | (y >> 3)) & ONE) & laneMask;
        const uint64_t xA = valid & ~xl & ~xh, xC = valid & xl & ~xh, xG = valid & ~xl & xh, xT = valid & xl & xh;
        const uint64_t yA = ~yl & ~yh, yC = yl & ~yh, yG = ~yl & yh, yT = yl & yh;
#if defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__)
#define GTR_POPC(v) __popcll(v)
#else
#define GTR_POPC(v) __builtin_popcountll(v)
#endif
        counts[0] += GTR_POPC(xA & yA);
        counts[1] += GTR_POPC(xC & yC);
        counts[2] += GTR_POPC(xG & yG);
        counts[3] += GTR_POPC(xT & yT);
        counts[4] += GTR_POPC((xA & yC) | (xC & yA));
        counts[5] += GTR_POPC((xA & yG) | (xG & yA));
        counts[6] += GTR_POPC((xA & yT) | (xT & yA));
        counts[7] += GTR_POPC((xC & yG) | (xG & yC));
        counts[8] += GTR_POPC((xC & yT) | (xT & yC));
        counts[9] += GTR_POPC((xG & yT) | (xT & yG));
#undef GTR_POPC
    }

    /** Valid-nibble mask for packed word w of a row with seqLen sites. */
    GTR_HD GTR_FORCE_INLINE uint64_t gtrLaneMask(int w, int seqLen) {
        const uint64_t ONE = 0x1111111111111111ull;
        const int remaining = seqLen - 16 * w;
        return remaining >= 16 ? ONE : (ONE & ((1ull << (4 * remaining)) - 1ull));
    }

    /** Serial pair counts (one thread per pair; also the CPU build). */
    GTR_HD inline void gtrCountPairSerial(const uint64_t* rowA, const uint64_t* rowB, int seqLen, int counts[GTR_NUM_BINS]) {
        for (int b = 0; b < GTR_NUM_BINS; ++b) counts[b] = 0;
        const int words = (seqLen + 15) / 16;
        for (int w = 0; w < words; ++w) gtrAccumulateWord(rowA[w], rowB[w], gtrLaneMask(w, seqLen), counts);
    }

#ifdef GTR_GPU_COMPILER
    /** Device copy of the model (internal linkage: one per translation unit,
     *  filled by that unit's gtrUploadParams). */
    static __constant__ GtrParams c_gtrParams;

    /** Copy the model to this translation unit's c_gtrParams unless it holds
     *  it already. Call before launching a GTR kernel from this unit; the copy
     *  is ordered on the default stream after earlier work. */
    static inline void gtrUploadParams(const GtrParams& g) {
        static GtrParams uploaded;
        static bool valid = false;
        if (valid && gtrSameModel(uploaded, g)) return;
#if defined(__HIPCC__)
        const hipError_t err = hipMemcpyToSymbol(HIP_SYMBOL(c_gtrParams), &g, sizeof g);
        const bool ok = err == hipSuccess;
        const char* msg = ok ? "" : hipGetErrorString(err);
#else
        const cudaError_t err = cudaMemcpyToSymbol(c_gtrParams, &g, sizeof g);
        const bool ok = err == cudaSuccess;
        const char* msg = ok ? "" : cudaGetErrorString(err);
#endif
        if (!ok) {
            fprintf(stderr, "Gpu_ERROR: copying the GTR model to constant memory failed: %s\n", msg);
            exit(1);
        }
        uploaded = g;
        valid = true;
    }
#endif

    GTR_HD GTR_FORCE_INLINE double gtrExp(double x) { return exp(x); }
    GTR_HD GTR_FORCE_INLINE float gtrExp(float x) { return expf(x); }
    GTR_HD GTR_FORCE_INLINE double gtrExpm1(double x) { return expm1(x); }
    GTR_HD GTR_FORCE_INLINE float gtrExpm1(float x) { return expm1f(x); }
    GTR_HD GTR_FORCE_INLINE double gtrLog(double x) { return log(x); }
    GTR_HD GTR_FORCE_INLINE float gtrLog(float x) { return logf(x); }

    /** Model tables in the working precision T. */
    template <typename T>
    struct GtrTables {
        const T* eig;
        const T (*coef)[GTR_NUM_RATES];
        const T* stat;
        const T* limit;
        const T* zero;
        const T* catWeight;
        const T* catRate;
        T maxRate;
        int nCat;
    };
    /** The model's tables: g on the host, c_gtrParams on the device (see the
     *  file comment). Forced inline, so device loads stay in constant space. */
    GTR_HD GTR_FORCE_INLINE GtrTables<double> gtrTables(const GtrParams& gArg, double) {
#ifdef GTR_DEVICE_PASS
        (void)gArg;
        const GtrParams& g = c_gtrParams;
#else
        const GtrParams& g = gArg;
#endif
        return {g.eigenvalues, g.coefficients, g.stationary, g.limit, g.atZero, g.catWeight, g.catRate, g.maxRate, g.nCat};
    }
    GTR_HD GTR_FORCE_INLINE GtrTables<float> gtrTables(const GtrParams& gArg, float) {
#ifdef GTR_DEVICE_PASS
        (void)gArg;
        const GtrParams& g = c_gtrParams;
#else
        const GtrParams& g = gArg;
#endif
        return {g.eigenvaluesF, g.coefficientsF, g.stationaryF, g.limitF, g.atZeroF, g.catWeightF, g.catRateF, g.maxRateF, g.nCat};
    }

    /** Per eigenvalue m, sums over site-rate categories k of w_k f(lambda_m rho_k d)
     *  and its first two d-derivatives, with f = expm1 near zero and exp
     *  otherwise. NCAT > 0 fixes the category count at compile time (fully
     *  unrolled); NCAT = 0 loops over t.nCat. */
    template <typename T, int NCAT>
    GTR_HD GTR_FORCE_INLINE void gtrCategorySums(const GtrTables<T>& t, T d, bool nearZero,
                                                 T x[GTR_NUM_RATES], T x1[GTR_NUM_RATES], T x2[GTR_NUM_RATES]) {
        const int nCat = NCAT > 0 ? NCAT : t.nCat;
        for (int m = 0; m < GTR_NUM_RATES; ++m) {
            T s0 = T(0), s1 = T(0), s2 = T(0);
            for (int k = 0; k < nCat; ++k) {
                const T lr = t.eig[m] * t.catRate[k], w = t.catWeight[k];
                const T v = nearZero ? gtrExpm1(lr * d) : gtrExp(lr * d);
                const T we = w * (nearZero ? T(1) + v : v);
                s0 += w * v;
                s1 += lr * we;
                s2 += lr * lr * we;
            }
            x[m] = s0; x1[m] = s1; x2[m] = s2;
        }
    }

    template <typename T>
    struct GtrEvalT {
        T logLik, d1, d2;
        T scale;  // sum_b C_b |J_b'/J_b|: magnitude of the terms summed into d1
        bool finite;
    };
    typedef GtrEvalT<double> GtrEval;

    /** l(d) (only when WITH_LOG), l'(d), l''(d) over the nonzero bins of C in
     *  precision T, sharing the 3 * nCat exponentials. Each eigenvalue term is
     *  averaged over the site-rate categories (w_k, rho_k) of +G/+I. */
    template <typename T, bool WITH_LOG>
    GTR_HD inline GtrEvalT<T> gtrEvaluateT(const GtrParams& g, const int* C, T d) {
        const GtrTables<T> t = gtrTables(g, T(0));
        // Near zero, J(0) + sum a w expm1(lambda rho d) avoids cancellation in the off-diagonal bins.
        const bool nearZero = d * t.maxRate < T(1);
        T x[GTR_NUM_RATES], x1[GTR_NUM_RATES], x2[GTR_NUM_RATES];
        // Plain GTR and +G4 (the common cases) get fully unrolled bodies; the
        // branch is uniform across a warp since every thread uses one model.
        if (t.nCat == 1) gtrCategorySums<T, 1>(t, d, nearZero, x, x1, x2);
        else if (t.nCat == 4) gtrCategorySums<T, 4>(t, d, nearZero, x, x1, x2);
        else gtrCategorySums<T, 0>(t, d, nearZero, x, x1, x2);
        GtrEvalT<T> r = {T(0), T(0), T(0), T(0), true};
        for (int b = 0; b < GTR_NUM_BINS; ++b) {
            if (C[b] == 0) continue;
            T J = nearZero ? t.zero[b] : t.limit[b];
            T J1 = T(0), J2 = T(0);
            for (int m = 0; m < GTR_NUM_RATES; ++m) {
                const T a = t.coef[b][m];
                J += a * x[m];
                J1 += a * x1[m];
                J2 += a * x2[m];
            }
            if (!(J > T(0)) || !isfinite(J)) {
                r.finite = false;
                r.logLik = -INFINITY;
                return r;
            }
            const T q = J1 / J, c = (T)C[b];
            if (WITH_LOG) r.logLik += c * gtrLog(J);
            r.d1 += c * q;
            r.scale += c * fabs(q);
            r.d2 += c * (J2 / J - q * q);
        }
        r.finite = isfinite(r.logLik) && isfinite(r.d1) && isfinite(r.d2);
        return r;
    }

    /** l(d), l'(d), l''(d) in double. */
    GTR_HD inline GtrEval gtrEvaluate(const GtrParams& g, const int* C, double d) {
        return gtrEvaluateT<double, true>(g, C, d);
    }

    GTR_HD inline double gtrLogLik(const GtrParams& g, const int* C, double d) {
        GtrEval r = gtrEvaluate(g, C, d);
        return (r.finite || r.logLik == -INFINITY) ? r.logLik : -INFINITY;
    }

    /** Safeguarded Newton on l'(d) = 0 inside a bracket with l'(lo) > 0 and
     *  l'(hi) < 0, in precision T: Newton steps that leave the bracket become
     *  bisections. Converged after a Newton step of relative size <= newtonTol
     *  (quadratic convergence leaves an error of order newtonTol^2) or when the
     *  bracket shrinks below bracketTol; at the iteration limit, a final step
     *  <= stallTol is accepted (rounding in l' can stall the last digits).
     *  Returns false on a nonfinite evaluation or no convergence. */
    template <typename T>
    GTR_HD inline bool gtrNewtonT(const GtrParams& g, const int* C, T lo, T hi, T& d,
                                  T newtonTol, T bracketTol, T stallTol, int maxIter) {
        T lastStep = INFINITY;
        for (int it = 0; it < maxIter; ++it) {
            const GtrEvalT<T> r = gtrEvaluateT<T, false>(g, C, d);
            if (!r.finite) return false;
            if (r.d1 == T(0)) return true;
            if (r.d1 > T(0)) lo = d; else hi = d;
            T next = d;
            bool newton = false;
            if (r.d2 < T(0)) {
                next = d - r.d1 / r.d2;
                newton = next > lo && next < hi;
            }
            if (!newton) next = T(0.5) * (lo + hi);
            lastStep = fabs(next - d);
            d = next;
            if (newton && lastStep <= newtonTol * d) return true;
            if (hi - lo <= bracketTol * hi) return true;
        }
        return lastStep <= stallTol * d;
    }

    /** Double-precision bracketed Newton (final polish and scan fallback). */
    GTR_HD inline bool gtrNewtonBracketed(const GtrParams& g, const int* C, double lo, double hi, double& d) {
        return gtrNewtonT<double>(g, C, lo, hi, d, 1e-6, 1e-11, 1e-8, GTR_NEWTON_MAX_ITER);
    }

    GTR_HD inline double gtrScanGridPoint(int k) {
        if (k <= 0) return GTR_MIN_SCAN_DISTANCE * 0.5;
        if (k >= GTR_SCAN_POINTS - 1) return GTR_MAX_DISTANCE;
        const double logMin = log(GTR_MIN_SCAN_DISTANCE), logMax = log(GTR_MAX_DISTANCE);
        return exp(logMin + (logMax - logMin) * k / (GTR_SCAN_POINTS - 1));
    }

    /** Fallback: log-spaced scan over [GTR_MIN_SCAN_DISTANCE, GTR_MAX_DISTANCE],
     *  golden-section refinement around the best grid point, then a bracketed
     *  Newton polish when l' changes sign across that grid interval. Used when
     *  l is not decreasing at the upper bound (saturation or several maxima)
     *  or when the main Newton search fails. */
    GTR_HD inline double gtrScanFit(const GtrParams& g, const int* C, int* status) {
        int best = -1;
        double bestL = -INFINITY;
        for (int k = 1; k < GTR_SCAN_POINTS; ++k) {
            const double l = gtrLogLik(g, C, gtrScanGridPoint(k));
            if (l > bestL) { bestL = l; best = k; }
        }
        {
            const double l0 = gtrLogLik(g, C, GTR_MIN_SCAN_DISTANCE);
            if (l0 > bestL) { bestL = l0; best = 0; }
        }
        if (best < 0) {
            if (status) *status = GTR_FIT_FAILED;
            return GTR_MAX_DISTANCE;
        }
        const double lo = gtrScanGridPoint(best - 1), hi = gtrScanGridPoint(best + 1);
        // Golden section in log(d) on the neighbouring grid interval.
        double a = log(lo), b = log(hi);
        const double invPhi = 0.6180339887498949;
        double x1 = b - invPhi * (b - a), x2 = a + invPhi * (b - a);
        double f1 = gtrLogLik(g, C, exp(x1)), f2 = gtrLogLik(g, C, exp(x2));
        for (int it = 0; it < GTR_GOLDEN_MAX_ITER && (b - a) > 1e-12; ++it) {
            if (f1 >= f2) { b = x2; x2 = x1; f2 = f1; x1 = b - invPhi * (b - a); f1 = gtrLogLik(g, C, exp(x1)); }
            else          { a = x1; x1 = x2; f1 = f2; x2 = a + invPhi * (b - a); f2 = gtrLogLik(g, C, exp(x2)); }
        }
        double d = exp(0.5 * (a + b));
        double l = gtrLogLik(g, C, d);
        if (!(l >= bestL)) { d = best == 0 ? GTR_MIN_SCAN_DISTANCE : gtrScanGridPoint(best); l = bestL; }
        if (d < GTR_MAX_DISTANCE && gtrEvaluate(g, C, lo).d1 > 0.0 && gtrEvaluate(g, C, hi).d1 < 0.0) {
            double polished = d;
            if (gtrNewtonBracketed(g, C, lo, hi, polished)) {
                const double lp = gtrLogLik(g, C, polished);
                if (lp >= l) { d = polished; l = lp; }
            }
        }
        const double lMax = gtrLogLik(g, C, GTR_MAX_DISTANCE);
        if (lMax >= l || d >= GTR_MAX_DISTANCE) {
            if (status) *status = GTR_FIT_SATURATED;
            return GTR_MAX_DISTANCE;
        }
        if (status) *status = GTR_FIT_SCAN;
        return d;
    }

    /** Maximum-likelihood pairwise distance from the 10 unordered bin counts. */
    GTR_HD inline double gtrFitDistance(const GtrParams& g, const int* C, int* status = nullptr) {
        const GtrTables<double> t = gtrTables(g, 0.0);
        double total = 0.0, mismatches = 0.0, sumPi2 = 0.0;
        for (int b = 0; b < GTR_NUM_BINS; ++b) {
            total += C[b];
            if (b >= 4) mismatches += C[b];
            else sumPi2 += t.stat[b];
        }
        if (total == 0.0) {
            if (status) *status = GTR_FIT_NO_SITES;
            return GTR_MAX_DISTANCE;
        }
        if (mismatches == 0.0) {
            if (status) *status = GTR_FIT_IDENTICAL;
            return 0.0;
        }

        // With mismatches, l(d) -> -inf as d -> 0+, so the lower boundary never wins.
        // Sign of l'(GTR_MAX_DISTANCE): trust float only when clearly negative.
        const GtrEvalT<float> upperF = gtrEvaluateT<float, true>(g, C, (float)GTR_MAX_DISTANCE);
        if (!(upperF.finite && upperF.d1 < -1e-3f * upperF.scale)) {
            const GtrEval upper = gtrEvaluate(g, C, GTR_MAX_DISTANCE);
            if (!upper.finite || upper.d1 >= 0.0) return gtrScanFit(g, C, status);
        }

        // F81-style starting point with the model's base composition.
        const double p = mismatches / total, B = 1.0 - sumPi2;
        double d = (p < 0.95 * B) ? -B * log1p(-p / B) : 1.0;
        d = fmin(fmax(d, GTR_MIN_SCAN_DISTANCE), 0.5 * GTR_MAX_DISTANCE);

        // l'(0+) = +inf with mismatches and l'(GTR_MAX_DISTANCE) < 0 here.
        // Float Newton gets close; if it fails, double Newton starts from F81.
        float df = (float)d;
        if (gtrNewtonT<float>(g, C, 0.0f, (float)GTR_MAX_DISTANCE, df, 1e-5f, 1e-6f, 1e-4f, GTR_NEWTON_MAX_ITER)) d = df;
        if (!gtrNewtonBracketed(g, C, 0.0, GTR_MAX_DISTANCE, d)) return gtrScanFit(g, C, status);

        // A maximum at the bound beats the interior one only in rare multimodal
        // cases; float decides when the margin exceeds its rounding error
        // (relative to sum_b C_b |log J_b| = |l|), otherwise compare in double.
        const GtrEvalT<float> atD = gtrEvaluateT<float, true>(g, C, (float)d);
        const bool clearlyInterior = upperF.finite && atD.finite && atD.logLik - upperF.logLik > 1e-4f * fabsf(atD.logLik);
        if (!clearlyInterior) {
            const double l = gtrLogLik(g, C, d);
            if (!(l > -INFINITY)) return gtrScanFit(g, C, status);
            if (gtrLogLik(g, C, GTR_MAX_DISTANCE) > l) {
                if (status) *status = GTR_FIT_SATURATED;
                return GTR_MAX_DISTANCE;
            }
        }
        if (status) *status = GTR_FIT_OK;
        return d;
    }

    /** Batched rows: rows firstRow, firstRow+1, ... are stored back to back,
     *  row r holding its r distances d(row j, row r) for j < r. Offset of local
     *  row t (row firstRow + t) in that layout. */
    GTR_HD GTR_FORCE_INLINE long long gtrRowsOffset(long long t, long long firstRow) {
        return t * firstRow + t * (t - 1) / 2;
    }

    /** Inverse of gtrRowsOffset: the local row t and column j of entry k of the
     *  batched layout (firstRow >= 1). Float estimate of the root of
     *  t^2 + (2 firstRow - 1) t - 2k = 0 in a cancellation-free form, then
     *  exact integer correction, so no FP64 is needed on the GPU. */
    GTR_HD GTR_FORCE_INLINE void gtrRowsLocate(long long k, long long firstRow, long long& t, long long& j) {
        const float f = (float)(2 * firstRow - 1);
        const float est = 2.0f * (float)k / (f + sqrtf(f * f + 8.0f * (float)k));
        t = (long long)est;
        if (t < 0) t = 0;
        while (t > 0 && gtrRowsOffset(t, firstRow) > k) --t;
        while (gtrRowsOffset(t + 1, firstRow) <= k) ++t;
        j = k - gtrRowsOffset(t, firstRow);
    }

    /** Distance between packed rows (serial count + fit). */
    GTR_HD inline double gtrPairDistance(const GtrParams& g, const uint64_t* rowA, const uint64_t* rowB, int seqLen) {
        int counts[GTR_NUM_BINS];
        gtrCountPairSerial(rowA, rowB, seqLen, counts);
        return gtrFitDistance(g, counts);
    }

    /** Pair layout of distSpecialIDConstruction*DC: returns the target row (or
     *  nullptr to skip) and the output slot for entry i. The query row is
     *  rowId in compressedSeqsConst. Mirrors the existing kernels exactly. */
    GTR_HD inline const uint64_t* gtrSpecialIdTarget(int i, const uint64_t* compressedSeqsBackbone, const uint64_t* compressedSeqsConst,
                                                     int seqLen, int backboneSize, const int* d_id, const int* d_leafMap, int& slot) {
        const int mapIdx = d_leafMap[i];
        const int idx = d_id[i];
        slot = idx;
        if (idx == -1) return nullptr;
        const long long words = (seqLen + 15) / 16;
        int idxConst = idx;
        if (idx > backboneSize) idxConst = mapIdx;
        const uint64_t* rows = (idx > backboneSize) ? compressedSeqsConst : compressedSeqsBackbone;
        return rows + idxConst * words;
    }

#ifdef GTR_GPU_COMPILER
    /** Shuffle-down within groups of GTR_COUNT_LANES threads; every thread of
     *  the (converged) warp/wavefront must call it. */
    __device__ GTR_FORCE_INLINE int gtrShflDown(int v, int offset) {
#if defined(__HIP_PLATFORM_AMD__)
        return __shfl_down(v, offset, GTR_COUNT_LANES);
#else
        return __shfl_down_sync(0xffffffffu, v, offset, GTR_COUNT_LANES);
#endif
    }

    /**
     * Batched pair distances; blockDim.x must equal GTR_PAIR_BLOCK. The block
     * takes GTR_PAIR_BLOCK consecutive pair indices k per batch (grid-stride
     * over batches). Groups of GTR_COUNT_LANES threads count the pairs of the
     * batch into shared memory, then thread j fits pair j, so all threads fit
     * in parallel. pairOf(k, rowA, rowB, slot) gives the two packed rows and
     * the output index for pair k, or slot = -1 to skip it.
     */
    template <typename PairFn>
    __device__ inline void gtrBatchBody(long long numPairs, int seqLen, const GtrParams& g, double* dist, const PairFn& pairOf) {
        __shared__ int gtrCounts[GTR_PAIR_BLOCK][GTR_NUM_BINS + 1];  // +1 pad: per-thread rows avoid bank conflicts
        __shared__ long long gtrSlots[GTR_PAIR_BLOCK];
        const int tx = threadIdx.x;
        const int lane = tx % GTR_COUNT_LANES, group = tx / GTR_COUNT_LANES;
        const int words = (seqLen + 15) / 16;
        for (long long base = (long long)blockIdx.x * GTR_PAIR_BLOCK; base < numPairs; base += (long long)gridDim.x * GTR_PAIR_BLOCK) {
            // Loop bounds are uniform across the block, so every shuffle is converged.
            for (int j = group; j < GTR_PAIR_BLOCK; j += GTR_PAIR_BLOCK / GTR_COUNT_LANES) {
                const uint64_t* rowA = nullptr;
                const uint64_t* rowB = nullptr;
                long long slot = -1;
                if (base + j < numPairs) pairOf(base + j, rowA, rowB, slot);
                int c[GTR_NUM_BINS];
                for (int b = 0; b < GTR_NUM_BINS; ++b) c[b] = 0;
                if (slot >= 0)
                    for (int w = lane; w < words; w += GTR_COUNT_LANES) gtrAccumulateWord(rowA[w], rowB[w], gtrLaneMask(w, seqLen), c);
                for (int offset = GTR_COUNT_LANES / 2; offset > 0; offset >>= 1)
                    for (int b = 0; b < GTR_NUM_BINS; ++b) c[b] += gtrShflDown(c[b], offset);
                if (lane == 0) {
                    for (int b = 0; b < GTR_NUM_BINS; ++b) gtrCounts[j][b] = c[b];
                    gtrSlots[j] = slot;
                }
            }
            __syncthreads();
            const long long slot = gtrSlots[tx];
            if (slot >= 0) {
                int C[GTR_NUM_BINS];
                for (int b = 0; b < GTR_NUM_BINS; ++b) C[b] = gtrCounts[tx][b];
                dist[slot] = gtrFitDistance(g, C);
            }
            __syncthreads();
        }
    }

    /** Grid size for gtrBatchBody over numPairs pairs. */
    inline unsigned gtrBatchGrid(long long numPairs) {
        const long long blocks = (numPairs + GTR_PAIR_BLOCK - 1) / GTR_PAIR_BLOCK;
        return (unsigned)(blocks < 1 ? 1 : (blocks > 65535 ? 65535 : blocks));
    }

    // Pair layouts of the existing kernels; the kernel bodies below are shared
    // verbatim by the CUDA and HIP __global__ wrappers.

    /** MSADistConstruction / MSADistConstructionDC: dist[k] = d(row k, row rowId), k < rowId. */
    struct GtrRowPairs {
        const uint64_t* rows;
        long long words;
        int rowId;
        __device__ void operator()(long long k, const uint64_t*& a, const uint64_t*& b, long long& slot) const {
            a = rows + k * words;
            b = rows + rowId * words;
            slot = k;
        }
    };

    /** MSADistConstructionGTRRows: rows firstRow .. firstRow+numRows-1 in one
     *  launch, dist in the gtrRowsOffset layout (dist[k] = d(row j, row firstRow + t)). */
    struct GtrRowsPairs {
        const uint64_t* rows;
        long long words;
        long long firstRow;
        __device__ void operator()(long long k, const uint64_t*& a, const uint64_t*& b, long long& slot) const {
            long long t, j;
            gtrRowsLocate(k, firstRow, t, j);
            a = rows + j * words;
            b = rows + (firstRow + t) * words;
            slot = k;
        }
    };

    /** MSADistConstructionRange*DC: dist[st + k] = d(targetRows[st + k], queryRows[rowId]). */
    struct GtrRangePairs {
        const uint64_t* targetRows;
        const uint64_t* queryRows;
        long long words;
        int rowId, st;
        __device__ void operator()(long long k, const uint64_t*& a, const uint64_t*& b, long long& slot) const {
            slot = k + st;
            a = targetRows + slot * words;
            b = queryRows + rowId * words;
        }
    };

    /** MSADistConstructionSpecialIDDC: entry i per gtrSpecialIdTarget. */
    struct GtrSpecialIdPairs {
        const uint64_t* backbone;
        const uint64_t* constRows;
        const int* d_id;
        const int* d_leafMap;
        long long words;
        int rowId, seqLen, backboneSize;
        __device__ void operator()(long long i, const uint64_t*& a, const uint64_t*& b, long long& slot) const {
            int s;
            a = gtrSpecialIdTarget((int)i, backbone, constRows, seqLen, backboneSize, d_id, d_leafMap, s);
            b = constRows + rowId * words;
            slot = a ? s : -1;
        }
    };

    __device__ inline void gtrRowBody(int rowId, const uint64_t* rows, double* dist, int seqLen, const GtrParams& g) {
        const GtrRowPairs pairs = {rows, (seqLen + 15) / 16, rowId};
        gtrBatchBody(rowId, seqLen, g, dist, pairs);
    }

    /** numRows consecutive rows from firstRow (>= 1) into dist (gtrRowsOffset layout). */
    __device__ inline void gtrRowsBody(int firstRow, int numRows, const uint64_t* rows, double* dist, int seqLen, const GtrParams& g) {
        const GtrRowsPairs pairs = {rows, (seqLen + 15) / 16, firstRow};
        gtrBatchBody(gtrRowsOffset(numRows, firstRow), seqLen, g, dist, pairs);
    }

    __device__ inline void gtrRangeBody(int rowId, const uint64_t* targetRows, const uint64_t* queryRows, double* dist,
                                        int seqLen, int st, int ed, const GtrParams& g) {
        const GtrRangePairs pairs = {targetRows, queryRows, (seqLen + 15) / 16, rowId, st};
        gtrBatchBody((long long)ed - st + 1, seqLen, g, dist, pairs);
    }

    __device__ inline void gtrSpecialIdBody(int rowId, const uint64_t* backbone, const uint64_t* constRows, double* dist,
                                            int seqLen, int backboneSize, int numToConstruct,
                                            const int* d_id, const int* d_leafMap, const GtrParams& g) {
        const GtrSpecialIdPairs pairs = {backbone, constRows, d_id, d_leafMap, (seqLen + 15) / 16, rowId, seqLen, backboneSize};
        gtrBatchBody(numToConstruct, seqLen, g, dist, pairs);
    }
#endif
} // namespace MashPlacement

#endif
