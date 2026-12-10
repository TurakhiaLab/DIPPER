/**
 * gtr_distance.hpp
 *
 * Pairwise maximum-likelihood distances under a fixed GTR model (distance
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
 * with safeguarded Newton steps inside a [0, GTR_MAX_DISTANCE] bracket, and
 * falls back to a log-spaced scan, golden-section refinement and a bracketed
 * Newton polish when l is not decreasing at the bound or Newton fails.
 */

#ifndef DIPPER_GTR_DISTANCE_HPP
#define DIPPER_GTR_DISTANCE_HPP

#include <stdint.h>
#include <math.h>
#include "gtr_model.hpp"

#if defined(__CUDACC__) || defined(__HIPCC__)
#define GTR_GPU_COMPILER 1
#define GTR_HD __host__ __device__
#define GTR_FORCE_INLINE __forceinline__
#else
#define GTR_HD
#define GTR_FORCE_INLINE inline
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
    /** Threads per pair in the block-per-pair GTR kernels (power of two).
     *  Small blocks keep many pairs resident per SM/CU, so one block's
     *  single-thread fit overlaps other blocks' counting. */
    constexpr int GTR_PAIR_BLOCK = 128;
    /** Threads per block for the thread-per-pair GTR kernels. */
    constexpr int GTR_THREAD_BLOCK = 256;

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

    struct GtrEval {
        double logLik, d1, d2;
        bool finite;
    };

    /** l(d), l'(d), l''(d) over the nonzero bins of C, sharing the three
     *  exponentials. C may point to shared memory; it is read, not copied. */
    GTR_HD inline GtrEval gtrEvaluate(const GtrParams& g, const int* C, double d) {
        double maxRate = 0.0;
        for (int m = 0; m < GTR_NUM_RATES; ++m) maxRate = fmax(maxRate, -g.eigenvalues[m]);
        // Near zero, J(0) + sum a expm1(lambda d) avoids cancellation in the off-diagonal bins.
        const bool nearZero = d * maxRate < 1.0;
        double x[GTR_NUM_RATES];  // expm1(lambda d) near zero, exp(lambda d) otherwise
        for (int m = 0; m < GTR_NUM_RATES; ++m) x[m] = nearZero ? expm1(g.eigenvalues[m] * d) : exp(g.eigenvalues[m] * d);
        GtrEval r = {0.0, 0.0, 0.0, true};
        for (int b = 0; b < GTR_NUM_BINS; ++b) {
            if (C[b] == 0) continue;
            double J = nearZero ? g.atZero[b] : g.stationary[b];
            double J1 = 0.0, J2 = 0.0;
            for (int m = 0; m < GTR_NUM_RATES; ++m) {
                const double a = g.coefficients[b][m], lam = g.eigenvalues[m];
                const double e = nearZero ? 1.0 + x[m] : x[m];
                J += a * x[m];
                J1 += a * lam * e;
                J2 += a * lam * lam * e;
            }
            if (!(J > 0.0) || !isfinite(J)) {
                r.finite = false;
                r.logLik = -INFINITY;
                return r;
            }
            const double q = J1 / J, c = (double)C[b];
            r.logLik += c * log(J);
            r.d1 += c * q;
            r.d2 += c * (J2 / J - q * q);
        }
        r.finite = isfinite(r.logLik) && isfinite(r.d1) && isfinite(r.d2);
        return r;
    }

    GTR_HD inline double gtrLogLik(const GtrParams& g, const int* C, double d) {
        GtrEval r = gtrEvaluate(g, C, d);
        return (r.finite || r.logLik == -INFINITY) ? r.logLik : -INFINITY;
    }

    /** Safeguarded Newton on l'(d) = 0 inside a bracket with l'(lo) > 0 and
     *  l'(hi) < 0: Newton steps that leave the bracket become bisections.
     *  Returns false on a nonfinite evaluation or the iteration limit. */
    GTR_HD inline bool gtrNewtonBracketed(const GtrParams& g, const int* C, double lo, double hi, double& d) {
        double lastStep = INFINITY;
        for (int it = 0; it < GTR_NEWTON_MAX_ITER; ++it) {
            const GtrEval r = gtrEvaluate(g, C, d);
            if (!r.finite) return false;
            if (r.d1 > 0.0) lo = d; else hi = d;
            double next = (r.d2 < 0.0) ? d - r.d1 / r.d2 : -1.0;
            if (!(next > lo && next < hi)) next = 0.5 * (lo + hi);
            lastStep = fabs(next - d);
            d = next;
            if (lastStep <= 1e-11 * d + 1e-15 || (hi - lo) <= 1e-11 * hi + 1e-15) return true;
        }
        // Rounding in l'(d) can stall the last digits; accept a tiny final step.
        return lastStep <= 1e-8 * d;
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
        double total = 0.0, mismatches = 0.0, sumPi2 = 0.0;
        for (int b = 0; b < GTR_NUM_BINS; ++b) {
            total += C[b];
            if (b >= 4) mismatches += C[b];
            else sumPi2 += g.stationary[b];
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
        const GtrEval upper = gtrEvaluate(g, C, GTR_MAX_DISTANCE);
        if (!upper.finite || upper.d1 >= 0.0) return gtrScanFit(g, C, status);

        // F81-style starting point with the model's base composition.
        const double p = mismatches / total, B = 1.0 - sumPi2;
        double d = (p < 0.95 * B) ? -B * log1p(-p / B) : 1.0;
        d = fmin(fmax(d, GTR_MIN_SCAN_DISTANCE), 0.5 * GTR_MAX_DISTANCE);

        // l'(0+) = +inf with mismatches and l'(GTR_MAX_DISTANCE) < 0 here.
        if (!gtrNewtonBracketed(g, C, 0.0, GTR_MAX_DISTANCE, d)) return gtrScanFit(g, C, status);

        const double l = gtrLogLik(g, C, d);
        if (!(l > -INFINITY)) return gtrScanFit(g, C, status);
        if (upper.logLik > l) {
            if (status) *status = GTR_FIT_SATURATED;
            return GTR_MAX_DISTANCE;
        }
        if (status) *status = GTR_FIT_OK;
        return d;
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
    /** Block-cooperative pair counts; blockDim.x must equal GTR_PAIR_BLOCK.
     *  Every thread of the block must call this. Returns the totals in shared
     *  memory, valid for all threads until the block's next call: the totals
     *  are rewritten only after the next call's first barrier, so thread 0 may
     *  fit from them while other threads start counting the next pair. A
     *  shared-memory tree reduction is used (no warp shuffles), so the code is
     *  identical for 32-wide NVIDIA warps and 32/64-wide AMD wavefronts. */
    __device__ inline const int* gtrCountPairBlock(const uint64_t* rowA, const uint64_t* rowB, int seqLen) {
        __shared__ int gtrPartial[GTR_NUM_BINS][GTR_PAIR_BLOCK];
        __shared__ int gtrTotals[GTR_NUM_BINS];
        const int tx = threadIdx.x;
        int c[GTR_NUM_BINS];
        for (int b = 0; b < GTR_NUM_BINS; ++b) c[b] = 0;
        const int words = (seqLen + 15) / 16;
        for (int w = tx; w < words; w += GTR_PAIR_BLOCK) gtrAccumulateWord(rowA[w], rowB[w], gtrLaneMask(w, seqLen), c);
        for (int b = 0; b < GTR_NUM_BINS; ++b) gtrPartial[b][tx] = c[b];
        __syncthreads();
        for (int stride = GTR_PAIR_BLOCK / 2; stride > 0; stride >>= 1) {
            if (tx < stride)
                for (int b = 0; b < GTR_NUM_BINS; ++b) gtrPartial[b][tx] += gtrPartial[b][tx + stride];
            __syncthreads();
        }
        if (tx == 0)
            for (int b = 0; b < GTR_NUM_BINS; ++b) gtrTotals[b] = gtrPartial[b][0];
        __syncthreads();
        return gtrTotals;
    }

    /** Grid size for the block-per-pair GTR kernels (grid-stride loops). */
    inline unsigned gtrPairGrid(long long pairs) {
        return (unsigned)(pairs < 1 ? 1 : (pairs > 65535 ? 65535 : pairs));
    }

    // Kernel bodies shared verbatim by the CUDA and HIP __global__ wrappers.

    /** MSADistConstruction layout: dist[t] for target rows t < rowId vs row rowId. */
    __device__ inline void gtrRowBlockBody(int rowId, const uint64_t* rows, double* dist, int seqLen, const GtrParams& g) {
        const long long words = (seqLen + 15) / 16;
        for (int t = blockIdx.x; t < rowId; t += gridDim.x) {
            const int* counts = gtrCountPairBlock(rows + t * words, rows + rowId * words, seqLen);
            if (threadIdx.x == 0) dist[t] = gtrFitDistance(g, counts);
        }
    }

    /** MSADistConstructionRange*DC layout: dist[idx] for idx in [st, ed]; target
     *  rows in targetRows, query row rowId in queryRows. */
    __device__ inline void gtrRangeBlockBody(int rowId, const uint64_t* targetRows, const uint64_t* queryRows, double* dist,
                                             int seqLen, int st, int ed, const GtrParams& g) {
        const long long words = (seqLen + 15) / 16;
        for (int k = blockIdx.x; k <= ed - st; k += gridDim.x) {
            const long long idx = k + st;
            const int* counts = gtrCountPairBlock(targetRows + idx * words, queryRows + rowId * words, seqLen);
            if (threadIdx.x == 0) dist[idx] = gtrFitDistance(g, counts);
        }
    }

    /** MSADistConstructionDC layout, one thread per target row idx < rowId. */
    __device__ inline void gtrRowThreadBody(int rowId, const uint64_t* rows, double* dist, int seqLen, const GtrParams& g) {
        const long long idx = threadIdx.x + 1ll * blockDim.x * blockIdx.x;
        if (idx >= rowId) return;
        const long long words = (seqLen + 15) / 16;
        dist[idx] = gtrPairDistance(g, rows + idx * words, rows + rowId * words, seqLen);
    }

    /** MSADistConstructionSpecialIDDC layout, one thread per entry. */
    __device__ inline void gtrSpecialIdThreadBody(int rowId, const uint64_t* backbone, const uint64_t* constRows, double* dist,
                                                  int seqLen, int backboneSize, int numToConstruct,
                                                  const int* d_id, const int* d_leafMap, const GtrParams& g) {
        const long long i = threadIdx.x + 1ll * blockDim.x * blockIdx.x;
        if (i >= numToConstruct) return;
        int slot;
        const uint64_t* target = gtrSpecialIdTarget((int)i, backbone, constRows, seqLen, backboneSize, d_id, d_leafMap, slot);
        if (!target) return;
        const long long words = (seqLen + 15) / 16;
        dist[slot] = gtrPairDistance(g, target, constRows + rowId * words, seqLen);
    }
#endif
} // namespace MashPlacement

#endif
