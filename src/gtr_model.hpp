/**
 * gtr_model.hpp
 *
 * Fixed nucleotide GTR model for pairwise maximum-likelihood distances
 * (distance type 7). The host parses the model once, builds the normalized
 * rate matrix, eigendecomposes its symmetrized form in double precision, and
 * stores the per-bin transition coefficients in GtrParams. GtrParams is
 * trivially copyable and is passed by value to the aligned-distance kernels.
 * Host-only C++: shared by the CUDA, HIP and CPU builds, including the CLI
 * validation in configureGtrDistance().
 *
 * Bin order, shared by host coefficients and device counts:
 *   0 AA, 1 CC, 2 GG, 3 TT, 4 AC, 5 AG, 6 AT, 7 CG, 8 CT, 9 GT
 * For bin (i,j), the joint probability of observing the unordered pair after
 * distance d is (up to a constant factor 2 for i != j)
 *   J_ij(d) = stationary[b] + sum_m coefficients[b][m] * exp(eigenvalues[m] * d)
 *           = atZero[b]     + sum_m coefficients[b][m] * expm1(eigenvalues[m] * d)
 */

#ifndef DIPPER_GTR_MODEL_HPP
#define DIPPER_GTR_MODEL_HPP

#include <cctype>
#include <cstdint>
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <vector>

#ifndef DIST_GTR
#define DIST_GTR 7
#endif

namespace MashPlacement
{
    constexpr int GTR_NUM_BINS = 10;
    constexpr int GTR_NUM_RATES = 3;

    /** Precomputed fixed-model terms shared by host setup and GPU fitting. */
    struct GtrParams {
        double eigenvalues[GTR_NUM_RATES];                // nonstationary eigenvalues (< 0)
        double coefficients[GTR_NUM_BINS][GTR_NUM_RATES]; // sqrt(pi_i pi_j) V_im V_jm
        double stationary[GTR_NUM_BINS];                  // pi_i pi_j
        double atZero[GTR_NUM_BINS];                      // J_ij(0): pi_i on the diagonal, 0 otherwise
        double maxRate;                                   // max_m -eigenvalues[m]
        // Single-precision copies for the float Newton stage of the fit.
        float eigenvaluesF[GTR_NUM_RATES];
        float coefficientsF[GTR_NUM_BINS][GTR_NUM_RATES];
        float stationaryF[GTR_NUM_BINS];
        float atZeroF[GTR_NUM_BINS];
        float maxRateF;
    };

    /** Model as supplied by the user, after validation and frequency normalization. */
    struct GtrModelSpec {
        double rates[6];  // AC, AG, AT, CG, CT, GT (GT = 1)
        double freqs[4];  // A, C, G, T (normalized)
    };

    namespace gtr_detail
    {
        inline void binBases(int bin, int& i, int& j) {
            static const int row[GTR_NUM_BINS] = {0, 1, 2, 3, 0, 0, 0, 1, 1, 2};
            static const int col[GTR_NUM_BINS] = {0, 1, 2, 3, 1, 2, 3, 2, 3, 3};
            i = row[bin];
            j = col[bin];
        }

        inline void skipSpace(const std::string& s, size_t& pos) {
            while (pos < s.size() && std::isspace(static_cast<unsigned char>(s[pos]))) ++pos;
        }

        inline bool parseList(const std::string& s, size_t& pos, const char* label,
                              std::vector<double>& values, std::string& error) {
            values.clear();
            skipSpace(s, pos);
            if (pos >= s.size() || s[pos] != '{') {
                error = std::string("expected '{' after ") + label;
                return false;
            }
            ++pos;
            while (true) {
                skipSpace(s, pos);
                size_t end = pos;
                while (end < s.size() && s[end] != ',' && s[end] != '}') ++end;
                if (end >= s.size()) {
                    error = std::string("missing '}' in ") + label + "{...}";
                    return false;
                }
                std::string token = s.substr(pos, end - pos);
                while (!token.empty() && std::isspace(static_cast<unsigned char>(token.back()))) token.pop_back();
                if (token.empty()) {
                    error = std::string("empty value in ") + label + "{...}";
                    return false;
                }
                errno = 0;
                char* parsedEnd = nullptr;
                double value = std::strtod(token.c_str(), &parsedEnd);
                if (parsedEnd != token.c_str() + token.size() || errno == ERANGE) {
                    error = std::string("invalid number '") + token + "' in " + label + "{...}";
                    return false;
                }
                if (!std::isfinite(value) || !(value > 0.0)) {
                    error = std::string("value '") + token + "' in " + label +
                            "{...} must be finite and strictly positive";
                    return false;
                }
                values.push_back(value);
                pos = end + 1;
                if (s[end] == '}') return true;
            }
        }

        /** Cyclic Jacobi eigendecomposition of a symmetric 4x4 matrix: A = V diag(w) V^T. */
        inline void jacobiEigen4(double A[4][4], double w[4], double V[4][4]) {
            for (int i = 0; i < 4; ++i)
                for (int j = 0; j < 4; ++j) V[i][j] = (i == j) ? 1.0 : 0.0;
            for (int sweep = 0; sweep < 100; ++sweep) {
                double off = 0.0;
                for (int p = 0; p < 4; ++p)
                    for (int q = p + 1; q < 4; ++q) off += A[p][q] * A[p][q];
                if (off < 1e-300) break;
                for (int p = 0; p < 4; ++p) {
                    for (int q = p + 1; q < 4; ++q) {
                        if (A[p][q] == 0.0) continue;
                        double theta = (A[q][q] - A[p][p]) / (2.0 * A[p][q]);
                        double t = (theta >= 0.0 ? 1.0 : -1.0) /
                                   (std::fabs(theta) + std::sqrt(theta * theta + 1.0));
                        double c = 1.0 / std::sqrt(t * t + 1.0), s = t * c;
                        for (int k = 0; k < 4; ++k) {
                            double akp = A[k][p], akq = A[k][q];
                            A[k][p] = c * akp - s * akq;
                            A[k][q] = s * akp + c * akq;
                        }
                        for (int k = 0; k < 4; ++k) {
                            double apk = A[p][k], aqk = A[q][k];
                            A[p][k] = c * apk - s * aqk;
                            A[q][k] = s * apk + c * aqk;
                        }
                        for (int k = 0; k < 4; ++k) {
                            double vkp = V[k][p], vkq = V[k][q];
                            V[k][p] = c * vkp - s * vkq;
                            V[k][q] = s * vkp + c * vkq;
                        }
                    }
                }
            }
            for (int i = 0; i < 4; ++i) w[i] = A[i][i];
        }
    } // namespace gtr_detail

    /**
     * Parse 'GTR{AC,AG,AT,CG,CT}+F{A,C,G,T}'. Exchangeabilities are relative to
     * GT = 1. Frequencies are normalized after checking that they sum to 1
     * within 0.01. Any other '+' component (e.g. +G4, +I, +R) is rejected.
     */
    inline bool parseGtrModel(const std::string& text, GtrModelSpec& spec, std::string& error) {
        size_t pos = 0;
        gtr_detail::skipSpace(text, pos);
        if (text.size() - pos < 3 ||
            std::toupper(static_cast<unsigned char>(text[pos])) != 'G' ||
            std::toupper(static_cast<unsigned char>(text[pos + 1])) != 'T' ||
            std::toupper(static_cast<unsigned char>(text[pos + 2])) != 'R') {
            error = "model must start with GTR{...}";
            return false;
        }
        pos += 3;
        std::vector<double> rates, freqs;
        if (!gtr_detail::parseList(text, pos, "GTR", rates, error)) return false;
        if (rates.size() != 5) {
            error = "GTR{...} expects 5 exchangeabilities (AC,AG,AT,CG,CT; GT is fixed to 1), got " +
                    std::to_string(rates.size());
            return false;
        }
        gtr_detail::skipSpace(text, pos);
        if (pos >= text.size()) {
            error = "missing base frequencies: append +F{A,C,G,T}";
            return false;
        }
        if (text[pos] != '+') {
            error = "unexpected text after GTR{...}: '" + text.substr(pos) + "'";
            return false;
        }
        size_t modStart = pos;
        ++pos;
        gtr_detail::skipSpace(text, pos);
        if (pos >= text.size() || text[pos] != 'F' ||
            (pos + 1 < text.size() && !std::isspace(static_cast<unsigned char>(text[pos + 1])) && text[pos + 1] != '{')) {
            size_t end = text.find('+', pos);
            error = "unsupported model modifier '" + text.substr(modStart, end == std::string::npos ? std::string::npos : end - modStart) +
                    "': only GTR{...}+F{...} with a single rate across sites is supported";
            return false;
        }
        ++pos;
        if (!gtr_detail::parseList(text, pos, "F", freqs, error)) return false;
        if (freqs.size() != 4) {
            error = "F{...} expects 4 base frequencies (A,C,G,T), got " + std::to_string(freqs.size());
            return false;
        }
        gtr_detail::skipSpace(text, pos);
        if (pos < text.size()) {
            if (text[pos] == '+') {
                size_t end = text.find('+', pos + 1);
                error = "unsupported model modifier '" + text.substr(pos, end == std::string::npos ? std::string::npos : end - pos) +
                        "': only GTR{...}+F{...} with a single rate across sites is supported";
            } else {
                error = "unexpected text after F{...}: '" + text.substr(pos) + "'";
            }
            return false;
        }
        double sum = freqs[0] + freqs[1] + freqs[2] + freqs[3];
        if (std::fabs(sum - 1.0) > 0.01) {
            error = "base frequencies must sum to 1 (got " + std::to_string(sum) + ")";
            return false;
        }
        for (int i = 0; i < 5; ++i) spec.rates[i] = rates[i];
        spec.rates[5] = 1.0;
        for (int i = 0; i < 4; ++i) spec.freqs[i] = freqs[i] / sum;
        return true;
    }

    /**
     * Build Q (Q_ij = r_ij pi_j, rows sum to zero, -sum_i pi_i Q_ii = 1),
     * eigendecompose S = D^{1/2} Q D^{-1/2}, and fill the per-bin terms.
     */
    inline bool buildGtrParams(const GtrModelSpec& spec, GtrParams& out, std::string& error) {
        const double* pi = spec.freqs;
        // Exchangeability index for each unordered base pair in AC,AG,AT,CG,CT,GT order.
        const int rateIndex[4][4] = {{-1, 0, 1, 2}, {0, -1, 3, 4}, {1, 3, -1, 5}, {2, 4, 5, -1}};
        double Q[4][4];
        for (int i = 0; i < 4; ++i) {
            double row = 0.0;
            for (int j = 0; j < 4; ++j) {
                if (i == j) continue;
                Q[i][j] = spec.rates[rateIndex[i][j]] * pi[j];
                row += Q[i][j];
            }
            Q[i][i] = -row;
        }
        double mu = 0.0;
        for (int i = 0; i < 4; ++i) mu -= pi[i] * Q[i][i];
        if (!(mu > 0.0) || !std::isfinite(mu)) {
            error = "GTR rate matrix has a non-positive expected rate";
            return false;
        }
        double S[4][4];
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) Q[i][j] /= mu;
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
                S[i][j] = (i == j) ? Q[i][i] : spec.rates[rateIndex[i][j]] * std::sqrt(pi[i] * pi[j]) / mu;

        double A[4][4], w[4], V[4][4];
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) A[i][j] = S[i][j];
        gtr_detail::jacobiEigen4(A, w, V);

        // Reconstruction check.
        double maxErr = 0.0;
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) {
                double v = 0.0;
                for (int m = 0; m < 4; ++m) v += V[i][m] * w[m] * V[j][m];
                maxErr = std::fmax(maxErr, std::fabs(v - S[i][j]));
            }
        int stat = 0;
        for (int m = 1; m < 4; ++m) if (w[m] > w[stat]) stat = m;
        if (!(maxErr < 1e-10) || std::fabs(w[stat]) > 1e-10) {
            error = "GTR eigendecomposition failed to converge";
            return false;
        }
        int m3 = 0;
        for (int m = 0; m < 4; ++m) {
            if (m == stat) continue;
            if (!(w[m] < -1e-12)) {
                error = "GTR rate matrix is not irreducible (non-negative nonstationary eigenvalue)";
                return false;
            }
            out.eigenvalues[m3] = w[m];
            for (int b = 0; b < GTR_NUM_BINS; ++b) {
                int i, j;
                gtr_detail::binBases(b, i, j);
                out.coefficients[b][m3] = std::sqrt(pi[i] * pi[j]) * V[i][m] * V[j][m];
            }
            ++m3;
        }
        for (int b = 0; b < GTR_NUM_BINS; ++b) {
            int i, j;
            gtr_detail::binBases(b, i, j);
            out.stationary[b] = pi[i] * pi[j];
            out.atZero[b] = (i == j) ? pi[i] : 0.0;
            double sum = out.stationary[b];
            for (int m = 0; m < GTR_NUM_RATES; ++m) sum += out.coefficients[b][m];
            if (std::fabs(sum - out.atZero[b]) > 1e-10) {
                error = "GTR transition coefficients are inconsistent at d = 0";
                return false;
            }
        }
        out.maxRate = 0.0;
        for (int m = 0; m < GTR_NUM_RATES; ++m) {
            out.maxRate = std::fmax(out.maxRate, -out.eigenvalues[m]);
            out.eigenvaluesF[m] = (float)out.eigenvalues[m];
        }
        out.maxRateF = (float)out.maxRate;
        for (int b = 0; b < GTR_NUM_BINS; ++b) {
            out.stationaryF[b] = (float)out.stationary[b];
            out.atZeroF[b] = (float)out.atZero[b];
            for (int m = 0; m < GTR_NUM_RATES; ++m) out.coefficientsF[b][m] = (float)out.coefficients[b][m];
        }
        return true;
    }
    /**
     * Shared CLI handling for -d 7 / --gtr-model (CUDA, HIP and CPU builds).
     * On success fills params (when distanceType is DIST_GTR) and a one-line
     * model summary in message; on failure returns false with the error.
     */
    inline bool configureGtrDistance(uint64_t distanceType, bool hasModel, const std::string& modelText,
                                     bool isProtein, const std::string& inputFormat,
                                     GtrParams& params, std::string& message) {
        message.clear();
        if (distanceType != DIST_GTR) {
            if (hasModel) { message = "--gtr-model is only valid with -d 7 (GTR)."; return false; }
            return true;
        }
        if (!hasModel) { message = "-d 7 (GTR) requires --gtr-model 'GTR{AC,AG,AT,CG,CT}+F{A,C,G,T}'."; return false; }
        if (isProtein) { message = "-d 7 (GTR) supports nucleotide sequences only; remove --protein/--protein-reduced/--protein-murphy8."; return false; }
        if (inputFormat != "m") { message = "-d 7 (GTR) requires aligned sequences (-i m)."; return false; }
        GtrModelSpec spec;
        std::string error;
        if (!parseGtrModel(modelText, spec, error) || !buildGtrParams(spec, params, error)) {
            message = "invalid --gtr-model: " + error;
            return false;
        }
        char buf[256];
        std::snprintf(buf, sizeof buf, "GTR model: rates AC=%g AG=%g AT=%g CG=%g CT=%g GT=1, freqs A=%g C=%g G=%g T=%g",
                      spec.rates[0], spec.rates[1], spec.rates[2], spec.rates[3], spec.rates[4],
                      spec.freqs[0], spec.freqs[1], spec.freqs[2], spec.freqs[3]);
        message = buf;
        return true;
    }

    /** Launch-time guard (any Param type with distanceType, gtrReady, isProtein). */
    template <class ParamT>
    inline void requireGtrModel(const ParamT& params) {
        if (params.distanceType != DIST_GTR) return;
        if (!params.gtrReady)
            throw std::runtime_error("GTR distance (-d 7) requires a model; supply --gtr-model 'GTR{...}+F{...}'");
        if (params.isProtein)
            throw std::runtime_error("GTR distance (-d 7) supports nucleotide alignments only");
    }
} // namespace MashPlacement

#endif
