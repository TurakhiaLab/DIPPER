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
 *   J_ij(d) = limit[b]  + sum_m coefficients[b][m] * sum_k w_k exp(eigenvalues[m] * rho_k * d)
 *           = atZero[b] + sum_m coefficients[b][m] * sum_k w_k expm1(eigenvalues[m] * rho_k * d)
 * Rate heterogeneity enters only through the site-rate mixture (w_k, rho_k):
 *   - no +G/+I:  one category, w = 1, rho = 1 (plain GTR);
 *   - +Gn{alpha}: n equiprobable discrete-gamma categories with mean rates
 *     (Yang 1994), the default of RAxML-NG (G4m) and IQ-TREE (G4);
 *   - +I{p}: a fraction p of invariant sites, so w_k = (1-p)/n and the
 *     variable categories are rescaled to rho_k = r_k / (1-p), keeping the mean
 *     rate at 1 and d in expected substitutions per site. Invariant sites add
 *     p * atZero[b] to J, which is folded into limit[b] = p*atZero + (1-p)*pi_i pi_j.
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
    /** Maximum number of site-rate categories (+Gn with n <= GTR_MAX_CATS). */
    constexpr int GTR_MAX_CATS = 16;

    /** Precomputed fixed-model terms shared by host setup and GPU fitting. */
    struct GtrParams {
        double eigenvalues[GTR_NUM_RATES];                // nonstationary eigenvalues (< 0)
        double coefficients[GTR_NUM_BINS][GTR_NUM_RATES]; // sqrt(pi_i pi_j) V_im V_jm
        double stationary[GTR_NUM_BINS];                  // pi_i pi_j
        double atZero[GTR_NUM_BINS];                      // J_ij(0): pi_i on the diagonal, 0 otherwise
        double limit[GTR_NUM_BINS];                       // J_ij(inf): pInv*atZero + (1-pInv)*stationary
        double catWeight[GTR_MAX_CATS];                   // w_k: (1-pInv)/nCat
        double catRate[GTR_MAX_CATS];                     // rho_k: gamma category rate / (1-pInv)
        int nCat;                                         // site-rate categories (1 = no +G)
        double maxRate;                                   // max_m -eigenvalues[m] * max_k rho_k
        // Single-precision copies for the float Newton stage of the fit.
        float eigenvaluesF[GTR_NUM_RATES];
        float coefficientsF[GTR_NUM_BINS][GTR_NUM_RATES];
        float stationaryF[GTR_NUM_BINS];
        float atZeroF[GTR_NUM_BINS];
        float limitF[GTR_NUM_BINS];
        float catWeightF[GTR_MAX_CATS];
        float catRateF[GTR_MAX_CATS];
        float maxRateF;
    };

    /** True if a and b describe the same model. Compares the fields, not the
     *  bytes: GtrParams has padding, whose contents a copy need not keep.
     *  (The float tables are derived from the double ones.) */
    inline bool gtrSameModel(const GtrParams& a, const GtrParams& b) {
        auto same = [](const double* x, const double* y, int n) {
            for (int i = 0; i < n; ++i)
                if (!(x[i] == y[i])) return false;
            return true;
        };
        return a.nCat == b.nCat && a.maxRate == b.maxRate &&
               same(a.eigenvalues, b.eigenvalues, GTR_NUM_RATES) &&
               same(&a.coefficients[0][0], &b.coefficients[0][0], GTR_NUM_BINS * GTR_NUM_RATES) &&
               same(a.stationary, b.stationary, GTR_NUM_BINS) &&
               same(a.atZero, b.atZero, GTR_NUM_BINS) &&
               same(a.limit, b.limit, GTR_NUM_BINS) &&
               same(a.catWeight, b.catWeight, GTR_MAX_CATS) &&
               same(a.catRate, b.catRate, GTR_MAX_CATS);
    }

    /** Model as supplied by the user, after validation and frequency normalization. */
    struct GtrModelSpec {
        double rates[6];  // AC, AG, AT, CG, CT, GT (GT = 1)
        double freqs[4];  // A, C, G, T (normalized)
        int gammaCats = 0;    // 0 = no +G; otherwise number of discrete-gamma categories
        double alpha = 0.0;   // gamma shape (when gammaCats > 0)
        double pInv = 0.0;    // proportion of invariant sites (+I)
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
                while (end < s.size() && s[end] != ',' && s[end] != '/' && s[end] != '}') ++end;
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

        /** Regularized lower incomplete gamma P(a, x) (series for x < a+1,
         *  Lentz continued fraction for Q otherwise). */
        inline double regLowerGamma(double a, double x) {
            if (!(x > 0.0)) return 0.0;
            const double lnPre = a * std::log(x) - x - std::lgamma(a);
            if (x < a + 1.0) {
                double ap = a, del = 1.0 / a, sum = del;
                for (int n = 0; n < 100000; ++n) {
                    ap += 1.0;
                    del *= x / ap;
                    sum += del;
                    if (std::fabs(del) < std::fabs(sum) * 1e-16) break;
                }
                return std::fmin(1.0, sum * std::exp(lnPre));
            }
            const double tiny = 1e-300;
            double b = x + 1.0 - a, c = 1.0 / tiny, d = 1.0 / b, h = d;
            for (int i = 1; i < 100000; ++i) {
                const double an = -i * (i - a);
                b += 2.0;
                d = an * d + b; if (std::fabs(d) < tiny) d = tiny;
                c = b + an / c; if (std::fabs(c) < tiny) c = tiny;
                d = 1.0 / d;
                const double del = d * c;
                h *= del;
                if (std::fabs(del - 1.0) < 1e-16) break;
            }
            return std::fmax(0.0, 1.0 - std::exp(lnPre) * h);
        }

        /** Quantile of Gamma(shape alpha, rate alpha) at probability q, by
         *  bisection in log(x) (robust for very small alpha). */
        inline double gammaQuantile(double alpha, double q) {
            double lo = -800.0, hi = 0.0;
            while (regLowerGamma(alpha, alpha * std::exp(hi)) < q) hi += 1.0;
            for (int it = 0; it < 200 && hi - lo > 1e-14; ++it) {
                const double mid = 0.5 * (lo + hi);
                if (regLowerGamma(alpha, alpha * std::exp(mid)) < q) lo = mid; else hi = mid;
            }
            return std::exp(0.5 * (lo + hi));
        }

        /** Mean rates of n equiprobable categories of Gamma(alpha, alpha)
         *  (Yang 1994): r_k = n * [P(alpha+1, alpha x_k) - P(alpha+1, alpha x_{k-1})]
         *  with x_k the k/n quantile; renormalized so the mean is exactly 1. */
        inline bool discreteGammaMeanRates(double alpha, int n, double* rates, std::string& error) {
            double prev = 0.0, sum = 0.0;
            for (int k = 0; k < n; ++k) {
                const double cum = (k == n - 1) ? 1.0 : regLowerGamma(alpha + 1.0, alpha * gammaQuantile(alpha, double(k + 1) / n));
                rates[k] = n * (cum - prev);
                prev = cum;
                sum += rates[k];
            }
            for (int k = 0; k < n; ++k) {
                rates[k] *= n / sum;
                if (!std::isfinite(rates[k]) || rates[k] < 0.0) {
                    error = "discrete gamma rates are not finite for alpha = " + std::to_string(alpha);
                    return false;
                }
            }
            return true;
        }
    } // namespace gtr_detail

    /**
     * Parse a fixed GTR model string in IQ-TREE or RAxML-NG syntax:
     *   GTR{AC,AG,AT,CG,CT}+F{A,C,G,T}[+G[n][m]{alpha}][+I{p}]
     *   GTR{AC/AG/AT/CG/CT/GT}+FO{A/C/G/T}+G4m{alpha}, name = 1-1000  (RAxML-NG .bestModel)
     * Five exchangeabilities are relative to GT = 1; six are divided by GT.
     * Values may be separated by ',' or '/'. Base frequencies come from +F/+FO
     * (explicit values, normalized after checking they sum to 1 within 0.01)
     * or +FU/+FE (equal). +G uses n (default 4, at most GTR_MAX_CATS)
     * mean-rate discrete-gamma categories; the 'm' suffix (mean) is accepted,
     * other category modes are rejected. +I/+IO takes p in (0,1). Empirical
     * frequencies without values (+FC, bare +F) and other modifiers (+R, +ASC,
     * ...) are rejected. Text after a top-level ',' (RAxML-NG partition name
     * and range) is ignored.
     */
    inline bool parseGtrModel(const std::string& textIn, GtrModelSpec& spec, std::string& error) {
        std::string text = textIn;
        {
            int depth = 0;
            for (size_t i = 0; i < text.size(); ++i) {
                if (text[i] == '{') ++depth;
                else if (text[i] == '}') --depth;
                else if (text[i] == ',' && depth == 0) { text.resize(i); break; }
            }
        }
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
        std::vector<double> rates, freqs, values;
        if (!gtr_detail::parseList(text, pos, "GTR", rates, error)) return false;
        if (rates.size() == 6) {
            for (int i = 0; i < 5; ++i) rates[i] /= rates[5];
            rates.pop_back();
        }
        if (rates.size() != 5) {
            error = "GTR{...} expects 5 exchangeabilities (AC,AG,AT,CG,CT; GT fixed to 1) or 6 (AC,AG,AT,CG,CT,GT), got " +
                    std::to_string(rates.size());
            return false;
        }
        bool haveF = false, haveG = false, haveI = false;
        int gammaCats = 0;
        double alpha = 0.0, pInv = 0.0;
        while (true) {
            gtr_detail::skipSpace(text, pos);
            if (pos >= text.size()) break;
            if (text[pos] != '+') {
                error = "unexpected text in model: '" + text.substr(pos) + "'";
                return false;
            }
            ++pos;
            gtr_detail::skipSpace(text, pos);
            size_t nameEnd = pos;
            while (nameEnd < text.size() && std::isalnum(static_cast<unsigned char>(text[nameEnd]))) ++nameEnd;
            std::string name = text.substr(pos, nameEnd - pos);
            for (char& c : name) c = (char)std::toupper(static_cast<unsigned char>(c));
            pos = nameEnd;
            gtr_detail::skipSpace(text, pos);
            const bool hasValues = pos < text.size() && text[pos] == '{';
            if (name == "F" || name == "FO" || name == "FU" || name == "FE" || name == "FC" || name == "FQ") {
                if (haveF) { error = "base frequencies given twice"; return false; }
                haveF = true;
                if (name == "FU" || name == "FE" || name == "FQ") {
                    if (hasValues) { error = "+" + name + " takes no values"; return false; }
                    freqs.assign(4, 0.25);
                } else if (!hasValues) {
                    error = "+" + name + " without values means empirical frequencies, which must be given explicitly: use +F{A,C,G,T}";
                    return false;
                } else if (name == "FC") {
                    error = "+FC takes no values; use +F{A,C,G,T}";
                    return false;
                } else {
                    if (!gtr_detail::parseList(text, pos, "F", freqs, error)) return false;
                    if (freqs.size() != 4) {
                        error = "F{...} expects 4 base frequencies (A,C,G,T), got " + std::to_string(freqs.size());
                        return false;
                    }
                }
            } else if (!name.empty() && name[0] == 'G') {
                if (haveG) { error = "+G given twice"; return false; }
                haveG = true;
                size_t i = 1;
                int n = 0;
                while (i < name.size() && std::isdigit(static_cast<unsigned char>(name[i]))) {
                    n = n * 10 + (name[i] - '0');
                    if (n > 1000) break;
                    ++i;
                }
                if (i == 1) n = 4;
                if (i < name.size() && name[i] == 'M' && i + 1 == name.size()) ++i;
                if (i != name.size()) {
                    error = "unsupported gamma modifier '+" + text.substr(nameEnd - name.size(), name.size()) +
                            "': use +G{alpha}, +Gn{alpha} or +Gnm{alpha} (mean category rates)";
                    return false;
                }
                if (n < 1 || n > GTR_MAX_CATS) {
                    error = "+G category count must be between 1 and " + std::to_string(GTR_MAX_CATS) + ", got " + std::to_string(n);
                    return false;
                }
                if (!hasValues) { error = "+G requires the shape parameter: +G" + std::to_string(n) + "{alpha}"; return false; }
                if (!gtr_detail::parseList(text, pos, "G", values, error)) return false;
                if (values.size() != 1) { error = "G{...} expects 1 value (alpha)"; return false; }
                if (values[0] < 1e-3 || values[0] > 1e4) {
                    error = "gamma shape alpha must be in [0.001, 10000], got " + std::to_string(values[0]);
                    return false;
                }
                gammaCats = n;
                alpha = values[0];
            } else if (name == "I" || name == "IO") {
                if (haveI) { error = "+I given twice"; return false; }
                haveI = true;
                if (!hasValues) { error = "+I requires the invariant proportion: +I{p}"; return false; }
                if (!gtr_detail::parseList(text, pos, "I", values, error)) return false;
                if (values.size() != 1 || !(values[0] < 1.0)) {
                    error = "I{...} expects 1 proportion strictly between 0 and 1";
                    return false;
                }
                pInv = values[0];
            } else {
                error = "unsupported model modifier '+" + name +
                        "': supported are +F{...}/+FO{...}/+FU, +G[n][m]{alpha} and +I{p}";
                return false;
            }
        }
        if (!haveF) {
            error = "missing base frequencies: append +F{A,C,G,T}";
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
        spec.gammaCats = gammaCats;
        spec.alpha = alpha;
        spec.pInv = pInv;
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
        // Site-rate mixture: categories of the variable sites, scaled so the
        // overall mean rate (invariant sites included) stays 1.
        const double pInv = spec.pInv;
        if (!(pInv >= 0.0 && pInv < 1.0)) {
            error = "proportion of invariant sites must be in [0, 1)";
            return false;
        }
        double gammaRates[GTR_MAX_CATS];
        if (spec.gammaCats > 0) {
            if (spec.gammaCats > GTR_MAX_CATS) { error = "too many gamma categories"; return false; }
            if (!gtr_detail::discreteGammaMeanRates(spec.alpha, spec.gammaCats, gammaRates, error)) return false;
            out.nCat = spec.gammaCats;
        } else {
            gammaRates[0] = 1.0;
            out.nCat = 1;
        }
        double maxCatRate = 0.0;
        for (int k = 0; k < GTR_MAX_CATS; ++k) {
            if (k < out.nCat) {
                out.catWeight[k] = (1.0 - pInv) / out.nCat;
                out.catRate[k] = gammaRates[k] / (1.0 - pInv);
                maxCatRate = std::fmax(maxCatRate, out.catRate[k]);
            } else {
                out.catWeight[k] = 0.0;
                out.catRate[k] = 0.0;
            }
            out.catWeightF[k] = (float)out.catWeight[k];
            out.catRateF[k] = (float)out.catRate[k];
        }
        for (int b = 0; b < GTR_NUM_BINS; ++b) {
            out.limit[b] = (pInv > 0.0) ? pInv * out.atZero[b] + (1.0 - pInv) * out.stationary[b] : out.stationary[b];
            out.limitF[b] = (float)out.limit[b];
        }

        out.maxRate = 0.0;
        for (int m = 0; m < GTR_NUM_RATES; ++m) {
            out.maxRate = std::fmax(out.maxRate, -out.eigenvalues[m]);
            out.eigenvaluesF[m] = (float)out.eigenvalues[m];
        }
        out.maxRate *= maxCatRate;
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
        if (!hasModel) { message = "-d 7 (GTR) requires --gtr-model 'GTR{AC,AG,AT,CG,CT}+F{A,C,G,T}[+G4{alpha}][+I{p}]'."; return false; }
        if (isProtein) { message = "-d 7 (GTR) supports nucleotide sequences only; remove --protein/--protein-reduced/--protein-murphy8."; return false; }
        if (inputFormat != "m") { message = "-d 7 (GTR) requires aligned sequences (-i m)."; return false; }
        GtrModelSpec spec;
        std::string error;
        if (!parseGtrModel(modelText, spec, error) || !buildGtrParams(spec, params, error)) {
            message = "invalid --gtr-model: " + error;
            return false;
        }
        char buf[512];
        int len = std::snprintf(buf, sizeof buf, "GTR model: rates AC=%g AG=%g AT=%g CG=%g CT=%g GT=1, freqs A=%g C=%g G=%g T=%g",
                                spec.rates[0], spec.rates[1], spec.rates[2], spec.rates[3], spec.rates[4],
                                spec.freqs[0], spec.freqs[1], spec.freqs[2], spec.freqs[3]);
        if (spec.gammaCats > 0 && len > 0 && len < (int)sizeof buf) {
            len += std::snprintf(buf + len, sizeof buf - len, ", +G%d alpha=%g (category rates", spec.gammaCats, spec.alpha);
            for (int k = 0; k < params.nCat && len > 0 && len < (int)sizeof buf; ++k)
                len += std::snprintf(buf + len, sizeof buf - len, " %.4g", params.catRate[k] * (1.0 - spec.pInv));
            if (len > 0 && len < (int)sizeof buf) len += std::snprintf(buf + len, sizeof buf - len, ")");
        }
        if (spec.pInv > 0.0 && len > 0 && len < (int)sizeof buf)
            std::snprintf(buf + len, sizeof buf - len, ", +I pinv=%g", spec.pInv);
        message = buf;
        return true;
    }

    /** Launch-time guard (any Param type with distanceType, gtrReady, isProtein). */
    template <class ParamT>
    inline void requireGtrModel(const ParamT& params) {
        if (params.distanceType != DIST_GTR) return;
        if (!params.gtrReady)
            throw std::runtime_error("GTR distance (-d 7) requires a model; supply --gtr-model 'GTR{...}+F{...}[+G4{alpha}][+I{p}]'");
        if (params.isProtein)
            throw std::runtime_error("GTR distance (-d 7) supports nucleotide alignments only");
    }
} // namespace MashPlacement

#endif
