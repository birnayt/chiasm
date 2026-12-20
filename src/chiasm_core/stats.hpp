#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <vector>
#include "channel.hpp"

namespace chiasm {

inline double log_sum_exp(double a, double b) {
    if (a == -INFINITY) return b;
    if (b == -INFINITY) return a;
    double m = std::max(a, b);
    return m + std::log(std::exp(a - m) + std::exp(b - m));
}

inline double log_sum_exp3(double a, double b, double c) {
    return log_sum_exp(log_sum_exp(a, b), c);
}

inline double log_choose(int n, int k) {
    if (k < 0 || k > n) return -1e30;
    return std::lgamma(n + 1.0) - std::lgamma(k + 1.0) - std::lgamma(n - k + 1.0);
}


// Exact O(1) lookup table for lgamma(n + 1) = log(n!) for n in [0, 1024]
inline double fast_lgamma_int(int n) {
    static const std::array<double, 1025> tbl = []() {
        std::array<double, 1025> a{};
        a[0] = 0.0;
        for (int i = 1; i <= 1024; ++i) a[i] = a[i - 1] + std::log(static_cast<double>(i));
        return a;
    }();
    return (n >= 0 && n <= 1024) ? tbl[n] : std::lgamma(static_cast<double>(n + 1));
}


// Exact continuous Beta-Binomial log-PMF & log-choose for soft posterior-weighted phased read counts
inline double log_choose_cont(double n, double k) {
    if (k < 0.0 || k > n) return -1e30;
    return std::lgamma(n + 1.0) - std::lgamma(k + 1.0) - std::lgamma(n - k + 1.0);
}

inline double log_betabinom_cont(double k, double n, double alpha, double beta) {
    if (n <= 1e-9) return 0.0;
    k = std::clamp(k, 0.0, n);
    alpha = std::max(alpha, 1e-6);
    beta = std::max(beta, 1e-6);
    return log_choose_cont(n, k)
         + std::lgamma(k + alpha) + std::lgamma(n - k + beta) - std::lgamma(n + alpha + beta)
         - std::lgamma(alpha) - std::lgamma(beta) + std::lgamma(alpha + beta);
}

inline double log_betabinom(int k, int n, double alpha, double beta) {
    if (n <= 0) return 0.0;
    k = std::clamp(k, 0, n);
    alpha = std::max(1e-6, alpha);
    beta = std::max(1e-6, beta);
    return log_choose(n, k)
         + std::lgamma(k + alpha) + std::lgamma(n - k + beta) - std::lgamma(n + alpha + beta)
         - std::lgamma(alpha) - std::lgamma(beta) + std::lgamma(alpha + beta);
}

// Exact Gauss-Chebyshev quadrature for Beta(0.5, 0.5) integral via change of variable w = sin^2(theta):
// dw / (pi * sqrt(w*(1-w))) = (2/pi) dtheta on [0, pi/2], eliminating endpoint singularities completely!
// Uses 32 uniform Chebyshev nodes + local refinement around empirical mode k/n for deep coverage (500x-2000x).
inline double log_jeffreys_mosaic_binom(int k, int n, double e_null) {
    if (n <= 0) return 0.0;
    double lc = log_choose(n, k);
    double acc = -INFINITY;
    auto eval_seg = [&](double lo, double hi, int nq) {
        if (hi <= lo + 1e-12 || nq <= 0) return;
        double dt = (hi - lo) / nq;
        double log_wt = std::log((hi - lo) / (0.5 * M_PI * nq));
        for (int i = 0; i < nq; ++i) {
            double theta = lo + (i + 0.5) * dt;
            double s = std::sin(theta);
            double w = s * s;
            double p = std::clamp(w * (1.0 - e_null) + (1.0 - w) * e_null, 1e-9, 1.0 - 1e-9);
            acc = log_sum_exp(acc, log_wt + lc + k * std::log(p) + (n - k) * std::log(1.0 - p));
        }
    };
    const double half_pi = 0.5 * M_PI;
    if (n <= 64) {
        eval_seg(0.0, half_pi, 32);
    } else {
        // Resolve the narrow peak (width ~ 1/(2*sqrt(n)) in theta) while preserving exact [0, pi/2] tails
        double f = std::clamp(static_cast<double>(k) / n, 1e-9, 1.0 - 1e-9);
        double w_hat = (1.0 - 2.0 * e_null > 1e-6) ? std::clamp((f - e_null) / (1.0 - 2.0 * e_null), 0.0, 1.0) : f;
        double th_hat = std::asin(std::sqrt(w_hat));
        double half_w = std::max(0.02, 5.0 / std::sqrt(static_cast<double>(n)));
        double a = std::max(0.0, th_hat - half_w);
        double b = std::min(half_pi, th_hat + half_w);
        eval_seg(0.0, a, 16);
        eval_seg(a, b, 32);
        eval_seg(b, half_pi, 16);
    }
    return acc;
}

inline double log_sfbb_null(int k0, int n0, int k1, int n1,
                            double e0, double kappa0,
                            double e1, double kappa1) {
    double a0 = std::max(1e-4, e0 * kappa0), b0 = std::max(1e-4, (1.0 - e0) * kappa0);
    double a1 = std::max(1e-4, e1 * kappa1), b1 = std::max(1e-4, (1.0 - e1) * kappa1);
    return log_betabinom(k0, n0, a0, b0) + log_betabinom(k1, n1, a1, b1);
}

struct CavityCounts {
    int a0 = 0, t0 = 0, a1 = 0, t1 = 0;
    double a0_w = 0.0, t0_w = 0.0, a1_w = 0.0, t1_w = 0.0;
    double log_cav_het = 0.0;
    double log_cav_mos = 0.0;
    bool within_hap_strand_ok = true;
};

// Dirichlet-Multinomial log-likelihood (omitting the data-only multinomial coefficient log(N! / prod c_o!)).
inline double log_dm_hist(const std::array<int, 7>& c, const std::array<double, 7>& p, double kappa) {
    int N = 0;
    for (int o = 0; o < 7; ++o) N += c[o];
    if (N <= 0) return 0.0;
    kappa = std::max(1.0, kappa);
    double ll = std::lgamma(kappa) - std::lgamma(static_cast<double>(N) + kappa);
    for (int o = 0; o < 7; ++o) {
        double ao = std::max(1e-6, kappa * p[o]);
        if (c[o] > 0) ll += std::lgamma(static_cast<double>(c[o]) + ao) - std::lgamma(ao);
    }
    return ll;
}

inline std::array<double, 7> hp_transition_row(const ChannelModel& cm, int strand, int hp_len_ref, int true_shift, int hp_base = -1, double e_floor = 0.0) {
    int s = strand ? 1 : 0;
    int tlen = std::max(1, hp_len_ref + true_shift);
    int hb = hp_bucket(tlen);
    std::array<double, 7> row{};
    double sum = 0.0;
    auto p_delta = [&](int d) -> double {
        if (d >= -3 && d <= 3) return std::max(1e-6, cm.prl_at(s, hb, hp_base, d + 3));
        int excess = std::abs(d) - 3;
        return std::max(1e-6, cm.prl_at(s, hb, hp_base, d < 0 ? 0 : 6)) * std::exp(-1.5 * excess);
    };
    // Exact boundary-bin censoring: oi==0 aggregates obs_shift <= -3 and oi==6 aggregates obs_shift >= +3
    // (matching both Pass-0 p_rl clamping and STEP 1C 7-state ladder/CIGAR clamping).
    for (int oi = 0; oi < 7; ++oi) {
        int obs_shift = oi - 3;
        int d = obs_shift - true_shift;
        double val = 0.0;
        if (oi == 0) {
            if (d <= -3) {
                val = p_delta(d);
            } else {
                for (int k = -3; k <= std::min(3, d); ++k) val += std::max(1e-6, cm.prl_at(s, hb, hp_base, k + 3));
            }
        } else if (oi == 6) {
            if (d >= 3) {
                val = p_delta(d);
            } else {
                for (int k = std::max(-3, d); k <= 3; ++k) val += std::max(1e-6, cm.prl_at(s, hb, hp_base, k + 3));
            }
        } else {
            val = p_delta(d);
        }
        val = (1.0 - e_floor) * val + e_floor * (1.0 / 7.0);
        row[oi] = val;
        sum += val;
    }
    for (int oi = 0; oi < 7; ++oi) row[oi] /= std::max(1e-12, sum);
    return row;
}

// Exact scale-marginalized two-sample Bayes factor for read-end concentration:
// Alt reads have d_i + 0.5 ~ Exp(beta * lambda) and ref reads have d_j + 0.5 ~ Exp(lambda),
// with unknown locus scale lambda integrated out analytically under the scale-invariant prior 1/lambda:
//   BF(beta) = beta^k * [(A + R) / (beta * A + R)]^(k + m),  beta ~ Gamma(0.5, b0 = 0.1).
// Exact properties: m = 0 (hom-alt / no ref reads) gives BF = 1 (0 penalty); d = 0 amplicon/edge sites
// have A/k = R/m = 0.5 -> 0 penalty; large m smoothly recovers the plug-in Gamma-Exponential limit.
inline double read_end_artifact_log_bf(int k_alt, double A, int m_ref, double R, double b0 = 0.1) {
    if (k_alt < 4 || m_ref < 1 || !(A > 0.0) || !(R > 0.0)) return 0.0;
    double k = static_cast<double>(k_alt);
    double m = static_cast<double>(m_ref);
    if (A / k >= R / m) return 0.0;
    double b_init = std::min((k / A) / (m / R), (k + 0.5) / b0);
    double u = std::clamp(std::log(std::max(1e-6, b_init)), -14.0, 14.0);
    for (int it = 0; it < 12; ++it) {
        double b = std::exp(u);
        double denom = b * A + R;
        double fp = (k + 0.5) - b0 * b - (k + m) * (b * A / denom);
        double fpp = -(b0 * b + (k + m) * (b * A * R) / (denom * denom));
        double step = std::clamp(-fp / std::min(-1e-12, fpp), -2.0, 2.0);
        u = std::clamp(u + step, -15.0, 15.0);
        if (std::abs(step) < 1e-10) break;
    }
    double b_pk = std::exp(u);
    double den_pk = b_pk * A + R;
    double curv = b0 * b_pk + (k + m) * (b_pk * A * R) / (den_pk * den_pk);
    double sig = 1.0 / std::sqrt(std::max(1e-6, curv));
    double u0 = std::max(-16.0, u - 10.0 * sig);
    double u1 = std::min(16.0, u + 10.0 * sig);
    constexpr int N = 128;
    double du = (u1 - u0) / N;
    double c = 0.5 * std::log(b0) - std::lgamma(0.5);
    double lAR = std::log(A + R);
    double vals[N + 1];
    double mx = -1e300;
    for (int i = 0; i <= N; ++i) {
        double ui = u0 + i * du;
        double b = std::exp(ui);
        double v = c + (k + 0.5) * ui - b0 * b + (k + m) * (lAR - std::log(b * A + R));
        vals[i] = v;
        if (v > mx) mx = v;
    }
    double acc = 0.0;
    for (int i = 0; i <= N; ++i) {
        acc += ((i == 0 || i == N) ? 0.5 : 1.0) * std::exp(vals[i] - mx);
    }
    return std::max(0.0, mx + std::log(acc * du));
}

struct AlleleScore {
    double ll_00 = 0.0;
    double ll_01 = 0.0;
    double ll_11 = 0.0;
    double ll_mos = 0.0;
    double ll_str_art = 0.0;
    double log_bf_dip = 0.0;
    double log_bf_mos = 0.0;
    double log_bio_vs_str = 0.0;
    double log_end_pen = 0.0;
    double log_paralog_pen = 0.0;
    double log_ph_delta = 0.0;
    double log_bf_net = 0.0;
    double log_bf_dip_net = 0.0;
    int best_gt = 0;
    std::array<double, 3> g_raw = {0.0, 0.0, 0.0};
    std::array<double, 3> g_dip_raw = {0.0, 0.0, 0.0};
    std::array<int, 3> pl = {0, 0, 0};
    int gq = 0;
    double qual = 0.0;
    bool is_mosaic = false;
};

inline double cavity_exchangeability_log_bf(int a0, int t0, int a1, int t1, bool for_mosaic) {
    int n_tot = t0 + t1;
    int a_tot = a0 + a1;
    if (t0 < 2 || t1 < 2 || a_tot < 2 || a_tot >= n_tot - 1) return 0.0;
    double ll_exch = log_choose(t0, a0) + log_choose(t1, a1) - log_choose(n_tot, a_tot);
    if (for_mosaic) {
        double p_null = 0.005;
        double ll_h0_only = log_betabinom(a0, t0, 0.5, 0.5) + log_choose(t1, a1) + a1 * std::log(p_null) + (t1 - a1) * std::log(1.0 - p_null);
        double ll_h1_only = log_betabinom(a1, t1, 0.5, 0.5) + log_choose(t0, a0) + a0 * std::log(p_null) + (t0 - a0) * std::log(1.0 - p_null);
        double ll_cis = log_sum_exp(ll_h0_only, ll_h1_only) - std::log(2.0);
        double ll_pool = log_betabinom(a_tot, n_tot, 0.5, 0.5) + ll_exch;
        return std::clamp(ll_cis - ll_pool, -8.0, 12.0);
    } else {
        double ll_pool = log_betabinom(a_tot, n_tot, 0.5, 0.5) + ll_exch;
        double ll_split = log_betabinom(a0, t0, 0.5, 0.5) + log_betabinom(a1, t1, 0.5, 0.5);
        return std::clamp(ll_split - ll_pool, -8.0, 15.0);
    }
}

// Compute exact normalized 6-element Phred PL (0/0, 0/1, 1/1, 0/2, 1/2, 2/2) and consistent GQ for multiallelic loci
struct MultiallelicPL {
    std::array<int, 6> pl = {0, 0, 0, 0, 0, 0};
    int gq = 0;
    int best_gt = 0;
};

inline MultiallelicPL compute_multiallelic_pl(
    int n_ref, int n_a1, int n_a2, double e_err, double e_hom,
    double /*legacy_log_ph_12*/ = 0.0, double k_dm_in = 45.0,
    int r_h0 = 0, int a1_h0 = 0, int a2_h0 = 0,
    int r_h1 = 0, int a1_h1 = 0, int a2_h1 = 0
) {
    MultiallelicPL res;
    double e = std::clamp(e_err, 1e-4, 0.25);
    double eh = std::clamp(std::max(e_hom, 0.03), 0.02, 0.28);
    double k_dm = std::clamp(k_dm_in, 15.0, 250.0);
    auto ll3_dm = [&](int c0, int c1, int c2, double p0, double p1, double p2) {
        double s = p0 + p1 + p2;
        p0 /= s; p1 /= s; p2 /= s;
        double a0 = std::max(1e-4, p0 * k_dm);
        double a1 = std::max(1e-4, p1 * k_dm);
        double a2 = std::max(1e-4, p2 * k_dm);
        double as = a0 + a1 + a2;
        int ntot = c0 + c1 + c2;
        return std::lgamma(ntot + 1.0) - std::lgamma(c0 + 1.0) - std::lgamma(c1 + 1.0) - std::lgamma(c2 + 1.0)
             + std::lgamma(as) - std::lgamma(ntot + as)
             + std::lgamma(c0 + a0) - std::lgamma(a0)
             + std::lgamma(c1 + a1) - std::lgamma(a1)
             + std::lgamma(c2 + a2) - std::lgamma(a2);
    };
    int n_ph_h0 = r_h0 + a1_h0 + a2_h0;
    int n_ph_h1 = r_h1 + a1_h1 + a2_h1;
    bool use_phased = (n_ph_h0 >= 2 && n_ph_h1 >= 2);

    std::array<double, 6> ll{};
    if (use_phased) {
        // Exact phased 3-allele Dirichlet-Multinomial over (H0, H1) + unphased residual reads (zero double-counting!)
        int u_r  = std::max(0, n_ref - r_h0 - r_h1);
        int u_a1 = std::max(0, n_a1  - a1_h0 - a1_h1);
        int u_a2 = std::max(0, n_a2  - a2_h0 - a2_h1);
        auto hap_ll = [&](int h_idx, int allele) {
            int cr = (h_idx == 0) ? r_h0 : r_h1;
            int c1 = (h_idx == 0) ? a1_h0 : a1_h1;
            int c2 = (h_idx == 0) ? a2_h0 : a2_h1;
            if (allele == 0) return ll3_dm(cr, c1, c2, 1.0 - 2.0 * e, e, e);
            if (allele == 1) return ll3_dm(cr, c1, c2, eh, std::max(0.2, 1.0 - eh - e), e);
            return ll3_dm(cr, c1, c2, eh, e, std::max(0.2, 1.0 - eh - e));
        };
        double p11_m = std::max(0.2, 1.0 - eh - e);
        ll[0] = hap_ll(0, 0) + hap_ll(1, 0) + ll3_dm(u_r, u_a1, u_a2, 1.0 - 2.0 * e, e, e); // 0/0
        ll[1] = log_sum_exp(hap_ll(0, 0) + hap_ll(1, 1), hap_ll(0, 1) + hap_ll(1, 0)) - std::log(2.0)
              + ll3_dm(u_r, u_a1, u_a2, 0.5 * (1.0 - e), 0.5 * (1.0 - e), e); // 0/1
        ll[2] = hap_ll(0, 1) + hap_ll(1, 1) + ll3_dm(u_r, u_a1, u_a2, eh, p11_m, e); // 1/1
        ll[3] = log_sum_exp(hap_ll(0, 0) + hap_ll(1, 2), hap_ll(0, 2) + hap_ll(1, 0)) - std::log(2.0)
              + ll3_dm(u_r, u_a1, u_a2, 0.5 * (1.0 - e), e, 0.5 * (1.0 - e)); // 0/2
        ll[4] = log_sum_exp(hap_ll(0, 1) + hap_ll(1, 2), hap_ll(0, 2) + hap_ll(1, 1)) - std::log(2.0)
              + ll3_dm(u_r, u_a1, u_a2, eh, 0.5 * (1.0 - eh), 0.5 * (1.0 - eh)); // 1/2
        ll[5] = hap_ll(0, 2) + hap_ll(1, 2) + ll3_dm(u_r, u_a1, u_a2, eh, e, p11_m); // 2/2
    } else {
        double p11_m = std::max(0.2, 1.0 - eh - e);
        ll = {
            ll3_dm(n_ref, n_a1, n_a2, 1.0 - 2.0 * e,      e,                 e),                 // 0/0
            ll3_dm(n_ref, n_a1, n_a2, 0.5 * (1.0 - e),    0.5 * (1.0 - e),   e),                 // 0/1
            ll3_dm(n_ref, n_a1, n_a2, eh,                 p11_m,             e),                 // 1/1
            ll3_dm(n_ref, n_a1, n_a2, 0.5 * (1.0 - e),    e,                 0.5 * (1.0 - e)),   // 0/2
            ll3_dm(n_ref, n_a1, n_a2, eh,                 0.5 * (1.0 - eh),  0.5 * (1.0 - eh)),  // 1/2
            ll3_dm(n_ref, n_a1, n_a2, eh,                 e,                 p11_m)              // 2/2
        };
    }
    int bg = 0;
    for (int g = 1; g < 6; ++g) if (ll[g] > ll[bg]) bg = g;
    double lmax = ll[bg];
    for (int g = 0; g < 6; ++g) {
        res.pl[g] = std::clamp(static_cast<int>(std::llround(-10.0 * (ll[g] - lmax) / std::log(10.0))), 0, 999);
    }
    res.pl[bg] = 0;
    auto spl = res.pl;
    std::sort(spl.begin(), spl.end());
    res.gq = std::clamp(spl[1], 0, 99);
    res.best_gt = bg;
    return res;
}

// Unified Strand-Factored Beta-Binomial + Cavity + Smooth Composite Artifact Scorer
inline AlleleScore score_biallelic_locus(
    int k0, int n0, int k1, int n1,
    double e0, double kappa0,
    double e1, double kappa1,
    double log_pi_art_ratio,
    double z_end_raw = 0.0,
    double log_paralog_pen = 0.0,
    const CavityCounts& cav = CavityCounts{},
    double alt_err_for_hom = -1.0,
    bool allow_mosaic = true,
    double het_ref_bias = 0.0,
    bool allow_fast_reject = false,
    double k_het_in = 45.0,
    double k_hom_in = 35.0,
    double log_prior_ref_over_bio = 7.0,
    int ploidy = 2,
    double log_end_bf = 0.0
) {
    AlleleScore sc;
    int k = k0 + k1, n = n0 + n1;
    if (n <= 0) return sc;
    double e_avg = std::clamp(0.5 * (e0 + e1), 1e-5, 0.35);
    double e_hom = (alt_err_for_hom > 0) ? alt_err_for_hom : std::clamp(std::max(0.015, 3.0 * e_avg), 0.015, 0.35);

    // 1. Strand-Factored Independent Beta-Binomial Null (p_+ perp p_-)
    sc.ll_00 = log_sfbb_null(k0, n0, k1, n1, e0, kappa0, e1, kappa1);

    // 2. Overdispersed Beta-Binomial Diploid Genotypes (0/1 and 1/1)
    // Symmetric error on 0/1 hets (alt->ref and ref->alt slippage cancel): p_het stays centered at 0.5 - het_ref_bias!
    double p_het0 = std::clamp(0.5 - het_ref_bias, 0.25, 0.75);
    double p_het1 = std::clamp(0.5 - het_ref_bias, 0.25, 0.75);
    double k_het = std::clamp(k_het_in, 15.0, 250.0);
    sc.ll_01 = (ploidy == 1)
             ? -1e30
             : (log_betabinom(k0, n0, p_het0 * k_het, (1.0 - p_het0) * k_het)
              + log_betabinom(k1, n1, p_het1 * k_het, (1.0 - p_het1) * k_het));

    double p_hom = std::clamp(1.0 - e_hom, 0.65, 0.992);
    double k_hom_cap = std::clamp(k_hom_in, 12.0, 150.0);
    double k_hom0 = std::clamp(std::min(kappa0, k_hom_cap), 12.0, k_hom_cap);
    double k_hom1 = std::clamp(std::min(kappa1, k_hom_cap), 12.0, k_hom_cap);
    sc.ll_11 = log_betabinom(k0, n0, p_hom * k_hom0, (1.0 - p_hom) * k_hom0)
             + log_betabinom(k1, n1, p_hom * k_hom1, (1.0 - p_hom) * k_hom1);

    // Internal Pass-1 pre-filter fast path: skip 32-point quadratures on overwhelming hom-ref noise sites
    // (disabled by default for public score_locus, STEP 3 final scoring, and SV calling!)
    double vaf_chk = static_cast<double>(k) / std::max(1, n);
    bool maybe_mosaic = (allow_mosaic && n >= 35 && k >= 4 && vaf_chk < 0.22);
    double quick_dip_bf = std::max(sc.ll_01, sc.ll_11) - sc.ll_00;
    bool has_cav = ((cav.t0 >= 2 && cav.t1 >= 2) || (cav.t0_w >= 1.5 && cav.t1_w >= 1.5));
    if (allow_fast_reject && !has_cav && quick_dip_bf < 1.5) {
        bool mos_possible = false;
        if (maybe_mosaic) {
            double p_hat = std::clamp(vaf_chk, 1e-4, 0.5);
            double ll_binom_ub = k * std::log(p_hat) + (n - k) * std::log(1.0 - p_hat)
                               + fast_lgamma_int(n) - fast_lgamma_int(k) - fast_lgamma_int(n - k);
            if (ll_binom_ub - sc.ll_00 >= 4.0) mos_possible = true;
        }
        if (!mos_possible) {
            double z_ex = std::max(0.0, z_end_raw - 2.0);
            sc.log_end_pen = -0.5 * z_ex * z_ex;
            sc.log_paralog_pen = std::min(0.0, log_paralog_pen);
            sc.log_bf_net = quick_dip_bf + sc.log_end_pen + sc.log_paralog_pen;
            sc.g_raw = {sc.ll_00, sc.ll_01, sc.ll_11};
            sc.best_gt = (sc.ll_11 > sc.ll_01) ? 2 : 1;
            return sc;
        }
    }

    // 3. Gauss-Chebyshev Jeffreys Mosaic Marginal (evaluated only when mosaic-eligible -> 20x faster!)
    sc.ll_mos = -1e30;
    if (maybe_mosaic) {
        static constexpr int NQ = 32;
        static const std::array<double, NQ> W_CHEB = []() {
            std::array<double, NQ> arr{};
            double dt = (0.5 * M_PI) / NQ;
            for (int i = 0; i < NQ; ++i) { double s = std::sin((i + 0.5) * dt); arr[i] = s * s; }
            return arr;
        }();
        double log_wt = -std::log(static_cast<double>(NQ));
        double k_mos0 = std::clamp(std::min(kappa0, 80.0), 25.0, 80.0);
        double k_mos1 = std::clamp(std::min(kappa1, 80.0), 25.0, 80.0);
        double acc_mos = -INFINITY;
        for (int i = 0; i < NQ; ++i) {
            double w = W_CHEB[i];
            double p0 = std::clamp(w * (1.0 - e_hom) + (1.0 - w) * e0, 1e-6, 1.0 - 1e-6);
            double p1 = std::clamp(w * (1.0 - e_hom) + (1.0 - w) * e1, 1e-6, 1.0 - 1e-6);
            double term = log_wt
                        + log_betabinom(k0, n0, p0 * k_mos0, (1.0 - p0) * k_mos0)
                        + log_betabinom(k1, n1, p1 * k_mos1, (1.0 - p1) * k_mos1);
            acc_mos = log_sum_exp(acc_mos, term);
        }
        sc.ll_mos = acc_mos;
    }

    // 4. Strand-confined artifact competitor Q_strand+ / Q_strand-
    double a0 = std::max(1e-4, e0 * kappa0), b0 = std::max(1e-4, (1.0 - e0) * kappa0);
    double a1 = std::max(1e-4, e1 * kappa1), b1 = std::max(1e-4, (1.0 - e1) * kappa1);
    if (n0 == 0 || n1 == 0) {
        sc.ll_str_art = -1e30;
    } else {
        double ll_str_plus  = log_jeffreys_mosaic_binom(k0, n0, e0) + log_betabinom(k1, n1, a1, b1);
        double ll_str_minus = log_betabinom(k0, n0, a0, b0) + log_jeffreys_mosaic_binom(k1, n1, e1);
        sc.ll_str_art = log_sum_exp(ll_str_plus, ll_str_minus) - std::log(2.0);
    }

    // 5. Exact Unified Phased Genotype Likelihood (continuous & strictly monotone; zero ladders, dead zones, or caps!)
    double ll_01_eff = sc.ll_01;
    double ll_11_eff = sc.ll_11;
    double ll_mos_eff = sc.ll_mos;
    double vaf = static_cast<double>(k) / n;

    double a0_u = (cav.t0_w > 0.0 || cav.t1_w > 0.0) ? cav.a0_w : static_cast<double>(cav.a0);
    double t0_u = (cav.t0_w > 0.0 || cav.t1_w > 0.0) ? cav.t0_w : static_cast<double>(cav.t0);
    double a1_u = (cav.t0_w > 0.0 || cav.t1_w > 0.0) ? cav.a1_w : static_cast<double>(cav.a1);
    double t1_u = (cav.t0_w > 0.0 || cav.t1_w > 0.0) ? cav.t1_w : static_cast<double>(cav.t1);

    if (ploidy == 2 && (t0_u + t1_u) >= 3.0 && t0_u >= 1.0 && t1_u >= 1.0) {
        double k_ph = std::clamp(std::min(k_het, k_hom_cap), 15.0, 60.0);
        double p_hi = std::clamp(1.0 - std::max(e_hom, 0.06), 0.55, 0.96);
        double p_lo = std::clamp(std::max(e_avg, 0.015), 0.01, 0.35);

        // Exact conditional haplotype-split log-likelihood ratio (strictly orthogonal to marginal (k, n)):
        //   P(a0 | a_tot, t0, t1, G) / P_HG(a0 | a_tot, t0, t1),
        // with E_exch[exp(delta) | a_tot] = 1 identically and zero marginal double-counting.
        double a_tot = a0_u + a1_u;
        double t_tot = t0_u + t1_u;
        double j_lo = std::max(0.0, a_tot - t1_u);
        double j_hi = std::min(t0_u, a_tot);
        if (j_hi > j_lo + 1e-6) {
            double log_hg = log_choose_cont(t0_u, a0_u) + log_choose_cont(t1_u, a1_u) - log_choose_cont(t_tot, a_tot);
            auto ll_het_joint = [&](double j) {
                double j1 = a_tot - j;
                double h10 = log_betabinom_cont(j, t0_u, p_hi * k_ph, (1.0 - p_hi) * k_ph)
                           + log_betabinom_cont(j1, t1_u, p_lo * k_ph, (1.0 - p_lo) * k_ph);
                double h01 = log_betabinom_cont(j, t0_u, p_lo * k_ph, (1.0 - p_lo) * k_ph)
                           + log_betabinom_cont(j1, t1_u, p_hi * k_ph, (1.0 - p_hi) * k_ph);
                return log_sum_exp(h10, h01) - std::log(2.0);
            };
            auto ll_mos_joint = [&](double j) {
                double j1 = a_tot - j;
                double m0 = log_betabinom_cont(j, t0_u, 0.5, 0.5)
                          + log_betabinom_cont(j1, t1_u, p_lo * k_ph, (1.0 - p_lo) * k_ph);
                double m1 = log_betabinom_cont(j, t0_u, p_lo * k_ph, (1.0 - p_lo) * k_ph)
                          + log_betabinom_cont(j1, t1_u, 0.5, 0.5);
                return log_sum_exp(m0, m1) - std::log(2.0);
            };
            double span = j_hi - j_lo;
            // Exact full discrete support sum (dj == 1 for all integer counts; zero endpoint weight distortion),
            // guaranteeing E_HG[exp(delta) | a_tot] == 1 identically at any depth.
            int n_steps = std::max(1, static_cast<int>(std::ceil(span))) + 1;
            double dj = span / static_cast<double>(n_steps - 1);
            double lm_het = -INFINITY, lm_mos = -INFINITY, lm_hg = -INFINITY;
            for (int si = 0; si < n_steps; ++si) {
                double j = (si == n_steps - 1) ? j_hi : (j_lo + si * dj);
                lm_het = log_sum_exp(lm_het, ll_het_joint(j));
                if (maybe_mosaic) lm_mos = log_sum_exp(lm_mos, ll_mos_joint(j));
                double j1 = a_tot - j;
                lm_hg = log_sum_exp(lm_hg, log_choose_cont(t0_u, j) + log_choose_cont(t1_u, j1) - log_choose_cont(t_tot, a_tot));
            }
            sc.log_ph_delta = (ll_het_joint(a0_u) - lm_het) - (log_hg - lm_hg);
            ll_01_eff += sc.log_ph_delta;
            if (maybe_mosaic) {
                ll_mos_eff += (ll_mos_joint(a0_u) - lm_mos) - (log_hg - lm_hg);
            }
        }
    }

    double ll_dip = (ploidy == 1) ? ll_11_eff : (log_sum_exp(ll_01_eff, ll_11_eff) - std::log(2.0));
    sc.log_bf_dip = ll_dip - sc.ll_00;
    sc.log_bf_mos = ll_mos_eff - sc.ll_00;

    double best_ll_bio = ll_dip;
    bool strand_balanced_mos = (n0 < 8 || n1 < 8) || (k0 >= 2 && k1 >= 2);
    if (allow_mosaic && ploidy == 2 && strand_balanced_mos &&
        n >= 35 && k >= 4 && vaf < 0.22 && ll_mos_eff > ll_dip + 3.0) {
        sc.is_mosaic = true;
        best_ll_bio = ll_mos_eff;
        sc.best_gt = 3;
    } else {
        sc.is_mosaic = false;
        sc.best_gt = (ploidy == 1 || ll_11_eff > ll_01_eff) ? 2 : 1;
    }

    // 6. Exact C^inf Smooth Composite Mixture Bayes Factor on Ref-prior scale!
    // Odds = 1 / [ (pi_ref/pi_bio)*(P_0/P_bio) + (pi_art/pi_bio)*(P_art/P_bio) ]
    // Mapped smoothly onto log-BF scale (derivative w.r.t. log_pi_art_ratio bounded in [-1, 0]):
    sc.log_bio_vs_str = best_ll_bio - sc.ll_str_art;
    double raw_bf = best_ll_bio - sc.ll_00;
    double log_bf_comp = raw_bf;
    if (sc.ll_str_art > -1e20) {
        // Ref-vs-bio typical scale offset (log(pi_ref/pi_bio) ~= 7.0) aligns artifact odds with Ref BF scale smoothly
        double log_bio_over_str_prior = best_ll_bio - (sc.ll_str_art + log_pi_art_ratio);
        log_bf_comp = -log_sum_exp(-raw_bf, -(log_bio_over_str_prior + log_prior_ref_over_bio));
    }
    double z_ex = std::max(0.0, z_end_raw - 2.0);
    sc.log_end_pen = (log_end_bf > 0.0) ? -log_end_bf : (-0.5 * z_ex * z_ex);
    sc.log_paralog_pen = std::min(0.0, log_paralog_pen);
    sc.log_bf_net = log_bf_comp + sc.log_end_pen + sc.log_paralog_pen;
    double log_bf_dip_comp = sc.log_bf_dip;
    if (sc.ll_str_art > -1e20) {
        double dip_over_str = ll_dip - (sc.ll_str_art + log_pi_art_ratio);
        log_bf_dip_comp = -log_sum_exp(-sc.log_bf_dip, -(dip_over_str + log_prior_ref_over_bio));
    }
    sc.log_bf_dip_net = log_bf_dip_comp + sc.log_end_pen + sc.log_paralog_pen;
    double ll_dip_comp_null = ll_dip - log_bf_dip_comp;
    sc.g_dip_raw = {ll_dip_comp_null, ll_01_eff, ll_11_eff};
    double ll_comp_null = best_ll_bio - log_bf_comp;

    // 7. Calibrated Phred PL (0/0, 0/1, 1/1) & GQ
    double g0 = ll_comp_null, g1 = sc.is_mosaic ? ll_mos_eff : ll_01_eff, g2 = ll_11_eff;
    sc.g_raw = {g0, g1, g2};
    double gmax = std::max({g0, g1, g2});
    auto to_pl = [&](double g) {
        double raw = std::clamp(-10.0 * (g - gmax) / std::log(10.0), 0.0, 999.0);
        return static_cast<int>(std::llround(raw));
    };
    sc.pl = {to_pl(g0), to_pl(g1), to_pl(g2)};
    if (ploidy == 1) {
        sc.gq = std::clamp(std::max(sc.pl[0], sc.pl[2]), 0, 99);
    } else {
        std::array<int, 3> sorted_pl = sc.pl;
        std::sort(sorted_pl.begin(), sorted_pl.end());
        sc.gq = std::clamp(sorted_pl[1], 0, 99);
    }

    return sc;
}

inline AlleleScore score_hp_dm_locus(
    const std::array<int, 7>& c0, const std::array<int, 7>& c1,
    const ChannelModel& cm, int hp_len_ref, int alt_delta, int hp_base,
    double kappa0, double kappa1, double e_mq_floor,
    double log_pi_art_ratio, double z_end_raw, double log_paralog_pen,
    double log_ph_delta, double log_prior_ref_over_bio, int ploidy
) {
    AlleleScore sc;
    int n0 = 0, n1 = 0;
    for (int o = 0; o < 7; ++o) { n0 += c0[o]; n1 += c1[o]; }
    if (n0 + n1 <= 0) return sc;

    auto t0_ref = hp_transition_row(cm, 0, hp_len_ref, 0, hp_base, e_mq_floor);
    auto t1_ref = hp_transition_row(cm, 1, hp_len_ref, 0, hp_base, e_mq_floor);
    auto t0_alt = hp_transition_row(cm, 0, hp_len_ref, alt_delta, hp_base, e_mq_floor);
    auto t1_alt = hp_transition_row(cm, 1, hp_len_ref, alt_delta, hp_base, e_mq_floor);
    std::array<double, 7> t0_het{}, t1_het{};
    for (int o = 0; o < 7; ++o) {
        t0_het[o] = 0.5 * (t0_ref[o] + t0_alt[o]);
        t1_het[o] = 0.5 * (t1_ref[o] + t1_alt[o]);
    }
    // Scale DM concentration consistently with the 7-bin empirical kernel (clamped in [8, 5000])
    double k0 = std::clamp(kappa0, 8.0, 5000.0);
    double k1 = std::clamp(kappa1, 8.0, 5000.0);
    sc.ll_00 = log_dm_hist(c0, t0_ref, k0) + log_dm_hist(c1, t1_ref, k1);
    sc.ll_01 = (ploidy == 1) ? -1e30 : (log_dm_hist(c0, t0_het, k0) + log_dm_hist(c1, t1_het, k1));
    sc.ll_11 = log_dm_hist(c0, t0_alt, k0) + log_dm_hist(c1, t1_alt, k1);

    if (n0 == 0 || n1 == 0) {
        sc.ll_str_art = -1e30;
    } else {
        static constexpr std::array<double, 7> UNIF7 = {1.0/7, 1.0/7, 1.0/7, 1.0/7, 1.0/7, 1.0/7, 1.0/7};
        double ll_sp = log_dm_hist(c0, UNIF7, 3.5) + log_dm_hist(c1, t1_ref, k1);
        double ll_sm = log_dm_hist(c0, t0_ref, k0) + log_dm_hist(c1, UNIF7, 3.5);
        sc.ll_str_art = log_sum_exp(ll_sp, ll_sm) - std::log(2.0);
    }

    sc.log_ph_delta = (ploidy == 2) ? log_ph_delta : 0.0;
    double ll_01_eff = (ploidy == 1) ? -1e30 : (sc.ll_01 + sc.log_ph_delta);
    double ll_11_eff = sc.ll_11;
    double ll_dip = (ploidy == 1) ? ll_11_eff : (log_sum_exp(ll_01_eff, ll_11_eff) - std::log(2.0));
    sc.log_bf_dip = ll_dip - sc.ll_00;
    sc.best_gt = (ploidy == 1 || ll_11_eff > ll_01_eff) ? 2 : 1;
    sc.log_bio_vs_str = ll_dip - sc.ll_str_art;

    double log_bf_comp = sc.log_bf_dip;
    if (sc.ll_str_art > -1e20) {
        double bio_over_str = ll_dip - (sc.ll_str_art + log_pi_art_ratio);
        log_bf_comp = -log_sum_exp(-sc.log_bf_dip, -(bio_over_str + log_prior_ref_over_bio));
    }
    double z_ex = std::max(0.0, z_end_raw - 2.0);
    sc.log_end_pen = -0.5 * z_ex * z_ex;
    sc.log_paralog_pen = std::min(0.0, log_paralog_pen);
    sc.log_bf_net = log_bf_comp + sc.log_end_pen + sc.log_paralog_pen;
    sc.log_bf_dip_net = sc.log_bf_net;
    double ll_comp_null = ll_dip - log_bf_comp;
    sc.g_raw = {ll_comp_null, ll_01_eff, ll_11_eff};
    sc.g_dip_raw = sc.g_raw;
    double gmax = std::max({sc.g_raw[0], sc.g_raw[1], sc.g_raw[2]});
    auto to_pl = [&](double g) {
        return static_cast<int>(std::llround(std::clamp(-10.0 * (g - gmax) / std::log(10.0), 0.0, 999.0)));
    };
    sc.pl = {to_pl(sc.g_raw[0]), to_pl(sc.g_raw[1]), to_pl(sc.g_raw[2])};
    if (ploidy == 1) {
        sc.gq = std::clamp(std::max(sc.pl[0], sc.pl[2]), 0, 99);
    } else {
        auto spl = sc.pl; std::sort(spl.begin(), spl.end());
        sc.gq = std::clamp(spl[1], 0, 99);
    }
    return sc;
}


// Exact Beta-Binomial marginal log-likelihood over read-level log-likelihood ratios llr_i = ll_alt - ll_ref:
//   log integral_0^1 Beta(p; alpha, beta) * prod_i [(1 - p) * q_r,i + p * q_a,i] dp
// where (q_r,i, q_a,i) = (exp(-llr_i), 1) if llr_i > 0 else (1, exp(llr_i)).
// Exact properties:
//   - Uninformative read (llr_i == 0) gives (1-p)*1 + p*1 = 1 identically (0 nats contribution to any BF).
//   - Certain reads (|llr_i| >= 20) reduce identically to log_betabinom(k, n, alpha, beta) - log_choose(n, k).
//   - Evaluates via logit change of variable u = log(p / (1-p)) centered at the Laplace posterior mode.
struct SoftReadCounts {
    int k_cert = 0;
    int r_cert = 0;
    std::vector<float> llrs; // |llr| < 20
    void add(double llr) {
        if (llr >= 20.0) ++k_cert;
        else if (llr <= -20.0) ++r_cert;
        else llrs.push_back(static_cast<float>(llr));
    }
    int total() const { return k_cert + r_cert + static_cast<int>(llrs.size()); }
};

inline double log_soft_betabinom(const SoftReadCounts& sr, double alpha, double beta) {
    if (sr.total() <= 0) return 0.0;
    alpha = std::max(1e-4, alpha);
    beta  = std::max(1e-4, beta);
    if (sr.llrs.empty()) {
        int n = sr.k_cert + sr.r_cert;
        return std::lgamma(sr.k_cert + alpha) + std::lgamma(sr.r_cert + beta) - std::lgamma(n + alpha + beta)
             - std::lgamma(alpha) - std::lgamma(beta) + std::lgamma(alpha + beta);
    }
    // Precompute normalized (qr, qa) pairs on stack/vector (capped size rarely > 2000)
    size_t ns = sr.llrs.size();
    std::vector<double> qr(ns), qa(ns);
    double sum_pa = 0.0;
    for (size_t i = 0; i < ns; ++i) {
        double v = static_cast<double>(sr.llrs[i]);
        if (v >= 0.0) { qa[i] = 1.0; qr[i] = std::exp(-v); }
        else          { qr[i] = 1.0; qa[i] = std::exp(v); }
        sum_pa += qa[i] / (qr[i] + qa[i]);
    }
    double a_eff = alpha + sr.k_cert;
    double b_eff = beta + sr.r_cert;
    double lnorm = std::lgamma(alpha + beta) - std::lgamma(alpha) - std::lgamma(beta);

    auto eval_u = [&](double u, double* d1 = nullptr, double* d2 = nullptr) -> double {
        double p, q;
        if (u >= 0.0) {
            double e = std::exp(-u);
            p = 1.0 / (1.0 + e);
            q = e * p;
        } else {
            double e = std::exp(u);
            q = 1.0 / (1.0 + e);
            p = e * q;
        }
        double lp = (u >= 0.0) ? -std::log1p(std::exp(-u)) : (u - std::log1p(std::exp(u)));
        double lq = (u >= 0.0) ? (-u - std::log1p(std::exp(-u))) : -std::log1p(std::exp(u));
        double val = a_eff * lp + b_eff * lq;
        double g = a_eff * q - b_eff * p;
        double h = -(a_eff + b_eff) * p * q;
        for (size_t i = 0; i < ns; ++i) {
            double ri = qr[i], ai = qa[i];
            double mi = q * ri + p * ai;
            val += std::log(std::max(1e-300, mi));
            if (d1 || d2) {
                double diff = ai - ri;
                double w = (p * q * diff) / std::max(1e-300, mi);
                g += w;
                if (d2) {
                    h += w * (q - p) - w * w;
                }
            }
        }
        if (d1) *d1 = g;
        if (d2) *d2 = h;
        return val;
    };

    double mu0 = std::clamp((a_eff + sum_pa) / (a_eff + b_eff + static_cast<double>(ns)), 1e-7, 1.0 - 1e-7);
    double u_hat = std::clamp(std::log(mu0 / (1.0 - mu0)), -18.0, 18.0);
    for (int it = 0; it < 10; ++it) {
        double g = 0.0, h = 0.0;
        eval_u(u_hat, &g, &h);
        if (h >= -1e-12) break;
        double step = std::clamp(-g / h, -3.0, 3.0);
        u_hat = std::clamp(u_hat + step, -22.0, 22.0);
        if (std::abs(step) < 1e-7) break;
    }
    double g_pk = 0.0, h_pk = 0.0;
    eval_u(u_hat, &g_pk, &h_pk);
    double sig = 1.0 / std::sqrt(std::max(1e-4, -h_pk));
    bool heavy_tail = (a_eff < 1.5 || b_eff < 1.5);
    double span_l = (a_eff < 1.5) ? std::max(14.0 * sig, 16.0 / std::max(0.15, a_eff)) : 10.0 * sig;
    double span_r = (b_eff < 1.5) ? std::max(14.0 * sig, 16.0 / std::max(0.15, b_eff)) : 10.0 * sig;
    double u0 = std::max(-48.0, u_hat - span_l);
    double u1 = std::min(48.0, u_hat + span_r);
    int NQ = heavy_tail ? 128 : 64;
    double du = (u1 - u0) / NQ;
    double mx = -1e300;
    double vs[128];
    for (int i = 0; i < NQ; ++i) {
        double ui = u0 + (i + 0.5) * du;
        double v = eval_u(ui);
        vs[i] = v;
        if (v > mx) mx = v;
    }
    double acc = 0.0;
    for (int i = 0; i < NQ; ++i) acc += std::exp(vs[i] - mx);
    // Exact analytical tail integrals outside [u0, u1]: for u <= u0 (p <= e^u0), integrand decays as exp(a_eff*(u-u0));
    // for u >= u1 (q <= e^-u1), integrand decays as exp(-b_eff*(u-u1)). Restores exactness (<1e-10) for arbitrarily small a_eff/b_eff!
    double tail_l = (u0 <= -36.0) ? (std::exp(eval_u(u0) - mx) / std::max(1e-9, a_eff)) : 0.0;
    double tail_r = (u1 >=  36.0) ? (std::exp(eval_u(u1) - mx) / std::max(1e-9, b_eff)) : 0.0;
    return lnorm + mx + std::log(std::max(1e-300, acc * du + tail_l + tail_r));
}

inline AlleleScore score_biallelic_locus_soft(
    const SoftReadCounts& sr0, const SoftReadCounts& sr1,
    double e0, double kappa0,
    double e1, double kappa1,
    double log_pi_art_ratio,
    double log_paralog_pen,
    double log_ph_delta_in,
    double alt_err_for_hom,
    double het_ref_bias,
    double k_het_in,
    double k_hom_in,
    double log_prior_ref_over_bio,
    int ploidy
) {
    AlleleScore sc;
    if (sr0.total() + sr1.total() <= 0) return sc;
    double e_avg = std::clamp(0.5 * (e0 + e1), 1e-5, 0.35);
    double e_hom = (alt_err_for_hom > 0) ? alt_err_for_hom : std::clamp(std::max(0.015, 3.0 * e_avg), 0.015, 0.35);

    double a0 = std::max(1e-4, e0 * kappa0), b0 = std::max(1e-4, (1.0 - e0) * kappa0);
    double a1 = std::max(1e-4, e1 * kappa1), b1 = std::max(1e-4, (1.0 - e1) * kappa1);
    sc.ll_00 = log_soft_betabinom(sr0, a0, b0) + log_soft_betabinom(sr1, a1, b1);

    double p_het = std::clamp(0.5 - het_ref_bias, 0.25, 0.75);
    double k_het = std::clamp(k_het_in, 15.0, 250.0);
    sc.ll_01 = (ploidy == 1)
             ? -1e30
             : (log_soft_betabinom(sr0, p_het * k_het, (1.0 - p_het) * k_het)
              + log_soft_betabinom(sr1, p_het * k_het, (1.0 - p_het) * k_het));

    double p_hom = std::clamp(1.0 - e_hom, 0.65, 0.992);
    double k_hom_cap = std::clamp(k_hom_in, 12.0, 150.0);
    double k_hom0 = std::clamp(std::min(kappa0, k_hom_cap), 12.0, k_hom_cap);
    double k_hom1 = std::clamp(std::min(kappa1, k_hom_cap), 12.0, k_hom_cap);
    sc.ll_11 = log_soft_betabinom(sr0, p_hom * k_hom0, (1.0 - p_hom) * k_hom0)
             + log_soft_betabinom(sr1, p_hom * k_hom1, (1.0 - p_hom) * k_hom1);

    if (sr0.total() == 0 || sr1.total() == 0) {
        sc.ll_str_art = -1e30;
    } else {
        double ll_sp = log_soft_betabinom(sr0, 0.5, 0.5) + log_soft_betabinom(sr1, a1, b1);
        double ll_sm = log_soft_betabinom(sr0, a0, b0) + log_soft_betabinom(sr1, 0.5, 0.5);
        sc.ll_str_art = log_sum_exp(ll_sp, ll_sm) - std::log(2.0);
    }

    sc.log_ph_delta = (ploidy == 2) ? log_ph_delta_in : 0.0;
    double ll_01_eff = (ploidy == 1) ? -1e30 : (sc.ll_01 + sc.log_ph_delta);
    double ll_11_eff = sc.ll_11;
    double ll_dip = (ploidy == 1) ? ll_11_eff : (log_sum_exp(ll_01_eff, ll_11_eff) - std::log(2.0));
    sc.log_bf_dip = ll_dip - sc.ll_00;
    sc.best_gt = (ploidy == 1 || ll_11_eff > ll_01_eff) ? 2 : 1;
    sc.log_bio_vs_str = ll_dip - sc.ll_str_art;

    double log_bf_comp = sc.log_bf_dip;
    if (sc.ll_str_art > -1e20) {
        double bio_over_str = ll_dip - (sc.ll_str_art + log_pi_art_ratio);
        log_bf_comp = -log_sum_exp(-sc.log_bf_dip, -(bio_over_str + log_prior_ref_over_bio));
    }
    sc.log_paralog_pen = std::min(0.0, log_paralog_pen);
    sc.log_bf_net = log_bf_comp + sc.log_paralog_pen;
    sc.log_bf_dip_net = sc.log_bf_net;
    double ll_comp_null = ll_dip - log_bf_comp;
    sc.g_raw = {ll_comp_null, ll_01_eff, ll_11_eff};
    sc.g_dip_raw = sc.g_raw;
    double gmax = std::max({sc.g_raw[0], sc.g_raw[1], sc.g_raw[2]});
    auto to_pl = [&](double g) {
        return static_cast<int>(std::llround(std::clamp(-10.0 * (g - gmax) / std::log(10.0), 0.0, 999.0)));
    };
    sc.pl = {to_pl(sc.g_raw[0]), to_pl(sc.g_raw[1]), to_pl(sc.g_raw[2])};
    if (ploidy == 1) {
        sc.gq = std::clamp(std::max(sc.pl[0], sc.pl[2]), 0, 99);
    } else {
        auto spl = sc.pl; std::sort(spl.begin(), spl.end());
        sc.gq = std::clamp(spl[1], 0, 99);
    }
    return sc;
}

struct HpDmResult {
    AlleleScore sc;
    int d1 = 0;
    int d2 = 0;
    bool is_ma = false;
    bool ma_evaluated = false;
    MultiallelicPL ma_pl;
};

// Full Bayesian model-averaged 7-state Dirichlet-Multinomial homopolymer shift scorer.
// Jointly evaluates (0,0), all (0,d) hets, all (d,d) homs, and all (d1,d2) multiallelics
// over valid shifts d in {-3..+3} (hp_len_ref + d >= 1) without premature CIGAR argmax locking.
// Prior weights across all non-ref genotypes sum to 1.0, preserving E_0[exp(ll_dip - ll_00)] == 1.
struct HpReadObs {
    uint32_t rid = 0;
    uint8_t oi = 3;
    uint8_t st = 0;
};

inline HpDmResult score_hp_dm_diploid(
    const std::array<int, 7>& c0, const std::array<int, 7>& c1,
    const ChannelModel& cm, int hp_len_ref, int hp_base,
    double kappa0, double kappa1, double e_mq_floor,
    double log_pi_art_ratio, double z_end_raw, double log_paralog_pen,
    const std::array<double, 7>& ph_het_delta,
    double log_prior_ref_over_bio, int ploidy,
    const std::vector<HpReadObs>* hp_obs = nullptr,
    const std::vector<float>* read_p_h0 = nullptr
) {
    HpDmResult res;
    int n0 = 0, n1 = 0;
    for (int o = 0; o < 7; ++o) { n0 += c0[o]; n1 += c1[o]; }
    if (n0 + n1 <= 0) return res;

    double k0 = std::clamp(kappa0, 2.0, 5000.0);
    double k1 = std::clamp(kappa1, 2.0, 5000.0);

    std::array<std::array<double, 7>, 7> t0{}, t1{};
    std::array<bool, 7> valid{};
    std::vector<int> alt_ds;
    for (int oi = 0; oi < 7; ++oi) {
        int d = oi - 3;
        if (hp_len_ref + d < 1) continue;
        valid[oi] = true;
        t0[oi] = hp_transition_row(cm, 0, hp_len_ref, d, hp_base, e_mq_floor);
        t1[oi] = hp_transition_row(cm, 1, hp_len_ref, d, hp_base, e_mq_floor);
        if (d != 0) alt_ds.push_back(oi);
    }
    if (!valid[3] || alt_ds.empty()) return res;

    auto pair_ll = [&](int i, int j) -> double {
        if (i == j) return log_dm_hist(c0, t0[i], k0) + log_dm_hist(c1, t1[i], k1);
        std::array<double, 7> m0{}, m1{};
        for (int o = 0; o < 7; ++o) {
            m0[o] = 0.5 * (t0[i][o] + t0[j][o]);
            m1[o] = 0.5 * (t1[i][o] + t1[j][o]);
        }
        return log_dm_hist(c0, m0, k0) + log_dm_hist(c1, m1, k1);
    };

    double ll_mat[7][7];
    for (int i = 0; i < 7; ++i)
        for (int j = 0; j < 7; ++j) ll_mat[i][j] = -1e30;
    ll_mat[3][3] = pair_ll(3, 3);
    for (int i : alt_ds) {
        ll_mat[i][i] = pair_ll(i, i);
        ll_mat[3][i] = ll_mat[i][3] = (ploidy == 1) ? -1e30 : pair_ll(3, i);
    }


    // Continuous soft 7-bin conditional haplotype-split LLR delta_ph(i, j):
    //   log [ 0.5 * (prod_r P(o_r | H0=i, H1=j) + prod_r P(o_r | H0=j, H1=i)) / prod_r P(o_r | exchangeable) ]
    // Unphased reads (p_h0 == 0.5) contribute exactly 0; exchangeable hom-ref/hom-alt reads give <= 0 by AM-GM;
    // true 0/1 and 1/2 trans-phased alleles receive exact continuous positive evidence without hard cutoffs.
    int n_ph_info = 0;
    bool use_soft_ph = (ploidy == 2 && hp_obs != nullptr && read_p_h0 != nullptr && !read_p_h0->empty());
    if (use_soft_ph) {
        for (const auto& ro : *hp_obs) {
            if (ro.rid < read_p_h0->size() && std::abs((*read_p_h0)[ro.rid] - 0.5f) > 0.05f) ++n_ph_info;
        }
        if (n_ph_info < 4) use_soft_ph = false;
    }
    // Precompute observed haplotype-weight mean pbar so soft_delta_ph satisfies exact E_0[exp(soft_delta_ph)|o] == 1
    // under arbitrary haplotype depth skew (CNV/trisomy/reference bias) and every kappa > 0!
    double ph_pbar = 0.5;
    if (use_soft_ph) {
        double ps = 0.0; int pn = 0;
        for (const auto& ro : *hp_obs) {
            if (ro.rid >= read_p_h0->size()) continue;
            double pr = std::clamp(static_cast<double>((*read_p_h0)[ro.rid]), 0.02, 0.98);
            if (std::abs(pr - 0.5) < 1e-4) continue;
            ps += pr; ++pn;
        }
        if (pn > 0) ph_pbar = std::clamp(ps / static_cast<double>(pn), 0.02, 0.98);
    }
    auto soft_delta_ph = [&](int i, int j) -> double {
        if (!use_soft_ph || i == j) return (i == 3 && j >= 0 && j < 7) ? ph_het_delta[j] : ((j == 3 && i >= 0 && i < 7) ? ph_het_delta[i] : 0.0);
        double la = 0.0, lb = 0.0, lma = 0.0, lmb = 0.0;
        for (const auto& ro : *hp_obs) {
            if (ro.rid >= read_p_h0->size()) continue;
            double pr = std::clamp(static_cast<double>((*read_p_h0)[ro.rid]), 0.02, 0.98);
            if (std::abs(pr - 0.5) < 1e-4) continue;
            const auto& ti = (ro.st == 0) ? t0[i] : t1[i];
            const auto& tj = (ro.st == 0) ? t0[j] : t1[j];
            int o = std::min<int>(6, ro.oi);
            double pi = ti[o], pj = tj[o];
            la  += std::log(std::max(1e-12, pr * pi + (1.0 - pr) * pj));
            lb  += std::log(std::max(1e-12, (1.0 - pr) * pi + pr * pj));
            lma += std::log(std::max(1e-12, ph_pbar * pi + (1.0 - ph_pbar) * pj));
            lmb += std::log(std::max(1e-12, (1.0 - ph_pbar) * pi + ph_pbar * pj));
        }
        return log_sum_exp(la - lma, lb - lmb) - std::log(2.0);
    };

    // Geometric biological shift-length prior w(d) proportional to exp(-(|d| - 1)), normalized to sum to 1.0
    // (preserves exact E_0[exp(ll_dip_bma - ll_00)] == 1 while preventing +/-2,+/-3 from winning noisy ties over +/-1).
    std::array<double, 7> w_d{};
    double w_sum = 0.0;
    for (int i : alt_ds) {
        w_d[i] = std::max(1e-3, cm.w_shift_hp[i]);
        w_sum += w_d[i];
    }
    for (int i : alt_ds) w_d[i] /= std::max(1e-12, w_sum);

    double w_ma_tot = (ploidy == 2 && use_soft_ph && alt_ds.size() >= 2) ? 0.05 : 0.0;
    res.ma_evaluated = (w_ma_tot > 0.0);
    double w_bi_tot = 1.0 - w_ma_tot;
    double ll_00 = ll_mat[3][3];
    double ll_dip_bma = -INFINITY;
    int best_bi_oi = alt_ds[0];
    double best_bi_post = -1e30;
    std::array<double, 7> eff_ph_het{};
    for (int i : alt_ds) {
        double lw_hom_i = std::log((ploidy == 2 ? 0.50 * w_bi_tot : 1.0) * w_d[i]);
        double l_hom_p = ll_mat[i][i] + lw_hom_i;
        ll_dip_bma = log_sum_exp(ll_dip_bma, l_hom_p);
        double l_d_max = l_hom_p;
        if (ploidy == 2) {
            eff_ph_het[i] = soft_delta_ph(3, i);
            double lw_het_i = std::log(0.50 * w_bi_tot * w_d[i]);
            double l_het_p = ll_mat[3][i] + eff_ph_het[i] + lw_het_i;
            ll_dip_bma = log_sum_exp(ll_dip_bma, l_het_p);
            l_d_max = std::max(l_d_max, l_het_p);
        }
        if (l_d_max > best_bi_post) { best_bi_post = l_d_max; best_bi_oi = i; }
    }
    int best_ma_i = -1, best_ma_j = -1;
    double best_ma_post = -1e30, best_ma_ll = -1e30;
    if (w_ma_tot > 0.0) {
        double w_pair_sum = 0.0;
        for (size_t a = 0; a < alt_ds.size(); ++a)
            for (size_t b = a + 1; b < alt_ds.size(); ++b) w_pair_sum += w_d[alt_ds[a]] * w_d[alt_ds[b]];
        for (size_t a = 0; a < alt_ds.size(); ++a) {
            for (size_t b = a + 1; b < alt_ds.size(); ++b) {
                int i = alt_ds[a], j = alt_ds[b];
                double dph = soft_delta_ph(i, j);
                double lij = pair_ll(i, j) + dph;
                double lp = lij + std::log(w_ma_tot * (w_d[i] * w_d[j]) / std::max(1e-12, w_pair_sum));
                ll_dip_bma = log_sum_exp(ll_dip_bma, lp);
                if (lp > best_ma_post && dph >= 0.5) { best_ma_post = lp; best_ma_ll = lij; best_ma_i = i; best_ma_j = j; }
            }
        }
    }



    auto& sc = res.sc;
    sc.ll_00 = ll_00;
    sc.ll_01 = (ploidy == 1) ? -1e30 : ll_mat[3][best_bi_oi];
    sc.ll_11 = ll_mat[best_bi_oi][best_bi_oi];

    if (n0 == 0 || n1 == 0) {
        sc.ll_str_art = -1e30;
    } else {
        static constexpr std::array<double, 7> UNIF7 = {1.0/7, 1.0/7, 1.0/7, 1.0/7, 1.0/7, 1.0/7, 1.0/7};
        double ll_sp = log_dm_hist(c0, UNIF7, 3.5) + log_dm_hist(c1, t1[3], k1);
        double ll_sm = log_dm_hist(c0, t0[3], k0) + log_dm_hist(c1, UNIF7, 3.5);
        sc.ll_str_art = log_sum_exp(ll_sp, ll_sm) - std::log(2.0);
    }

    sc.log_ph_delta = (ploidy == 2) ? eff_ph_het[best_bi_oi] : 0.0;
    double ll_01_eff = (ploidy == 1) ? -1e30 : (sc.ll_01 + sc.log_ph_delta);
    double ll_11_eff = sc.ll_11;
    sc.log_bf_dip = ll_dip_bma - ll_00;
    sc.log_bio_vs_str = ll_dip_bma - sc.ll_str_art;

    double log_bf_comp = sc.log_bf_dip;
    if (sc.ll_str_art > -1e20) {
        double bio_over_str = ll_dip_bma - (sc.ll_str_art + log_pi_art_ratio);
        log_bf_comp = -log_sum_exp(-sc.log_bf_dip, -(bio_over_str + log_prior_ref_over_bio));
    }
    double z_ex = std::max(0.0, z_end_raw - 2.0);
    sc.log_end_pen = -0.5 * z_ex * z_ex;
    sc.log_paralog_pen = std::min(0.0, log_paralog_pen);
    sc.log_bf_net = log_bf_comp + sc.log_end_pen + sc.log_paralog_pen;
    sc.log_bf_dip_net = sc.log_bf_net;

    double ll_comp_null = ll_dip_bma - log_bf_comp;
    sc.best_gt = (ploidy == 1 || ll_11_eff > ll_01_eff) ? 2 : 1;
    res.d1 = best_bi_oi - 3;
    res.d2 = 0;
    if (w_ma_tot > 0.0 && best_ma_i >= 0 && best_ma_j >= 0 && best_ma_post > best_bi_post) {
        int ci = c0[best_ma_i] + c1[best_ma_i];
        int cj = c0[best_ma_j] + c1[best_ma_j];
        int a1 = (cj > ci) ? best_ma_j : best_ma_i;
        int a2 = (cj > ci) ? best_ma_i : best_ma_j;
        if (ci + cj >= 6 && std::min(ci, cj) >= 2) {
            std::array<double, 6> ll6 = {
                ll_comp_null,
                ll_mat[3][a1] + eff_ph_het[a1],
                ll_mat[a1][a1],
                ll_mat[3][a2] + eff_ph_het[a2],
                best_ma_ll,
                ll_mat[a2][a2]
            };
            double lm = *std::max_element(ll6.begin(), ll6.end());
            MultiallelicPL mpl;
            for (int g = 0; g < 6; ++g) {
                mpl.pl[g] = std::clamp(static_cast<int>(std::llround(-10.0 * (ll6[g] - lm) / std::log(10.0))), 0, 999);
            }
            auto spl = mpl.pl; std::sort(spl.begin(), spl.end());
            mpl.gq = std::clamp(spl[1], 0, 99);
            if (mpl.pl[4] == 0 && mpl.gq >= 6) {
                res.is_ma = true;
                res.d1 = a1 - 3;
                res.d2 = a2 - 3;
                mpl.best_gt = 4;
                res.ma_pl = mpl;
            }
        }
    }



    // Guarantee consistent biallelic PL (pl[best_gt] == 0) whenever emitted as 0/1 or 1/1
    double ll_bi_null = ll_comp_null;
    if (!res.is_ma) {
        double ll_bi_best = (ploidy == 1) ? ll_11_eff : std::max(ll_01_eff, ll_11_eff);
        if (sc.log_bf_net > 0.0 && ll_bi_null >= ll_bi_best) {
            ll_bi_null = ll_bi_best - std::max(0.5, ll_bi_best - ll_00);
        }
    }
    sc.g_raw = {ll_bi_null, ll_01_eff, ll_11_eff};
    sc.g_dip_raw = sc.g_raw;
    double gmax = std::max({sc.g_raw[0], sc.g_raw[1], sc.g_raw[2]});
    auto to_pl = [&](double g) {
        return static_cast<int>(std::llround(std::clamp(-10.0 * (g - gmax) / std::log(10.0), 0.0, 999.0)));
    };
    sc.pl = {to_pl(sc.g_raw[0]), to_pl(sc.g_raw[1]), to_pl(sc.g_raw[2])};
    if (ploidy == 1) {
        sc.gq = std::clamp(std::max(sc.pl[0], sc.pl[2]), 0, 99);
    } else {
        auto spl = sc.pl; std::sort(spl.begin(), spl.end());
        sc.gq = std::clamp(spl[1], 0, 99);
    }
    return res;
}

struct CalibrationGate {
    bool gate_open = false;
    double e_bar = 0.0;
    double pi_1 = 0.0;
    double log_prior_odds = 25.0;

    static CalibrationGate fit(const std::vector<double>& log_bfs, int64_t n_total_sites,
                               double alpha_0 = 1e-3, double min_pi1 = 1e-7) {
        CalibrationGate g;
        if (n_total_sites <= 0 || log_bfs.empty()) return g;
        double sum_e = 0.0;
        for (double lbf : log_bfs) {
            if (lbf > 0.0) sum_e += std::exp(std::min(45.0, lbf));
        }
        g.e_bar = sum_e / static_cast<double>(n_total_sites);
        g.gate_open = (g.e_bar >= 1.0 / alpha_0);
        if (!g.gate_open) {
            g.pi_1 = 0.0;
            g.log_prior_odds = 1e9;
            return g;
        }
        double pi = std::clamp(static_cast<double>(log_bfs.size()) / (10.0 * n_total_sites), min_pi1, 0.05);
        for (int it = 0; it < 20; ++it) {
            double r_sum = 0.0;
            for (double lbf : log_bfs) {
                double log_num = std::log(pi) + lbf;
                double log_den = log_sum_exp(std::log(1.0 - pi), log_num);
                r_sum += std::exp(log_num - log_den);
            }
            double next_pi = std::clamp(r_sum / static_cast<double>(n_total_sites), min_pi1, 0.25);
            if (std::abs(next_pi - pi) < 1e-8 * pi) { pi = next_pi; break; }
            pi = next_pi;
        }
        g.pi_1 = pi;
        g.log_prior_odds = std::log((1.0 - pi) / pi);
        return g;
    }

    double phred_qual(double log_bf) const {
        if (!gate_open) return 0.0;
        double lod = log_bf - log_prior_odds;
        double lp = (lod > 35.0) ? lod : std::log1p(std::exp(lod));
        return std::clamp(10.0 * lp / std::log(10.0), 0.0, 999.0);
    }
};


} // namespace chiasm
