#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <cstring>
#include <string>
#include <map>
#include <unordered_map>
#include <vector>
#include <unordered_set>
#include "channel.hpp"
#include "stats.hpp"

namespace chiasm {

struct RleRun {
    uint8_t base;   // 0..3 (A,C,G,T)
    uint16_t len;   // >= 1
};

inline std::vector<RleRun> rle_encode(const std::string& seq) {
    std::vector<RleRun> out;
    out.reserve(seq.size());
    for (char c : seq) {
        int b = base2idx(c);
        if (b < 0) continue;
        if (!out.empty() && out.back().base == static_cast<uint8_t>(b) && out.back().len < 65000) {
            out.back().len++;
        } else {
            out.push_back({static_cast<uint8_t>(b), 1});
        }
    }
    return out;
}

inline std::string rle_decode(const std::vector<RleRun>& runs) {
    std::string s;
    for (const auto& r : runs) s.append(r.len, idx2base(r.base));
    return s;
}

// Banded RLE-Forward Pair-HMM Log-Likelihood P(read | haplotype, ChannelModel).
// Supports optional semi-global (glocal) alignment with free leading/trailing gaps on hap,
// exact 1-bp RLE split/merge transitions, and run-length-scaled insertion/deletion/mismatch emissions.
inline double rle_forward_loglik(const std::vector<RleRun>& rd,
                                 const std::vector<RleRun>& hap,
                                 const ChannelModel& cm,
                                 int strand,
                                 int band = -1,
                                 bool semi_global = false) {
    int n = static_cast<int>(rd.size());
    int m = static_cast<int>(hap.size());
    if (n == 0 || m == 0) return -1e9;

    int s = strand ? 1 : 0;
    double e_sub = std::clamp(cm.e_sub_mean[s], 1e-4, 0.25);
    double e_ins = std::clamp(cm.e_ins_mean[s], 1e-4, 0.20);
    double e_del = std::clamp(cm.e_del_mean[s], 1e-4, 0.20);
    double p_stay = std::max(0.5, 1.0 - e_ins - e_del);

    double lp_mm = std::log(p_stay);
    double lp_mi = std::log(e_ins);
    double lp_md = std::log(e_del);
    double lp_ext = std::log(0.45);
    double lp_end_gap = std::log(0.55);

    double lp_match = std::log(1.0 - e_sub);
    double lp_mism  = std::log(e_sub / 3.0);
    double lp_emit_ins = std::log(0.25);

    auto emit_rl_fn = [&](int r_len, int h_len, int b4 = -1) -> double {
        int delta = r_len - h_len;
        int hb = hp_bucket(std::max(1, h_len));
        if (delta >= -3 && delta <= 3) {
            return std::log(std::max(1e-6, cm.prl_at(s, hb, b4, delta + 3)));
        }
        int excess = std::abs(delta) - 3;
        return std::log(std::max(1e-6, cm.prl_at(s, hb, b4, delta < 0 ? 0 : 6))) - 1.5 * excess;
    };
    // Exact right-censored survival log-probability log P(R >= r_len | H = h_len) for semi-global
    // boundary runs where a clipped/truncated read starts or ends inside a haplotype homopolymer.
    auto emit_rl_ge = [&](int r_len, int h_len, int b4 = -1) -> double {
        int d_min = r_len - h_len;
        int hb = hp_bucket(std::max(1, h_len));
        if (d_min <= -3) return 0.0;
        double p_tail = std::max(1e-6, cm.prl_at(s, hb, b4, 6));
        if (d_min > 3) {
            int excess = d_min - 3;
            return std::log(p_tail) - 1.5 * excess;
        }
        double acc_p = 0.0;
        for (int di = d_min + 3; di <= 6; ++di) {
            acc_p += std::max(1e-6, cm.prl_at(s, hb, b4, di));
        }
        return std::log(std::clamp(acc_p, 1e-6, 1.0));
    };

    if (band < 0) {
        int diff = std::abs(n - m);
        double expected_jitter = std::sqrt(static_cast<double>(std::max(n, m)) * (e_ins + e_del));
        band = std::clamp(diff + static_cast<int>(std::ceil(4.0 * expected_jitter)) + (semi_global ? 12 : 4), 10, 128);
    }

    const double NEG_INF = -1e30;
    band = std::min(band, 128);
    int W = 2 * band + 1;
    double M_prev[260], I_prev[260], D_prev[260];
    double M_cur[260],  I_cur[260],  D_cur[260];
    // 3-row ring buffer of exit state E(i, j) = logsumexp(M+lp_mm, I+lp_end_gap, D+lp_end_gap) for 1-bp split/merge
    double E_p1[260], E_p2[260], E_p3[260], E_cur[260];
    for (int x = 0; x < W; ++x) {
        M_prev[x] = I_prev[x] = D_prev[x] = NEG_INF;
        E_p1[x] = E_p2[x] = E_p3[x] = NEG_INF;
    }

    auto col_idx = [&](int i, int j) -> int {
        int d = j - i + band;
        return (d >= 0 && d < W) ? d : -1;
    };

    // Init row i = 0
    M_prev[band] = 0.0;
    E_p1[band] = lp_mm;
    if (semi_global) {
        for (int j = 0; j <= std::min(m, band); ++j) {
            int idx = col_idx(0, j);
            M_prev[idx] = 0.0;
            E_p1[idx] = lp_mm;
        }
    } else {
        for (int j = 1; j <= std::min(m, band); ++j) {
            int idx = col_idx(0, j);
            int idx_l = col_idx(0, j - 1);
            int hl = static_cast<int>(hap[j - 1].len);
            double emit_d = (hl - 1) * lp_ext;
            D_prev[idx] = ((j == 1) ? (M_prev[idx_l] + lp_md) : (D_prev[idx_l] + lp_ext)) + emit_d;
            E_p1[idx] = D_prev[idx] + lp_end_gap;
        }
    }

    for (int i = 1; i <= n; ++i) {
        for (int x = 0; x < W; ++x) { M_cur[x] = I_cur[x] = D_cur[x] = E_cur[x] = NEG_INF; }
        int rl = static_cast<int>(rd[i - 1].len);
        double emit_i = lp_emit_ins + (rl - 1) * (lp_ext + lp_emit_ins);
        bool can_split = (i >= 3 && rd[i - 2].len == 1 && rd[i - 3].base == rd[i - 1].base);

        int j_lo = std::max(0, i - band);
        int j_hi = std::min(m, i + band);
        for (int j = j_lo; j <= j_hi; ++j) {
            int idx = col_idx(i, j);
            if (j == 0) {
                int idx_u = col_idx(i - 1, 0);
                if (idx_u >= 0) {
                    I_cur[idx] = ((i == 1) ? (M_prev[idx_u] + lp_mi) : (I_prev[idx_u] + lp_ext)) + emit_i;
                    E_cur[idx] = I_cur[idx] + lp_end_gap;
                }
                continue;
            }
            int hl = static_cast<int>(hap[j - 1].len);
            double m_val = NEG_INF;

            // Standard Match/Mismatch + Run-Length Transition Kernel
            bool is_sg_end = semi_global && (i == 1 || i == n);
            int idx_diag = col_idx(i - 1, j - 1);
            if (idx_diag >= 0) {
                double prev_best = E_p1[idx_diag];
                if (rd[i - 1].base == hap[j - 1].base) {
                    double ep = is_sg_end ? emit_rl_ge(rl, hl, hap[j - 1].base) : emit_rl_fn(rl, hl, hap[j - 1].base);
                    m_val = prev_best + lp_match + ep;
                } else {
                    int ml = std::min(rl, hl);
                    double len_pen = (rl > hl)
                        ? (rl - hl) * (lp_ext + lp_emit_ins)
                        : (hl - rl) * lp_ext;
                    m_val = prev_best + ml * lp_mism + len_pen;
                }
            }
            // 1-bp substitution-split transition: (i-3, j-1) -> (i, j) e.g. A7 -> A3 T1 A3
            if (can_split && rd[i - 3].base == hap[j - 1].base) {
                int idx_sp = col_idx(i - 3, j - 1);
                if (idx_sp >= 0 && E_p3[idx_sp] > NEG_INF * 0.5) {
                    int comb_r = static_cast<int>(rd[i - 3].len) + 1 + rl;
                    double sp = E_p3[idx_sp] + lp_mism + emit_rl_fn(comb_r, hl, hap[j - 1].base);
                    m_val = log_sum_exp(m_val, sp);
                }
            }
            // 1-bp edge substitution-split transitions: (i-2, j-1) -> (i, j) e.g. A4 -> T1 A3 or A4 -> A3 T1
            if (i >= 2 && hl >= 2) {
                int idx_esp = col_idx(i - 2, j - 1);
                if (idx_esp >= 0 && E_p2[idx_esp] > NEG_INF * 0.5) {
                    if (rd[i - 2].len == 1 && rd[i - 1].base == hap[j - 1].base && rd[i - 2].base != hap[j - 1].base) {
                        double sp = E_p2[idx_esp] + lp_mism + emit_rl_fn(1 + rl, hl, hap[j - 1].base);
                        m_val = log_sum_exp(m_val, sp);
                    } else if (rl == 1 && rd[i - 2].base == hap[j - 1].base && rd[i - 1].base != hap[j - 1].base) {
                        double sp = E_p2[idx_esp] + lp_mism + emit_rl_fn(static_cast<int>(rd[i - 2].len) + 1, hl, hap[j - 1].base);
                        m_val = log_sum_exp(m_val, sp);
                    }
                }
            }
            // 1-bp deletion-merge & substitution-merge transitions: (i-1, j-3) -> (i, j)
            // e.g. A2 C1 A2 -> A4 (deletion of C) or A2 C1 A2 -> A5 (substitution C->A)
            if (j >= 3 && hap[j - 2].len == 1 && hap[j - 3].base == rd[i - 1].base && hap[j - 1].base == rd[i - 1].base) {
                int idx_mg = col_idx(i - 1, j - 3);
                if (idx_mg >= 0 && E_p1[idx_mg] > NEG_INF * 0.5) {
                    int comb_h_del = static_cast<int>(hap[j - 3].len) + hl;
                    double mg_del = E_p1[idx_mg] + lp_md + (is_sg_end ? emit_rl_ge(rl, comb_h_del, rd[i - 1].base) : emit_rl_fn(rl, comb_h_del, rd[i - 1].base));
                    double mg_sub = E_p1[idx_mg] + lp_mism + (is_sg_end ? emit_rl_ge(rl, comb_h_del + 1, rd[i - 1].base) : emit_rl_fn(rl, comb_h_del + 1, rd[i - 1].base));
                    m_val = log_sum_exp3(m_val, mg_del, mg_sub);
                }
            }
            // 1-bp edge substitution-merge transitions: (i-1, j-2) -> (i, j)
            // e.g. C1 A3 -> A4 (C->A merges right) or A3 C1 -> A4 (C->A merges left)
            if (j >= 2 && rl >= 2) {
                int idx_emg = col_idx(i - 1, j - 2);
                if (idx_emg >= 0 && E_p1[idx_emg] > NEG_INF * 0.5) {
                    if (hap[j - 2].len == 1 && hap[j - 1].base == rd[i - 1].base && hap[j - 2].base != rd[i - 1].base) {
                        int ch = 1 + hl;
                        double mg = E_p1[idx_emg] + lp_mism + (is_sg_end ? emit_rl_ge(rl, ch, rd[i - 1].base) : emit_rl_fn(rl, ch, rd[i - 1].base));
                        m_val = log_sum_exp(m_val, mg);
                    } else if (hl == 1 && hap[j - 2].base == rd[i - 1].base && hap[j - 1].base != rd[i - 1].base) {
                        int ch = static_cast<int>(hap[j - 2].len) + 1;
                        double mg = E_p1[idx_emg] + lp_mism + (is_sg_end ? emit_rl_ge(rl, ch, rd[i - 1].base) : emit_rl_fn(rl, ch, rd[i - 1].base));
                        m_val = log_sum_exp(m_val, mg);
                    }
                }
            }
            M_cur[idx] = m_val;

            // Insertion (consume read run i, scaled by run length)
            int idx_up = col_idx(i - 1, j);
            if (idx_up >= 0) {
                I_cur[idx] = log_sum_exp(M_prev[idx_up] + lp_mi, I_prev[idx_up] + lp_ext) + emit_i;
            }
            // Deletion (consume hap run j, scaled by run length)
            int idx_left = col_idx(i, j - 1);
            if (idx_left >= 0) {
                double emit_d = (hl - 1) * lp_ext;
                D_cur[idx] = log_sum_exp(M_cur[idx_left] + lp_md, D_cur[idx_left] + lp_ext) + emit_d;
            }
            E_cur[idx] = log_sum_exp3(M_cur[idx] + lp_mm, I_cur[idx] + lp_end_gap, D_cur[idx] + lp_end_gap);
        }
        std::memcpy(E_p3, E_p2, W * sizeof(double));
        std::memcpy(E_p2, E_p1, W * sizeof(double));
        std::memcpy(E_p1, E_cur, W * sizeof(double));
        std::memcpy(M_prev, M_cur, W * sizeof(double));
        std::memcpy(I_prev, I_cur, W * sizeof(double));
        std::memcpy(D_prev, D_cur, W * sizeof(double));
    }

    if (semi_global) {
        double acc = NEG_INF;
        int j_lo = std::max(0, n - band);
        int j_hi = std::min(m, n + band);
        for (int j = j_lo; j <= j_hi; ++j) {
            int idx = col_idx(n, j);
            if (idx >= 0) acc = log_sum_exp(acc, log_sum_exp3(M_prev[idx], I_prev[idx], D_prev[idx]));
        }
        if (acc <= NEG_INF * 0.5) return -1e9;
        return acc - std::log(static_cast<double>(m));
    }

    int end_idx = col_idx(n, m);
    if (end_idx < 0) return -1e9;
    return log_sum_exp3(M_prev[end_idx], I_prev[end_idx], D_prev[end_idx]);
}

// Strand-Coupled Convex Richardson-Lucy NPMLE (Strand-Coupled Convex Richardson-Lucy NPMLE)
// Deconvolves discrete observed run-lengths or VNTR shift counts using empirical strand kernels
// Returns top atomic modes (state_val, weight) with global convexity in < 0.1 ms!
inline std::vector<std::pair<int, double>> convex_rl_deconvolve(
    const std::vector<int>& obs_s0,
    const std::vector<int>& obs_s1,
    const ChannelModel& cm,
    int hp_len_ref
) {
    // Filter strictly to non-negative run-length states (guards OOB on invalid inputs)
    int lo = 1000000, hi = -1;
    for (int v : obs_s0) if (v >= 0) { lo = std::min(lo, v); hi = std::max(hi, v); }
    for (int v : obs_s1) if (v >= 0) { lo = std::min(lo, v); hi = std::max(hi, v); }
    if (hi < 0) return {};
    lo = std::max(0, lo - 1);
    hi = hi + 1;
    int K = hi - lo + 1;
    if (K <= 1 || K > 80) return {{std::max(0, hp_len_ref), 1.0}};

    std::vector<double> c0(K, 0.0), c1(K, 0.0);
    double n0 = 0.0, n1 = 0.0;
    for (int v : obs_s0) if (v >= lo && v <= hi) { c0[v - lo] += 1.0; n0 += 1.0; }
    for (int v : obs_s1) if (v >= lo && v <= hi) { c1[v - lo] += 1.0; n1 += 1.0; }

    double n_tot = n0 + n1;
    if (n_tot <= 0) return {};

    // Build forward transition matrices T_s[obs_i][true_j] = P(obs = lo+i | true = lo+j, strand=s)
    std::vector<std::vector<double>> T0(K, std::vector<double>(K, 0.0));
    std::vector<std::vector<double>> T1(K, std::vector<double>(K, 0.0));
    for (int j = 0; j < K; ++j) {
        int true_len = lo + j;
        int hb = hp_bucket(std::max(1, true_len));
        double sum0 = 0.0, sum1 = 0.0;
        for (int i = 0; i < K; ++i) {
            int d = (lo + i) - true_len;
            double p0 = (d >= -3 && d <= 3) ? cm.p_rl[0][hb][d + 3] : 1e-4 * std::exp(-1.2 * std::abs(d));
            double p1 = (d >= -3 && d <= 3) ? cm.p_rl[1][hb][d + 3] : 1e-4 * std::exp(-1.2 * std::abs(d));
            T0[i][j] = p0; sum0 += p0;
            T1[i][j] = p1; sum1 += p1;
        }
        for (int i = 0; i < K; ++i) { T0[i][j] /= sum0; T1[i][j] /= sum1; }
    }

    // Multiplicative-weights Richardson-Lucy (strictly convex KL minimization)
    std::vector<double> w(K, 1.0 / K);
    std::vector<double> pred0(K), pred1(K), w_new(K);
    for (int it = 0; it < 60; ++it) {
        for (int i = 0; i < K; ++i) {
            double s0 = 1e-12, s1 = 1e-12;
            for (int j = 0; j < K; ++j) { s0 += T0[i][j] * w[j]; s1 += T1[i][j] * w[j]; }
            pred0[i] = s0; pred1[i] = s1;
        }
        double wsum = 0.0;
        for (int j = 0; j < K; ++j) {
            double mult = 0.0;
            for (int i = 0; i < K; ++i) {
                if (c0[i] > 0) mult += (c0[i] / pred0[i]) * T0[i][j];
                if (c1[i] > 0) mult += (c1[i] / pred1[i]) * T1[i][j];
            }
            w_new[j] = w[j] * (mult / n_tot);
            wsum += w_new[j];
        }
        if (wsum > 0) for (int j = 0; j < K; ++j) w[j] = w_new[j] / wsum;
    }

    std::vector<std::pair<int, double>> modes;
    for (int j = 0; j < K; ++j) {
        if (w[j] >= 0.03) modes.push_back({lo + j, w[j]});
    }
    std::sort(modes.begin(), modes.end(), [](const auto& a, const auto& b) { return a.second > b.second; });
    return modes;
}

// Frame-shift-free deterministic k-mer Jaccard medoid consensus for inserted sequences
// (eliminates proportional-rescaling phase shifts on indel-bearing reads; strictly permutation-invariant).
inline std::string consensus_insertion_seq(const std::vector<std::string>& seqs) {
    if (seqs.empty()) return "";
    if (seqs.size() == 1) return seqs[0];
    std::vector<size_t> lens;
    lens.reserve(seqs.size());
    for (const auto& s : seqs) if (!s.empty()) lens.push_back(s.size());
    if (lens.empty()) return "";
    std::sort(lens.begin(), lens.end());
    size_t med_len = lens[lens.size() / 2];
    int tol = std::max(3, static_cast<int>(0.30 * med_len));

    std::vector<const std::string*> filt;
    filt.reserve(seqs.size());
    for (const auto& s : seqs) {
        if (!s.empty() && std::abs(static_cast<int>(s.size()) - static_cast<int>(med_len)) <= tol) {
            filt.push_back(&s);
        }
    }
    if (filt.empty()) filt.push_back(&seqs[0]);
    // Sort deterministically by distance to median length, then lexicographically (permutation-invariant)
    std::sort(filt.begin(), filt.end(), [&](const std::string* a, const std::string* b) {
        int da = std::abs(static_cast<int>(a->size()) - static_cast<int>(med_len));
        int db = std::abs(static_cast<int>(b->size()) - static_cast<int>(med_len));
        if (da != db) return da < db;
        return *a < *b;
    });
    if (filt.size() == 1 || med_len > 20000) return *filt[0];

    // Exact majority string for very short insertions (< 12 bp)
    if (med_len < 12) {
        std::map<std::string, int> freq;
        for (const auto* sp : filt) if (sp->size() == med_len) freq[*sp]++;
        if (!freq.empty()) {
            auto best = freq.begin();
            for (auto it = freq.begin(); it != freq.end(); ++it) if (it->second > best->second) best = it;
            return best->first;
        }
        return *filt[0];
    }

    // Bound pairwise Jaccard matrix to the 64 reads closest to median length for O(1) cluster time at high depth
    size_t M = std::min<size_t>(filt.size(), 64);
    int k = (med_len <= 300) ? 7 : 9;
    uint32_t mask = (1u << (2 * k)) - 1u;
    std::vector<std::vector<uint32_t>> km(M);
    for (size_t i = 0; i < M; ++i) {
        const std::string& s = *filt[i];
        if (static_cast<int>(s.size()) < k) continue;
        km[i].reserve(s.size() - k + 1);
        uint32_t code = 0;
        int run = 0;
        for (char c : s) {
            int b = base2idx(c);
            if (b < 0) { run = 0; code = 0; continue; }
            code = ((code << 2) | static_cast<uint32_t>(b)) & mask;
            if (++run >= k) km[i].push_back(code);
        }
        std::sort(km[i].begin(), km[i].end());
        km[i].erase(std::unique(km[i].begin(), km[i].end()), km[i].end());
    }

    size_t best_i = 0;
    double best_score = -1.0;
    for (size_t i = 0; i < M; ++i) {
        if (km[i].empty()) continue;
        double sum_j = 0.0;
        for (size_t j = 0; j < M; ++j) {
            if (i == j || km[j].empty()) continue;
            // Sorted-vector intersection size
            const auto& A = km[i];
            const auto& B = km[j];
            size_t ia = 0, ib = 0, inter = 0;
            while (ia < A.size() && ib < B.size()) {
                if (A[ia] == B[ib]) { ++inter; ++ia; ++ib; }
                else if (A[ia] < B[ib]) ++ia;
                else ++ib;
            }
            size_t uni = A.size() + B.size() - inter;
            if (uni > 0) sum_j += static_cast<double>(inter) / static_cast<double>(uni);
        }
        if (sum_j > best_score + 1e-12) {
            best_score = sum_j;
            best_i = i;
        }
    }
    return *filt[best_i];
}

// Soft-clip suffix-prefix overlap assembler: Stitch left- and right-soft-clipped short-read tails
// across an unspanned novel insertion breakpoint via exact suffix-prefix overlap!
inline std::string stitch_clipped_insertion(const std::vector<std::string>& left_clips,
                                            const std::vector<std::string>& right_clips) {
    // right_clips = sequences clipped off the RIGHT end of reads entering the INS from the left
    // left_clips  = sequences clipped off the LEFT end of reads exiting the INS to the right
    if (right_clips.empty() && left_clips.empty()) return "";
    auto build_tail = [](const std::vector<std::string>& clips, bool from_left_end) -> std::string {
        if (clips.empty()) return "";
        size_t max_l = 0;
        for (const auto& s : clips) max_l = std::max(max_l, s.size());
        max_l = std::min<size_t>(max_l, 250);
        std::string cons;
        for (size_t k = 0; k < max_l; ++k) {
            std::array<int, 4> cnt = {0, 0, 0, 0};
            int tot = 0;
            for (const auto& s : clips) {
                if (k >= s.size()) continue;
                char c = from_left_end ? s[s.size() - 1 - k] : s[k];
                int b = base2idx(c);
                if (b >= 0) { cnt[b]++; tot++; }
            }
            if (tot < 2) break;
            int best = 0;
            for (int b = 1; b < 4; ++b) if (cnt[b] > cnt[best]) best = b;
            if (cnt[best] * 2 < tot) break;
            cons.push_back(idx2base(best));
        }
        if (from_left_end) std::reverse(cons.begin(), cons.end());
        return cons;
    };

    std::string prefix = build_tail(right_clips, false);
    std::string suffix = build_tail(left_clips, true);
    if (prefix.empty()) return suffix;
    if (suffix.empty()) return prefix;

    // Look for exact/near-exact suffix(prefix) == prefix(suffix) overlap >= 10 bp
    size_t max_ov = std::min(prefix.size(), suffix.size());
    for (size_t ov = max_ov; ov >= 10; --ov) {
        int mm = 0;
        for (size_t i = 0; i < ov; ++i) {
            if (prefix[prefix.size() - ov + i] != suffix[i]) ++mm;
            if (mm > static_cast<int>(ov / 12)) break;
        }
        if (mm <= static_cast<int>(ov / 12)) {
            return prefix + suffix.substr(ov);
        }
    }
    return (prefix.size() >= suffix.size()) ? prefix : suffix;
}


// Compute Shannon entropy (bits per base, 0..2) of a DNA string
inline double shannon_entropy_dna(const std::string& s) {
    if (s.empty()) return 0.0;
    int cnt[4] = {0, 0, 0, 0}, tot = 0;
    for (char c : s) {
        int b = base2idx(c);
        if (b >= 0) { cnt[b]++; tot++; }
    }
    if (tot == 0) return 0.0;
    double H = 0.0;
    for (int i = 0; i < 4; ++i) {
        if (cnt[i] > 0) {
            double p = static_cast<double>(cnt[i]) / tot;
            H -= p * std::log2(p);
        }
    }
    return H;
}

// Find the exclusive end coordinate (0-based) of the local repeat tract affected by an indel at pos0
inline int64_t find_indel_repeat_end(const std::string& ref, int64_t win_beg,
                                     int64_t pos0, const std::string& ref_s, const std::string& alt_s) {
    int64_t base_end = pos0 + static_cast<int64_t>(ref_s.size());
    int64_t win_end = win_beg + static_cast<int64_t>(ref.size());
    // Extract the inserted or deleted motif
    std::string motif = (ref_s.size() > alt_s.size()) ? ref_s.substr(1) : alt_s.substr(1);
    if (motif.empty() || motif.size() > 16) return std::min(win_end, base_end);
    int64_t p = base_end;
    size_t mlen = motif.size();
    // Extend past trailing exact copies of the motif (homopolymer or STR tract!)
    while (p < win_end && (p - pos0) < 80) {
        char rc = std::toupper(static_cast<unsigned char>(ref[p - win_beg]));
        char mc = std::toupper(static_cast<unsigned char>(motif[(p - base_end) % mlen]));
        if (rc != mc) break;
        ++p;
    }
    return p;
}

// Extract a read's query sequence covering reference window [env_beg, env_end), recovering soft-clipped
// overhang bases at alignment ends! Returns false if the read physically terminates inside [core_beg, core_end).
inline bool extract_read_window_seq(const bam1_t* b,
                                    int64_t env_beg, int64_t env_end,
                                    int64_t core_beg, int64_t core_end,
                                    std::string& out_seq) {
    int qlen = b->core.l_qseq;
    if (qlen <= 0 || b->core.pos < 0) return false;
    uint32_t* cig = bam_get_cigar(b);
    int n_cig = b->core.n_cigar;
    if (n_cig <= 0) return false;

    // Correctly detect leading/trailing soft clips even when preceded/followed by hard clips (e.g. 10H50S100M)
    int l_sclip = 0, r_sclip = 0;
    int ci_beg = (bam_cigar_op(cig[0]) == BAM_CHARD_CLIP && n_cig > 1) ? 1 : 0;
    if (bam_cigar_op(cig[ci_beg]) == BAM_CSOFT_CLIP) l_sclip = bam_cigar_oplen(cig[ci_beg]);
    int ci_end = (n_cig > 1 && bam_cigar_op(cig[n_cig - 1]) == BAM_CHARD_CLIP) ? (n_cig - 2) : (n_cig - 1);
    if (ci_end > ci_beg && bam_cigar_op(cig[ci_end]) == BAM_CSOFT_CLIP) r_sclip = bam_cigar_oplen(cig[ci_end]);

    int64_t aln_beg = b->core.pos;
    int64_t aln_end = bam_endpos(b);
    // Physical reach including soft-clipped overhang bases
    int64_t phys_beg = aln_beg - l_sclip;
    int64_t phys_end = aln_end + r_sclip;

    // Read MUST physically span at least 6 bp past BOTH ends of the repeat/indel core!
    if (phys_beg > core_beg - 6 || phys_end < core_end + 6) return false;

    // Map env_beg and env_end to query coordinates
    int q_beg = -1, q_end = -1;
    if (env_beg <= aln_beg) {
        q_beg = std::max(0, l_sclip - static_cast<int>(aln_beg - env_beg));
    }
    int64_t rpos = aln_beg;
    int qpos = 0;
    for (int k = 0; k < n_cig; ++k) {
        int op = bam_cigar_op(cig[k]);
        int ol = bam_cigar_oplen(cig[k]);
        if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
            if (q_beg < 0 && rpos + ol > env_beg) {
                q_beg = qpos + static_cast<int>(std::max<int64_t>(0, env_beg - rpos));
            }
            if (q_end < 0 && rpos + ol >= env_end) {
                q_end = qpos + static_cast<int>(std::max<int64_t>(0, env_end - rpos));
                break;
            }
            rpos += ol; qpos += ol;
        } else if (op == BAM_CINS || op == BAM_CSOFT_CLIP) {
            qpos += ol;
        } else if (op == BAM_CDEL || op == BAM_CREF_SKIP) {
            if (q_beg < 0 && rpos + ol > env_beg) q_beg = qpos;
            if (q_end < 0 && rpos + ol >= env_end) { q_end = qpos; break; }
            rpos += ol;
        }
    }
    if (q_beg < 0) return false;
    if (q_end < 0) {
        // Extend cleanly into right soft-clip!
        q_end = std::min(qlen, (qlen - r_sclip) + static_cast<int>(std::max<int64_t>(0, env_end - aln_end)));
    }
    if (q_end <= q_beg + 8 || q_end > qlen) return false;
    if (q_end - q_beg > 300) return false;

    uint8_t* seq = bam_get_seq(b);
    out_seq.clear();
    out_seq.reserve(q_end - q_beg);
    for (int qi = q_beg; qi < q_end; ++qi) {
        out_seq.push_back(bam_base2acgtn(bam_seqi(seq, qi)));
    }
    return true;
}


// Inspect a read's CIGAR over [env_beg, env_end): if the read is completely unclipped across [env_beg, env_end)
// and has a single unambiguous CIGAR indel (or 0 indels) inside [core_beg - 2, core_end + 2] with <= 1 mismatch,
// returns that exact net indel length; otherwise returns INT32_MIN to invoke banded RLE-Forward Pair-HMM realignment.
inline int32_t read_clean_window_indel(const bam1_t* b, const std::string& ref, int64_t win_beg,
                                       int64_t env_beg, int64_t env_end,
                                       int64_t core_beg, int64_t core_end) {
    int qlen = b->core.l_qseq;
    if (qlen <= 0 || b->core.pos < 0) return INT32_MIN;
    int64_t aln_beg = b->core.pos;
    int64_t aln_end = bam_endpos(b);
    // If read is soft-clipped or ends inside [env_beg, env_end), defer to RLE-Forward realignment!
    if (aln_beg > env_beg || aln_end < env_end) return INT32_MIN;

    uint32_t* cig = bam_get_cigar(b);
    int n_cig = b->core.n_cigar;
    uint8_t* seq = bam_get_seq(b);
    int64_t rpos = aln_beg;
    int qpos = 0;
    int32_t net_indel = 0;
    int n_indels = 0;
    int n_mm = 0;
    int64_t ref_end_lim = win_beg + static_cast<int64_t>(ref.size());

    for (int k = 0; k < n_cig; ++k) {
        int op = bam_cigar_op(cig[k]);
        int ol = bam_cigar_oplen(cig[k]);
        if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
            int64_t sb = std::max(rpos, core_beg - 4);
            int64_t se = std::min(rpos + ol, core_end + 4);
            for (int64_t rp = sb; rp < se; ++rp) {
                int qp = qpos + static_cast<int>(rp - rpos);
                if (qp >= 0 && qp < qlen && rp >= win_beg && rp < ref_end_lim) {
                    int rb = base2idx(ref[rp - win_beg]);
                    int qb = bam_base2idx(bam_seqi(seq, qp));
                    if (rb >= 0 && qb >= 0 && qb != rb) ++n_mm;
                }
            }
            rpos += ol; qpos += ol;
        } else if (op == BAM_CINS) {
            if (rpos >= env_beg && rpos <= env_end) {
                if (rpos >= core_beg - 2 && rpos <= core_end + 2) { net_indel += ol; ++n_indels; }
                else return INT32_MIN; // nearby flanking indel -> realign!
            }
            qpos += ol;
        } else if (op == BAM_CDEL) {
            if (rpos + ol >= env_beg && rpos <= env_end) {
                if (rpos >= core_beg - 2 && rpos <= core_end + 2) { net_indel -= ol; ++n_indels; }
                else return INT32_MIN;
            }
            rpos += ol;
        } else if (op == BAM_CSOFT_CLIP) {
            qpos += ol;
        } else if (op == BAM_CREF_SKIP) {
            rpos += ol;
        }
        if (rpos > env_end) break;
    }
    if (n_mm > 1 || n_indels > 1) return INT32_MIN;
    return net_indel;
}


struct CigarCheckpoint {
    int64_t rpos;
    int qpos;
    int cig_k;
};

struct CigarIndex {
    std::vector<CigarCheckpoint> pts;
    int64_t aln_beg = 0, aln_end = 0;
    int l_sclip = 0, r_sclip = 0;

    void build(const bam1_t* b) {
        pts.clear();
        aln_beg = b->core.pos;
        aln_end = bam_endpos(b);
        uint32_t* cig = bam_get_cigar(b);
        int n_cig = b->core.n_cigar;
        l_sclip = 0; r_sclip = 0;
        if (n_cig > 0) {
            int ci_b = (bam_cigar_op(cig[0]) == BAM_CHARD_CLIP && n_cig > 1) ? 1 : 0;
            if (bam_cigar_op(cig[ci_b]) == BAM_CSOFT_CLIP) l_sclip = bam_cigar_oplen(cig[ci_b]);
            int ci_e = (n_cig > 1 && bam_cigar_op(cig[n_cig - 1]) == BAM_CHARD_CLIP) ? (n_cig - 2) : (n_cig - 1);
            if (ci_e > ci_b && bam_cigar_op(cig[ci_e]) == BAM_CSOFT_CLIP) r_sclip = bam_cigar_oplen(cig[ci_e]);
        }
        int64_t rpos = aln_beg;
        int qpos = 0;
        pts.reserve(n_cig / 16 + 2);
        for (int k = 0; k < n_cig; ++k) {
            if ((k & 15) == 0) pts.push_back({rpos, qpos, k});
            int op = bam_cigar_op(cig[k]);
            int ol = bam_cigar_oplen(cig[k]);
            if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) { rpos += ol; qpos += ol; }
            else if (op == BAM_CINS || op == BAM_CSOFT_CLIP) { qpos += ol; }
            else if (op == BAM_CDEL || op == BAM_CREF_SKIP) { rpos += ol; }
        }
    }

    inline CigarCheckpoint lower_seek(int64_t target_rpos) const {
        if (pts.empty() || target_rpos <= aln_beg) return {aln_beg, 0, 0};
        auto it = std::lower_bound(pts.begin(), pts.end(), target_rpos,
                                   [](const CigarCheckpoint& cp, int64_t val) { return cp.rpos < val; });
        if (it == pts.begin()) return pts[0];
        return *(it - 1);
    }
};

inline bool extract_read_window_seq_indexed(const bam1_t* b, const CigarIndex& cidx,
                                            int64_t env_beg, int64_t env_end,
                                            int64_t core_beg, int64_t core_end,
                                            std::string& out_seq,
                                            int clip_pad = 0,
                                            bool require_full_span = true) {
    int qlen = b->core.l_qseq;
    if (qlen <= 0 || cidx.aln_beg < 0) return false;
    int64_t phys_beg = cidx.aln_beg - cidx.l_sclip;
    int64_t phys_end = cidx.aln_end + cidx.r_sclip;
    if (require_full_span) {
        if (phys_beg > core_beg - 6 || phys_end < core_end + 6) return false;
    } else {
        if (phys_end <= env_beg || phys_beg >= env_end) return false;
    }

    uint32_t* cig = bam_get_cigar(b);
    int n_cig = b->core.n_cigar;
    int q_beg = -1, q_end = -1;
    if (env_beg <= cidx.aln_beg) {
        int want_left = static_cast<int>(cidx.aln_beg - env_beg) + (cidx.l_sclip > 0 ? clip_pad : 0);
        q_beg = std::max(0, cidx.l_sclip - want_left);
    }
    auto cp = cidx.lower_seek(env_beg);
    int64_t rpos = cp.rpos;
    int qpos = cp.qpos;
    for (int k = cp.cig_k; k < n_cig; ++k) {
        int op = bam_cigar_op(cig[k]);
        int ol = bam_cigar_oplen(cig[k]);
        if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
            if (q_beg < 0 && rpos + ol > env_beg) {
                q_beg = qpos + static_cast<int>(std::max<int64_t>(0, env_beg - rpos));
            }
            if (q_end < 0 && rpos + ol >= env_end) {
                q_end = qpos + static_cast<int>(std::max<int64_t>(0, env_end - rpos));
                break;
            }
            rpos += ol; qpos += ol;
        } else if (op == BAM_CINS || op == BAM_CSOFT_CLIP) {
            qpos += ol;
        } else if (op == BAM_CDEL || op == BAM_CREF_SKIP) {
            if (q_beg < 0 && rpos + ol > env_beg) q_beg = qpos;
            if (q_end < 0 && rpos + ol >= env_end) { q_end = qpos; break; }
            rpos += ol;
        }
    }
    if (q_beg < 0) return false;
    if (q_end < 0) {
        int want_right = static_cast<int>(std::max<int64_t>(0, env_end - cidx.aln_end)) + (cidx.r_sclip > 0 ? clip_pad : 0);
        q_end = std::min(qlen, (qlen - cidx.r_sclip) + want_right);
    }
    int min_slice = require_full_span ? 9 : 25;
    if (q_end - q_beg < min_slice || q_end > qlen || q_end - q_beg > 380) return false;

    uint8_t* seq = bam_get_seq(b);
    out_seq.clear();
    out_seq.reserve(q_end - q_beg);
    for (int qi = q_beg; qi < q_end; ++qi) out_seq.push_back(bam_base2acgtn(bam_seqi(seq, qi)));
    return true;
}

inline int32_t read_clean_window_indel_indexed(const bam1_t* b, const CigarIndex& cidx,
                                               const std::string& ref, int64_t win_beg,
                                               int64_t env_beg, int64_t env_end,
                                               int64_t core_beg, int64_t core_end) {
    int qlen = b->core.l_qseq;
    if (qlen <= 0 || cidx.aln_beg < 0) return INT32_MIN;
    if (cidx.aln_beg > env_beg || cidx.aln_end < env_end) return INT32_MIN;

    uint32_t* cig = bam_get_cigar(b);
    int n_cig = b->core.n_cigar;
    uint8_t* seq = bam_get_seq(b);
    auto cp = cidx.lower_seek(env_beg);
    int64_t rpos = cp.rpos;
    int qpos = cp.qpos;
    int32_t net_indel = 0;
    int n_indels = 0, n_mm = 0;
    int64_t ref_end_lim = win_beg + static_cast<int64_t>(ref.size());

    for (int k = cp.cig_k; k < n_cig; ++k) {
        int op = bam_cigar_op(cig[k]);
        int ol = bam_cigar_oplen(cig[k]);
        if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
            int64_t sb = std::max(rpos, core_beg - 4);
            int64_t se = std::min(rpos + ol, core_end + 4);
            for (int64_t rp = sb; rp < se; ++rp) {
                int qp = qpos + static_cast<int>(rp - rpos);
                if (qp >= 0 && qp < qlen && rp >= win_beg && rp < ref_end_lim) {
                    int rb = base2idx(ref[rp - win_beg]);
                    int qb = bam_base2idx(bam_seqi(seq, qp));
                    if (rb >= 0 && qb >= 0 && qb != rb) ++n_mm;
                }
            }
            rpos += ol; qpos += ol;
        } else if (op == BAM_CINS) {
            if (rpos >= env_beg && rpos <= env_end) {
                if (rpos >= core_beg - 2 && rpos <= core_end + 2) { net_indel += ol; ++n_indels; }
                else return INT32_MIN;
            }
            qpos += ol;
        } else if (op == BAM_CDEL) {
            if (rpos + ol >= env_beg && rpos <= env_end) {
                if (rpos >= core_beg - 2 && rpos <= core_end + 2) { net_indel -= ol; ++n_indels; }
                else return INT32_MIN;
            }
            rpos += ol;
        } else if (op == BAM_CSOFT_CLIP) {
            qpos += ol;
        } else if (op == BAM_CREF_SKIP) {
            rpos += ol;
        }
        if (rpos > env_end) break;
    }
    if (n_mm > 1 || n_indels > 1) return INT32_MIN;
    return net_indel;
}


// =============================================================================
// Active-Region Local de Bruijn Graph Haplotype Micro-Assembler
// Assembles candidate local haplotypes across [env_beg, env_end] directly from
// raw covering + soft-clipped reads (k = 21 with k = 31 cycle fallback).
// Returns unique normalized non-reference haplotypes (max 4, sorted by min-edge support).
// =============================================================================
struct LocalAssembledVariant {
    int64_t pos0 = 0;
    std::string ref_s;
    std::string alt_s;
    int32_t indel_len = 0;
    int min_kmer_sup = 0;
};

inline std::vector<std::string> assemble_local_dbg_haplotypes(
    const std::string& ref_win,
    const std::vector<std::string>& read_seqs,
    int min_kmer_cnt = 2,
    size_t max_haps = 4
) {
    std::vector<std::string> out;
    if (ref_win.size() < 36 || read_seqs.size() < 3) return out;

    for (size_t k : {size_t(21), size_t(31)}) {
        if (ref_win.size() < k + 8) continue;
        std::string src_k = ref_win.substr(0, k);
        std::string snk_k = ref_win.substr(ref_win.size() - k, k);
        if (src_k == snk_k) continue;

        std::unordered_map<std::string, int> kcnt;
        kcnt.reserve(read_seqs.size() * 64);
        for (const auto& rs : read_seqs) {
            if (rs.size() < k) continue;
            for (size_t i = 0; i + k <= rs.size(); ++i) {
                bool ok = true;
                for (size_t j = 0; j < k; ++j) {
                    char c = rs[i + j];
                    if (c != 'A' && c != 'C' && c != 'G' && c != 'T') { ok = false; break; }
                }
                if (ok) kcnt[rs.substr(i, k)]++;
            }
        }
        // Always allow reference anchor k-mers to connect into assembled variant bubbles
        for (size_t i = 0; i + k <= ref_win.size(); ++i) {
            auto& c = kcnt[ref_win.substr(i, k)];
            if (c < min_kmer_cnt) c = min_kmer_cnt;
        }

        // Bounded DFS from src_k to snk_k with cycle detection & max length ref_win + 60
        size_t max_len = ref_win.size() + 60;
        static constexpr char BASES[4] = {'A', 'C', 'G', 'T'};
        struct PathCand { std::string seq; int min_sup; };
        std::vector<PathCand> paths;
        std::unordered_set<std::string> visited;
        visited.reserve(512);
        std::string cur = src_k;
        bool hit_cycle = false;
        size_t dfs_steps = 0;
        constexpr size_t MAX_DFS_STEPS = 4000;

        auto dfs = [&](auto&& self, int cur_min_sup) -> void {
            if (++dfs_steps > MAX_DFS_STEPS || paths.size() >= max_haps * 3) return;
            if (cur.size() >= k && cur.compare(cur.size() - k, k, snk_k) == 0) {
                if (cur != ref_win && cur_min_sup >= min_kmer_cnt) {
                    paths.push_back({cur, cur_min_sup});
                }
                return;
            }
            if (cur.size() >= max_len) return;
            std::string suf = cur.substr(cur.size() - (k - 1), k - 1);
            // Collect outgoing edges sorted by support descending
            std::array<std::pair<int, char>, 4> edges{};
            int n_e = 0;
            for (int b = 0; b < 4; ++b) {
                std::string nk = suf + BASES[b];
                auto it = kcnt.find(nk);
                if (it != kcnt.end() && it->second >= min_kmer_cnt) {
                    edges[n_e++] = {it->second, BASES[b]};
                }
            }
            for (int a = 0; a < n_e; ++a) for (int b = a + 1; b < n_e; ++b) if (edges[b].first > edges[a].first) std::swap(edges[a], edges[b]);
            for (int e = 0; e < n_e; ++e) {
                std::string nk = suf + edges[e].second;
                if (visited.count(nk)) { hit_cycle = true; continue; }
                visited.insert(nk);
                cur.push_back(edges[e].second);
                self(self, std::min(cur_min_sup, edges[e].first));
                cur.pop_back();
                visited.erase(nk);
            }
        };
        visited.insert(src_k);
        dfs(dfs, 1000000);

        if (!paths.empty()) {
            std::sort(paths.begin(), paths.end(), [](const PathCand& a, const PathCand& b) {
                if (a.min_sup != b.min_sup) return a.min_sup > b.min_sup;
                return a.seq < b.seq;
            });
            for (const auto& pc : paths) {
                if (std::find(out.begin(), out.end(), pc.seq) == out.end()) {
                    out.push_back(pc.seq);
                    if (out.size() >= max_haps) break;
                }
            }
            break; // Found clean simple haplotype path(s) at current k
        }
        if (!hit_cycle) break;
    }
    return out;
}

inline std::vector<LocalAssembledVariant> extract_indels_from_hap_nw(
    const std::string& ref_win,
    const std::string& hap_seq,
    int64_t env_beg,
    const std::string& chrom_ref,
    int64_t win_beg
) {
    std::vector<LocalAssembledVariant> out;
    int n = static_cast<int>(ref_win.size());
    int m = static_cast<int>(hap_seq.size());
    if (hap_seq == ref_win || n < 10 || m < 10 || n > 260 || m > 320) return out;
    int band = std::clamp(std::abs(n - m) + 20, 16, 128);
    int W = 2 * band + 1;
    const int NEG = -100000000;
    std::vector<int> M((n + 1) * W, NEG), I((n + 1) * W, NEG), D((n + 1) * W, NEG);
    std::vector<uint8_t> btM((n + 1) * W, 0), btI((n + 1) * W, 0), btD((n + 1) * W, 0);
    auto ci = [&](int i, int j) -> int {
        int d = j - i + band;
        return (d >= 0 && d < W) ? (i * W + d) : -1;
    };
    M[ci(0, 0)] = 0;
    for (int j = 1; j <= std::min(m, band); ++j) { int id = ci(0, j); if (id >= 0) { I[id] = -6 - (j - 1); btI[id] = (j == 1 ? 0 : 1); } }
    for (int i = 1; i <= std::min(n, band); ++i) { int id = ci(i, 0); if (id >= 0) { D[id] = -6 - (i - 1); btD[id] = (i == 1 ? 0 : 2); } }
    for (int i = 1; i <= n; ++i) {
        int j_lo = std::max(1, i - band), j_hi = std::min(m, i + band);
        for (int j = j_lo; j <= j_hi; ++j) {
            int id = ci(i, j);
            int sc = (ref_win[i - 1] == hap_seq[j - 1]) ? 2 : -4;
            int pd = ci(i - 1, j - 1);
            if (pd >= 0) {
                int best = M[pd]; uint8_t src = 0;
                if (I[pd] > best) { best = I[pd]; src = 1; }
                if (D[pd] > best) { best = D[pd]; src = 2; }
                M[id] = best + sc; btM[id] = src;
            }
            int pl = ci(i, j - 1);
            if (pl >= 0) {
                int o = M[pl] - 6, e = I[pl] - 1;
                if (e > o) { I[id] = e; btI[id] = 1; } else { I[id] = o; btI[id] = 0; }
            }
            int pu = ci(i - 1, j);
            if (pu >= 0) {
                int o = M[pu] - 6, e = D[pu] - 1;
                if (e > o) { D[id] = e; btD[id] = 2; } else { D[id] = o; btD[id] = 0; }
            }
        }
    }
    int eid = ci(n, m);
    if (eid < 0) return out;
    int st = 0; int bv = M[eid];
    if (I[eid] > bv) { bv = I[eid]; st = 1; }
    if (D[eid] > bv) { bv = D[eid]; st = 2; }
    if (bv <= NEG / 2) return out;

    // Traceback: collect contiguous I/D blocks
    struct Op { int st; int i; int j; };
    std::vector<Op> ops;
    int i = n, j = m;
    while (i > 0 || j > 0) {
        int id = ci(i, j);
        ops.push_back({st, i, j});
        if (st == 0) { st = btM[id]; --i; --j; }
        else if (st == 1) { st = btI[id]; --j; }
        else { st = btD[id]; --i; }
    }
    std::reverse(ops.begin(), ops.end());
    for (size_t k = 0; k < ops.size(); ) {
        if (ops[k].st == 0) { ++k; continue; }
        int cur_st = ops[k].st;
        int i0 = ops[k].i - (cur_st == 2 ? 1 : 0);
        int j0 = ops[k].j - (cur_st == 1 ? 1 : 0);
        size_t k2 = k;
        while (k2 < ops.size() && ops[k2].st == cur_st) ++k2;
        int len = static_cast<int>(k2 - k);
        if (len >= 1 && len < 50 && i0 >= 1 && j0 >= 1 && i0 + (cur_st == 2 ? len : 0) < n) {
            int64_t p0 = env_beg + i0 - 1;
            std::string ra, aa;
            if (cur_st == 1) { // INS
                ra = ref_win.substr(i0 - 1, 1);
                aa = ra + hap_seq.substr(j0, len);
            } else { // DEL
                ra = ref_win.substr(i0 - 1, len + 1);
                aa = ref_win.substr(i0 - 1, 1);
            }
            left_normalize_allele(chrom_ref, win_beg, p0, ra, aa);
            int32_t dl = static_cast<int32_t>(aa.size()) - static_cast<int32_t>(ra.size());
            if (dl != 0 && std::abs(dl) < 50) {
                out.push_back({p0, std::move(ra), std::move(aa), dl, 0});
            }
        }
        k = k2;
    }
    if (out.size() > 3) out.clear();
    return out;
}

inline bool extract_single_indel_from_hap(
    const std::string& ref_win,
    const std::string& hap_seq,
    int64_t env_beg,
    const std::string& chrom_ref,
    int64_t win_beg,
    LocalAssembledVariant& out_v
) {
    if (hap_seq == ref_win || ref_win.size() < 10 || hap_seq.size() < 10) return false;
    int32_t dl = static_cast<int32_t>(hap_seq.size()) - static_cast<int32_t>(ref_win.size());
    if (dl == 0 || std::abs(dl) >= 50) return false;

    size_t lcp = 0;
    size_t min_l = std::min(ref_win.size(), hap_seq.size());
    while (lcp < min_l && ref_win[lcp] == hap_seq[lcp]) ++lcp;
    size_t lcs = 0;
    while (lcs + lcp < min_l && ref_win[ref_win.size() - 1 - lcs] == hap_seq[hap_seq.size() - 1 - lcs]) ++lcs;

    // Require a clean single localized indel (anchor at lcp - 1)
    if (lcp == 0 || lcs == 0) return false;
    size_t r_sub = ref_win.size() - lcp - lcs;
    size_t h_sub = hap_seq.size() - lcp - lcs;
    // Allow pure indels (one of r_sub, h_sub == 0) or compact complex indels (<= 4 bp substitution flanking)
    if (std::min(r_sub, h_sub) > 4) return false;

    int64_t p0 = env_beg + static_cast<int64_t>(lcp) - 1;
    std::string ra = ref_win.substr(lcp - 1, r_sub + 1);
    std::string aa = hap_seq.substr(lcp - 1, h_sub + 1);
    left_normalize_allele(chrom_ref, win_beg, p0, ra, aa);
    if (ra == aa || std::abs(static_cast<int>(aa.size()) - static_cast<int>(ra.size())) >= 50) return false;
    out_v.pos0 = p0;
    out_v.ref_s = std::move(ra);
    out_v.alt_s = std::move(aa);
    out_v.indel_len = static_cast<int32_t>(out_v.alt_s.size()) - static_cast<int32_t>(out_v.ref_s.size());
    return (out_v.indel_len != 0);
}

} // namespace chiasm
