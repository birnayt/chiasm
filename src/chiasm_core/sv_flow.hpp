#pragma once
#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <numeric>
#include <string>
#include <unordered_map>
#include <vector>
#include "channel.hpp"
#include "stats.hpp"
#include "rle_align.hpp"

namespace chiasm {

enum class SvType : uint8_t { DEL = 0, INS = 1, INV = 2, DUP = 3 };

inline const char* svtype_str(SvType t) {
    switch (t) {
        case SvType::DEL: return "DEL";
        case SvType::INS: return "INS";
        case SvType::INV: return "INV";
        case SvType::DUP: return "DUP";
    }
    return "DEL";
}

struct SvSignature {
    SvType type;
    int64_t pos;
    int64_t end;
    int32_t svlen;
    uint32_t read_id;
    uint8_t strand;
    uint8_t mapq;
    uint8_t source;    // 0=CIGAR, 1=SA_split, 2=PE_discordant, 3=SoftClip
    float hap_p0;
    std::string ins_seq;
};

struct SvCall {
    SvType type;
    int64_t pos0;
    int64_t end0;
    int32_t svlen;
    std::string ref_allele;
    std::string alt_allele;
    int support = 0;
    int ref_dp = 0;
    int s0_sup = 0, s1_sup = 0;
    int gt = 1;
    int8_t phase = 0;
    int64_t ps_id = -1;
    std::array<int, 3> pl = {0, 0, 0};
    int gq = 0;
    double qual = 0.0;
    double log_bf_net = 0.0;
    double depth_ratio = 1.0;
    bool is_mosaic = false;
    bool kirchhoff_coupled = false;
    bool is_pe_only = false;
};


// Exact Truncated-Normal Mills-Ratio De-Biasing for Short-Read Paired-End Deletion Length!
// Given truncated sample mean y_bar = E[X + d | X + d > T] where X ~ N(mu, sd^2),
// solves mu + d + sd * phi(z)/(1 - Phi(z)) = y_bar by bisection to remove selection bias!
inline int32_t debias_pe_del_len(double obs_mean_span, double mu, double sd, double thresh) {
    double raw_d = obs_mean_span - mu;
    if (raw_d <= 50.0) return 50;
    if (sd < 5.0 || obs_mean_span > thresh + 4.0 * sd) {
        return static_cast<int32_t>(std::llround(raw_d));
    }
    auto expected_trunc_mean = [&](double d) {
        double z = (thresh - (mu + d)) / sd;
        if (z < -6.0) return mu + d;
        double log_phi = -0.5 * z * z - 0.5 * std::log(2.0 * M_PI);
        double sf = 0.5 * std::erfc(z / std::sqrt(2.0));
        double mills = (sf > 1e-12) ? (std::exp(log_phi) / sf) : (z + 1.0 / std::max(1.0, z));
        return mu + d + sd * mills;
    };
    double lo = 50.0, hi = std::max(60.0, raw_d);
    for (int it = 0; it < 20; ++it) {
        double mid = 0.5 * (lo + hi);
        if (expected_trunc_mean(mid) < obs_mean_span) lo = mid;
        else hi = mid;
    }
    return static_cast<int32_t>(std::llround(0.5 * (lo + hi)));
}

// Compute exact base-level interior-to-flank depth ratio for a deletion [pos0, end0) (works down to 50 bp!)
inline double base_level_del_depth_ratio(const std::vector<uint32_t>& total_dp, int64_t chunk_beg,
                                         int64_t pos0, int64_t end0) {
    int64_t N = static_cast<int64_t>(total_dp.size());
    int64_t i0 = std::max<int64_t>(0, pos0 - chunk_beg + 8);
    int64_t i1 = std::min<int64_t>(N, end0 - chunk_beg - 8);
    if (i1 <= i0 + 10) return 1.0;
    int64_t fl_len = std::clamp<int64_t>(i1 - i0, 100, 400);
    double sum_int = 0.0, sum_fl = 0.0;
    int cnt_int = 0, cnt_fl = 0;
    for (int64_t k = i0; k < i1; ++k) { sum_int += total_dp[k]; cnt_int++; }
    int64_t fl_l0 = std::clamp<int64_t>(pos0 - chunk_beg - fl_len - 15, 0, N);
    int64_t fl_l1 = std::clamp<int64_t>(pos0 - chunk_beg - 15, 0, N);
    int64_t fl_r0 = std::clamp<int64_t>(end0 - chunk_beg + 15, 0, N);
    int64_t fl_r1 = std::clamp<int64_t>(end0 - chunk_beg + 15 + fl_len, 0, N);
    for (int64_t k = fl_l0; k < fl_l1; ++k) { sum_fl += total_dp[k]; cnt_fl++; }
    for (int64_t k = fl_r0; k < fl_r1; ++k) { sum_fl += total_dp[k]; cnt_fl++; }
    if (cnt_int < 10 || cnt_fl < 40 || sum_fl < 100.0) return 1.0;
    return (sum_int / cnt_int) / std::max(1.0, sum_fl / cnt_fl);
}


// Continuous Negative-Binomial copy-number log-LR from base-level depth ratio for deletions < 2*bin_size
inline double base_level_del_copy_loglr(double obs_dr, double copy_ratio, double phi_nb, double mean_flank_dp) {
    if (mean_flank_dp < 8.0) return 0.0;
    double r = 1.0 / std::max(0.18, phi_nb * 2.0);
    auto lnb = [&](double k_avg, double mu) {
        mu = std::max(0.05, mu);
        return 4.0 * (k_avg * std::log(mu / (mu + r)) + r * std::log(r / (mu + r)));
    };
    double k_obs = obs_dr * mean_flank_dp;
    return std::clamp(lnb(k_obs, mean_flank_dp * copy_ratio) - lnb(k_obs, mean_flank_dp), -20.0, 20.0);
}

// Disjoint Local-Flank AR(1)-Corrected Negative-Binomial Depth Log-Likelihood Ratio
inline double flank_depth_copy_loglr(
    const std::vector<int>& bin_starts,
    int64_t chunk_beg,
    int bin_size,
    int64_t sv_beg,
    int64_t sv_end,
    double copy_ratio,
    double phi_nb,
    double& out_obs_ratio
) {
    out_obs_ratio = 1.0;
    int64_t sv_len = sv_end - sv_beg;
    if (sv_len < 2 * bin_size || bin_starts.empty()) return 0.0;

    int b_lo = static_cast<int>((sv_beg - chunk_beg) / bin_size) + 1;
    int b_hi = static_cast<int>((sv_end - chunk_beg) / bin_size) - 1;
    if (b_lo > b_hi || b_lo < 0 || b_hi >= static_cast<int>(bin_starts.size())) return 0.0;

    int n_int = b_hi - b_lo + 1;
    int flank_bins = std::clamp(n_int, 4, 20);
    double sum_int = 0.0, sum_flank = 0.0;
    int cnt_flank = 0;
    for (int b = b_lo; b <= b_hi; ++b) sum_int += bin_starts[b];
    for (int b = std::max(0, b_lo - 1 - flank_bins); b < std::max(0, b_lo - 1); ++b) { sum_flank += bin_starts[b]; cnt_flank++; }
    for (int b = std::min((int)bin_starts.size(), b_hi + 2); b < std::min((int)bin_starts.size(), b_hi + 2 + flank_bins); ++b) { sum_flank += bin_starts[b]; cnt_flank++; }
    if (cnt_flank < 3 || sum_flank < 10.0) return 0.0;

    double mu_bin = sum_flank / cnt_flank;
    double obs_bin = sum_int / n_int;
    out_obs_ratio = obs_bin / std::max(1.0, mu_bin);

    double n_eff = std::min(12.0, std::max(1.0, 0.5 * n_int));
    double phi_eff = std::max(0.18, phi_nb * 2.0);

    auto log_nb_mean = [&](double k_avg, double mu) {
        mu = std::max(0.1, mu);
        double r = 1.0 / phi_eff;
        return n_eff * (k_avg * std::log(mu / (mu + r)) + r * std::log(r / (mu + r)));
    };
    return std::clamp(log_nb_mean(obs_bin, mu_bin * copy_ratio) - log_nb_mean(obs_bin, mu_bin), -20.0, 25.0);
}

inline bool parse_int64_safe(const std::string& s, int64_t& out) {
    if (s.empty()) return false;
    auto res = std::from_chars(s.data(), s.data() + s.size(), out);
    return (res.ec == std::errc() && res.ptr == s.data() + s.size());
}

// Extract original-read query slice [qb, qe) oriented to the forward reference strand.
inline std::string extract_orig_qseq_oriented(const bam1_t* b, uint8_t p_rev, int qb, int qe, bool want_revcomp) {
    int qlen = b->core.l_qseq;
    qb = std::clamp(qb, 0, qlen);
    qe = std::clamp(qe, qb, qlen);
    if (qe <= qb || (qe - qb) > 30000) return "";
    uint8_t* seq = bam_get_seq(b);
    std::string out;
    out.reserve(static_cast<size_t>(qe - qb));
    auto comp_b = [](char c) -> char {
        switch (c) {
            case 'A': return 'T'; case 'T': return 'A';
            case 'C': return 'G'; case 'G': return 'C';
            default: return 'N';
        }
    };
    if (p_rev == 0) {
        if (!want_revcomp) {
            for (int qi = qb; qi < qe; ++qi) out.push_back(bam_base2acgtn(bam_seqi(seq, qi)));
        } else {
            for (int qi = qe - 1; qi >= qb; --qi) out.push_back(comp_b(bam_base2acgtn(bam_seqi(seq, qi))));
        }
    } else {
        if (want_revcomp) {
            for (int qi = qlen - qe; qi < qlen - qb; ++qi) out.push_back(bam_base2acgtn(bam_seqi(seq, qi)));
        } else {
            for (int qi = qlen - 1 - qb; qi >= qlen - qe; --qi) out.push_back(comp_b(bam_base2acgtn(bam_seqi(seq, qi))));
        }
    }
    return out;
}

// Query-Ordered Multi-Segment Split-Read SV Parser (malformed-tag safe, never throws)
inline void extract_sa_sv_signatures(
    const bam1_t* b,
    const std::string& target_chrom,
    int64_t chunk_beg,
    int64_t chunk_end,
    uint32_t read_id,
    std::vector<SvSignature>& out_sigs
) {
    uint8_t* sa_ptr = bam_aux_get(b, "SA");
    if (!sa_ptr) return;
    const char* sa_str = bam_aux2Z(sa_ptr);
    if (!sa_str) return;

    int qlen = b->core.l_qseq;
    if (qlen <= 0 || b->core.pos < 0) return;

    struct Seg {
        int64_t rpos, rend;
        int qbeg, qend;
        uint8_t rev;
        uint8_t mq;
        bool is_primary;
    };
    std::vector<Seg> segs;

    uint8_t p_rev = (b->core.flag & BAM_FREVERSE) ? 1 : 0;
    uint32_t* cig = bam_get_cigar(b);
    int n_cig = b->core.n_cigar;
    int lclip = 0, rclip = 0;
    if (n_cig > 0 && (bam_cigar_op(cig[0]) == BAM_CSOFT_CLIP || bam_cigar_op(cig[0]) == BAM_CHARD_CLIP))
        lclip = bam_cigar_oplen(cig[0]);
    if (n_cig > 1 && (bam_cigar_op(cig[n_cig - 1]) == BAM_CSOFT_CLIP || bam_cigar_op(cig[n_cig - 1]) == BAM_CHARD_CLIP))
        rclip = bam_cigar_oplen(cig[n_cig - 1]);
    int pq_beg = p_rev ? rclip : lclip;
    int pq_end = qlen - (p_rev ? lclip : rclip);
    segs.push_back({b->core.pos, bam_endpos(b), pq_beg, pq_end, p_rev, b->core.qual, true});

    const char* cur = sa_str;
    while (*cur) {
        const char* semi = std::strchr(cur, ';');
        std::string entry = semi ? std::string(cur, semi - cur) : std::string(cur);
        cur = semi ? semi + 1 : cur + entry.size();
        if (entry.empty()) continue;

        std::vector<std::string> f;
        size_t s0 = 0;
        for (size_t i = 0; i <= entry.size(); ++i) {
            if (i == entry.size() || entry[i] == ',') {
                f.push_back(entry.substr(s0, i - s0));
                s0 = i + 1;
            }
        }
        if (f.size() < 5 || f[0] != target_chrom) continue;
        int64_t s_pos_1 = 0, s_mq_64 = 0;
        if (!parse_int64_safe(f[1], s_pos_1) || s_pos_1 < 1) continue;
        if (!parse_int64_safe(f[4], s_mq_64) || s_mq_64 < 0 || s_mq_64 > 255) continue;
        if (f[2] != "+" && f[2] != "-") continue;
        int64_t s_pos = s_pos_1 - 1;
        uint8_t s_rev = (f[2] == "-") ? 1 : 0;

        int64_t s_rspan = 0;
        int64_t s_lclip = 0, s_rclip = 0, num = 0;
        bool first_op = true, bad_cig = false;
        int last_op = -1;
        int64_t last_len = 0;
        for (char c : f[3]) {
            if (c >= '0' && c <= '9') {
                if (num > 100000000LL) { bad_cig = true; break; }
                num = num * 10 + (c - '0');
            } else {
                if (c == 'M' || c == 'D' || c == 'N' || c == '=' || c == 'X') s_rspan += num;
                if (first_op && (c == 'S' || c == 'H')) s_lclip = num;
                first_op = false;
                last_op = c; last_len = num;
                num = 0;
            }
        }
        if (bad_cig || s_rspan <= 0) continue;
        if (last_op == 'S' || last_op == 'H') s_rclip = last_len;
        int sq_beg = static_cast<int>(std::clamp<int64_t>(s_rev ? s_rclip : s_lclip, 0, qlen));
        int sq_end = static_cast<int>(std::clamp<int64_t>(qlen - (s_rev ? s_lclip : s_rclip), sq_beg, qlen));
        segs.push_back({s_pos, s_pos + s_rspan, sq_beg, sq_end, s_rev, static_cast<uint8_t>(s_mq_64), false});
    }
    if (segs.size() < 2) return;

    std::sort(segs.begin(), segs.end(), [](const Seg& a, const Seg& b) { return a.qbeg < b.qbeg; });

    std::vector<uint8_t> used_inv(segs.size(), 0);
    for (size_t i = 0; i + 2 < segs.size(); ++i) {
        const auto& A = segs[i];
        const auto& B = segs[i + 1];
        const auto& C = segs[i + 2];
        if (A.rev == C.rev && A.rev != B.rev) {
            int64_t inv_beg = B.rpos, inv_end = B.rend;
            int64_t ilen = inv_end - inv_beg;
            int64_t flank_gap = (A.rev == 0) ? (C.rpos - A.rend) : (A.rpos - C.rend);
            uint8_t mq = std::max(A.mq, C.mq);
            if (ilen >= 50 && ilen <= 50000000 && mq >= 10) {
                if (std::abs(flank_gap) < static_cast<int64_t>(0.35 * ilen)) {
                    // Flanks meet with ~0 reference gap => inverted-duplication INSERTION, not an in-place inversion!
                    int64_t ins_p = (A.rev == 0) ? A.rend : C.rend;
                    int32_t q_ins_len = std::max<int32_t>(static_cast<int32_t>(ilen), B.qend - B.qbeg);
                    if (ins_p >= chunk_beg && ins_p < chunk_end && q_ins_len >= 50 && q_ins_len <= 50000) {
                        std::string iseq = extract_orig_qseq_oriented(b, p_rev, B.qbeg, B.qend, A.rev == 1);
                        out_sigs.push_back({SvType::INS, ins_p, ins_p, q_ins_len,
                                            read_id, A.rev, mq, 1, 0.5f, std::move(iseq)});
                        used_inv[i] = used_inv[i + 1] = 1;
                    }
                } else if (inv_beg >= chunk_beg && inv_beg < chunk_end) {
                    out_sigs.push_back({SvType::INV, inv_beg, inv_end, static_cast<int32_t>(ilen),
                                        read_id, A.rev, mq, 1, 0.5f, ""});
                    used_inv[i] = used_inv[i + 1] = 1;
                }
            }
        }
    }

    for (size_t i = 0; i + 1 < segs.size(); ++i) {
        if (used_inv[i]) continue;
        const auto& A = segs[i];
        const auto& B = segs[i + 1];
        uint8_t min_mq = std::min(A.mq, B.mq);
        if (std::max(A.mq, B.mq) < 15) continue;
        if (std::abs(B.rpos - A.rpos) > 50000000) continue;

        if (A.rev != B.rev) {
            int64_t inv_beg = (A.rev == 0) ? std::min(A.rend, B.rpos) : std::min(B.rend, A.rpos);
            int64_t inv_end = (A.rev == 0) ? std::max(A.rend, B.rend) : std::max(A.rpos, B.rend);
            int64_t lenA = A.rend - A.rpos, lenB = B.rend - B.rpos;
            if (lenB < lenA / 2 && lenB >= 50) { inv_beg = B.rpos; inv_end = B.rend; }
            else if (lenA < lenB / 2 && lenA >= 50) { inv_beg = A.rpos; inv_end = A.rend; }
            int64_t ilen = inv_end - inv_beg;
            if (ilen >= 50 && ilen <= 50000000 && inv_beg >= chunk_beg && inv_beg < chunk_end) {
                out_sigs.push_back({SvType::INV, inv_beg, inv_end, static_cast<int32_t>(ilen),
                                    read_id, A.rev, min_mq, 1, 0.5f, ""});
            }
        } else {
            int q_gap = B.qbeg - A.qend;
            int64_t r_gap = (A.rev == 0) ? (B.rpos - A.rend) : (A.rpos - B.rend);
            int64_t net_diff = r_gap - q_gap;

            if (r_gap >= 50 && net_diff >= 50 && net_diff <= 50000000) {
                int64_t d_beg = (A.rev == 0) ? A.rend : B.rend;
                int64_t d_end = d_beg + net_diff;
                if (d_beg >= chunk_beg && d_beg < chunk_end) {
                    out_sigs.push_back({SvType::DEL, d_beg, d_end, -static_cast<int32_t>(net_diff),
                                        read_id, A.rev, min_mq, 1, 0.5f, ""});
                }
            } else if (r_gap <= -50 && std::abs(r_gap) <= 50000000 && std::abs(q_gap) < std::max<int64_t>(200, std::abs(r_gap) / 2)) {
                int64_t dup_beg = (A.rev == 0) ? B.rpos : A.rpos;
                int64_t dup_end = (A.rev == 0) ? A.rend : B.rend;
                int64_t dlen = dup_end - dup_beg;
                if (dlen >= 50 && dlen <= 50000000 && dup_beg >= chunk_beg && dup_beg < chunk_end) {
                    out_sigs.push_back({SvType::DUP, dup_beg, dup_end, static_cast<int32_t>(dlen),
                                        read_id, A.rev, min_mq, 1, 0.5f, ""});
                }
            } else if (q_gap >= 50 && (-net_diff) >= 50 && (-net_diff) <= 50000 && std::abs(r_gap) <= 500) {
                int64_t ins_pos = (A.rev == 0) ? A.rend : A.rpos;
                int32_t ilen = static_cast<int32_t>(-net_diff);
                if (ins_pos >= chunk_beg && ins_pos < chunk_end) {
                    std::string iseq = extract_orig_qseq_oriented(b, p_rev, A.qend, B.qbeg, A.rev == 1);
                    out_sigs.push_back({SvType::INS, ins_pos, ins_pos, ilen,
                                        read_id, A.rev, min_mq, 1, 0.5f, std::move(iseq)});
                }
            }
        }
    }
}

inline std::vector<SvCall> call_structural_variants(
    std::vector<SvSignature>& sigs,
    const std::string& chrom_ref,
    int64_t chunk_beg,
    int64_t chrom_len,
    const std::vector<uint32_t>& total_dp,
    const std::vector<int>& bin_starts,
    const std::vector<float>& read_p_h0,
    const std::vector<int64_t>& read_ps_id,
    const ChannelModel& cm,
    bool enable_flow_kirchhoff,
    bool enable_cavity_split,
    int chrom_ploidy = 2
) {
    std::vector<SvCall> calls;
    if (sigs.empty()) return calls;

    for (auto& s : sigs) {
        if (s.read_id < read_p_h0.size()) s.hap_p0 = read_p_h0[s.read_id];
    }

    double tpl_sd = cm.is_paired ? cm.ins_sd : 0.0;
    double pos_tol_base = std::max({100.0, cm.sigma_pos * 8.0, tpl_sd * 2.0});
    double len_rel_tol = std::clamp(0.25 + 0.10 * std::tanh(cm.total_err_rate / 0.03), 0.25, 0.35);

    // Fully deterministic sort tie-breaking (permutation invariant)
    std::sort(sigs.begin(), sigs.end(), [](const SvSignature& a, const SvSignature& b) {
        if (a.type != b.type) return a.type < b.type;
        if (a.pos != b.pos) return a.pos < b.pos;
        if (a.svlen != b.svlen) return a.svlen < b.svlen;
        if (a.source != b.source) return a.source < b.source;
        return a.strand < b.strand;
    });

    struct Cluster {
        SvType type;
        std::vector<size_t> idxs;
        int64_t max_pos = 0;
        double sum_pos = 0.0, sum_len = 0.0;
    };
    std::vector<Cluster> clusters;
    for (size_t i = 0; i < sigs.size(); ++i) {
        const auto& s = sigs[i];
        int best_c = -1;
        double best_dist = 1e18;
        int abs_l = std::abs(s.svlen);
        double ptol = std::min(1200.0, std::max(pos_tol_base, 0.25 * abs_l));
        if (s.source == 2) ptol = std::max(ptol, cm.ins_mean + 2.0 * cm.ins_sd);

        for (int ci = static_cast<int>(clusters.size()) - 1; ci >= 0; --ci) {
            const auto& c = clusters[ci];
            if (c.type != s.type) break;
            if (s.pos - c.max_pos > 1500) break;
            double mean_p = c.sum_pos / c.idxs.size();
            double mean_l = c.sum_len / c.idxs.size();
            double dp = std::abs(static_cast<double>(s.pos) - mean_p);
            double dl = std::abs(static_cast<double>(s.svlen) - mean_l);
            double ltol = std::max(30.0, len_rel_tol * std::max(std::abs(mean_l), static_cast<double>(abs_l)));
            if (s.source == 2) ltol = std::max(ltol, 2.5 * cm.ins_sd);
            if (dp <= ptol && dl <= ltol && dp < best_dist) {
                best_dist = dp;
                best_c = ci;
            }
        }
        if (best_c >= 0) {
            auto& c = clusters[best_c];
            c.idxs.push_back(i);
            c.max_pos = std::max(c.max_pos, s.pos);
            c.sum_pos += s.pos;
            c.sum_len += s.svlen;
        } else {
            clusters.push_back({s.type, {i}, s.pos, static_cast<double>(s.pos), static_cast<double>(s.svlen)});
        }
    }

    auto emit_cluster = [&](SvType type, const std::vector<size_t>& idxs, int8_t forced_phase = 0) {
        // Deterministic std::map by read_id (ignore MAPQ=0 before choosing best signature per read)
        std::map<uint32_t, size_t> by_read;
        for (size_t idx : idxs) {
            const auto& cur = sigs[idx];
            if (cur.mapq == 0) continue;
            uint32_t rid = cur.read_id;
            auto it = by_read.find(rid);
            bool take = (it == by_read.end());
            if (!take) {
                const auto& prev = sigs[it->second];
                if (cur.source != prev.source) take = (cur.source < prev.source);
                else if (cur.mapq != prev.mapq) take = (cur.mapq > prev.mapq);
                else if (cur.strand != prev.strand) take = (cur.strand < prev.strand);
                else take = (cur.pos < prev.pos);
            }
            if (take) by_read[rid] = idx;
        }
        int sup = static_cast<int>(by_read.size());
        if (sup < 2) return;

        std::vector<int64_t> poss, ends;
        std::vector<int32_t> lens;
        std::vector<std::string> iseqs;
        std::map<int64_t, int> ps_votes;
        double w_bp_s0 = 0.0, w_bp_s1 = 0.0, w_pe_sig = 0.0, w_mq_sum = 0.0;
        int h0_sup = 0, h1_sup = 0;
        double sum_mq = 0.0;

        for (const auto& kv : by_read) {
            const auto& s = sigs[kv.second];
            double w_mq = 1.0 - std::pow(10.0, -0.1 * static_cast<double>(s.mapq));
            if (s.source <= 1) {
                poss.push_back(s.pos); ends.push_back(s.end); lens.push_back(s.svlen);
            }
            if (!s.ins_seq.empty()) iseqs.push_back(s.ins_seq);
            if (s.source == 2) { w_pe_sig += w_mq; }
            else if (s.strand == 0) w_bp_s0 += w_mq; else w_bp_s1 += w_mq;
            if (s.hap_p0 > 0.72f) h0_sup++;
            else if (s.hap_p0 < 0.28f) h1_sup++;
            if (s.read_id < read_ps_id.size() && read_ps_id[s.read_id] > 0) {
                ps_votes[read_ps_id[s.read_id]]++;
            }
            sum_mq += w_mq * s.mapq;
            w_mq_sum += w_mq;
        }
        sup = static_cast<int>(std::llround(w_bp_s0 + w_bp_s1 + w_pe_sig));
        if (sup < 2) return;
        int n_bp_sig = std::clamp(static_cast<int>(std::llround(w_bp_s0 + w_bp_s1)), 0, sup);
        int bp_s0 = std::clamp(static_cast<int>(std::llround(w_bp_s0)), 0, n_bp_sig);
        int bp_s1 = n_bp_sig - bp_s0;
        int n_pe_sig = sup - n_bp_sig;
        int s0_sup = bp_s0, s1_sup = bp_s1;
        if (n_pe_sig > 0) { s0_sup += n_pe_sig / 2; s1_sup += (n_pe_sig - n_pe_sig / 2); }
        bool pe_only = poss.empty();
        if (pe_only) {
            for (const auto& kv : by_read) {
                const auto& s = sigs[kv.second];
                poss.push_back(s.pos); ends.push_back(s.end); lens.push_back(s.svlen);
            }
            if (poss.empty()) return;
        }
        std::sort(poss.begin(), poss.end());
        std::sort(ends.begin(), ends.end());
        std::sort(lens.begin(), lens.end());
        // For PE-only DELs, left mates end UPSTREAM of the deletion breakpoint, so the 90th-percentile
        // left_end sits right at the true deletion start (rather than median which sits ~200 bp too far left)!
        int64_t pos0 = (pe_only && type == SvType::DEL)
            ? poss[static_cast<size_t>(0.90 * (poss.size() - 1))]
            : poss[poss.size() / 2];
        int32_t svlen = lens[lens.size() / 2];
        if (pe_only && cm.is_paired && type == SvType::DEL) {
            double del_thresh = std::max(cm.ins_p995, cm.ins_mean + 2.5 * cm.ins_sd);
            double mean_abs_l = 0.0;
            for (int32_t lv : lens) mean_abs_l += std::abs(lv);
            mean_abs_l /= std::max<size_t>(1, lens.size());
            int32_t debiased = debias_pe_del_len(cm.ins_mean + mean_abs_l, cm.ins_mean, cm.ins_sd, del_thresh);
            svlen = -std::max<int32_t>(50, debiased);
        }
        int abs_len = std::abs(svlen);
        if (abs_len < 50) return;

        int64_t end0 = (type == SvType::INS) ? pos0 : std::min<int64_t>(chrom_len - 1, pos0 + abs_len);
        if (pos0 < chunk_beg || pos0 >= chunk_beg + static_cast<int64_t>(chrom_ref.size()) - 2) return;

        int64_t rel_p = pos0 - chunk_beg;
        int dp_loc = 0;
        if (rel_p >= 0 && rel_p < static_cast<int64_t>(total_dp.size())) {
            int64_t w_lo = std::max<int64_t>(0, rel_p - 25);
            int64_t w_hi = std::min<int64_t>(static_cast<int64_t>(total_dp.size()) - 1, rel_p + 25);
            std::vector<int> dps;
            for (int64_t k = w_lo; k <= w_hi; k += 5) dps.push_back(total_dp[k]);
            std::sort(dps.begin(), dps.end());
            dp_loc = dps[dps.size() / 2];
        }
        int n_eff = std::max(sup, dp_loc);
        int n0 = std::max(s0_sup, n_eff / 2);
        int n1 = std::max(s1_sup, n_eff - (n_eff / 2));

        double mean_mq_sv = (w_mq_sum > 1e-6) ? (sum_mq / w_mq_sum) : 0.0;
        double e_mq_sv = std::pow(10.0, -0.1 * std::clamp(mean_mq_sv, 0.0, 60.0));
        double e_sv_bp = std::clamp(cm.eps_chim * 0.05 + 0.1 * e_mq_sv, 5e-5, 0.05);
        double kappa_sv_bp = std::clamp(500.0 / (1.0 + 30.0 * cm.total_err_rate), 120.0, 500.0);
        double e_sv_pe = std::clamp(cm.eps_pe_tail + 0.1 * e_mq_sv, 0.008, 0.12);
        double kappa_sv_pe = std::clamp(cm.kappa_pe_tail, 15.0, 120.0);
        bool strictly_pe_only = (n_bp_sig == 0 && n_pe_sig > 0);

        // Unified TWO-SIDED Disjoint Flank Depth Coupling (continuous across short base-level & long bin-level scales)
        double depth_lr_het = 0.0, depth_lr_hom = 0.0, depth_ratio = 1.0;
        if (enable_flow_kirchhoff && (type == SvType::DEL || type == SvType::DUP || type == SvType::INV)) {
            if (type == SvType::DEL) {
                if (abs_len >= 2 * cm.depth_bin_size) {
                    depth_lr_het = flank_depth_copy_loglr(bin_starts, chunk_beg, cm.depth_bin_size, pos0, end0, 0.50, cm.phi_depth, depth_ratio);
                    depth_lr_hom = flank_depth_copy_loglr(bin_starts, chunk_beg, cm.depth_bin_size, pos0, end0, 0.05, cm.phi_depth, depth_ratio);
                } else {
                    depth_ratio = base_level_del_depth_ratio(total_dp, chunk_beg, pos0, end0);
                    depth_lr_het = base_level_del_copy_loglr(depth_ratio, 0.50, cm.phi_depth, std::max<double>(10.0, dp_loc));
                    depth_lr_hom = base_level_del_copy_loglr(depth_ratio, 0.05, cm.phi_depth, std::max<double>(10.0, dp_loc));
                }
            } else if (type == SvType::DUP) {
                depth_lr_het = flank_depth_copy_loglr(bin_starts, chunk_beg, cm.depth_bin_size, pos0, end0, 1.50, cm.phi_depth, depth_ratio);
                depth_lr_hom = flank_depth_copy_loglr(bin_starts, chunk_beg, cm.depth_bin_size, pos0, end0, 2.00, cm.phi_depth, depth_ratio);
            } else if (type == SvType::INV) {
                double tmp = 1.0;
                flank_depth_copy_loglr(bin_starts, chunk_beg, cm.depth_bin_size, pos0, end0, 1.0, cm.phi_depth, tmp);
                depth_ratio = tmp;
            }
        }

        double alt_err_hom = std::clamp(0.10 + 15.0 / std::max(100.0, cm.mean_rlen), 0.10, 0.22);
        CavityCounts sv_cav;
        if (enable_cavity_split && (h0_sup + h1_sup) >= 6) {
            sv_cav.a0 = h0_sup; sv_cav.t0 = std::max(h0_sup, n_eff / 2);
            sv_cav.a1 = h1_sup; sv_cav.t1 = std::max(h1_sup, n_eff - n_eff / 2);
            sv_cav.log_cav_het = cavity_exchangeability_log_bf(sv_cav.a0, sv_cav.t0, sv_cav.a1, sv_cav.t1, false);
        }
        // Independent per-channel evidence scoring: strictly monotone in both BP and PE support!
        int pe_s0 = (n_bp_sig == 0) ? s0_sup : (n_pe_sig / 2);
        int pe_s1 = (n_bp_sig == 0) ? s1_sup : (n_pe_sig - pe_s0);
        AlleleScore sc_bp = (n_bp_sig > 0) ? score_biallelic_locus(
            bp_s0, n0, bp_s1, n1, e_sv_bp, kappa_sv_bp, e_sv_bp, kappa_sv_bp,
            cm.log_pi_art_ratio, 0.0, 0.0, sv_cav, alt_err_hom, false, 0.02, false, cm.k_het_emp, cm.k_hom_emp, 7.0, chrom_ploidy
        ) : AlleleScore{};
        AlleleScore sc_pe = (n_pe_sig > 0) ? score_biallelic_locus(
            pe_s0, n0, pe_s1, n1, e_sv_pe, kappa_sv_pe, e_sv_pe, kappa_sv_pe,
            cm.log_pi_art_ratio, 0.0, 0.0, (n_bp_sig == 0 ? sv_cav : CavityCounts{}), alt_err_hom, false, 0.02, false, kappa_sv_pe, kappa_sv_pe, 7.0, chrom_ploidy
        ) : AlleleScore{};
        AlleleScore sc = (n_bp_sig > 0 && (n_pe_sig == 0 || sc_bp.log_bf_net >= sc_pe.log_bf_net)) ? sc_bp : sc_pe;
        double bf_bp = (n_bp_sig > 0) ? sc_bp.log_bf_net : 0.0;
        double bf_pe = (n_pe_sig > 0) ? sc_pe.log_bf_net : 0.0;
        if (bf_bp > 0.0 || bf_pe > 0.0) {
            sc.log_bf_net = std::max(0.0, bf_bp) + std::max(0.0, bf_pe);
            if (n_bp_sig > 0 && n_pe_sig > 0) {
                sc.ll_01 = sc.ll_00 + std::max(0.0, sc_bp.ll_01 - sc_bp.ll_00) + std::max(0.0, sc_pe.ll_01 - sc_pe.ll_00);
                sc.ll_11 = sc.ll_00 + std::max(0.0, sc_bp.ll_11 - sc_bp.ll_00) + std::max(0.0, sc_pe.ll_11 - sc_pe.ll_00);
            }
        } else {
            sc.log_bf_net = std::max(n_bp_sig > 0 ? bf_bp : -1e9, n_pe_sig > 0 ? bf_pe : -1e9);
        }

        // Exact two-sided re-marginalization with Kirchhoff depth evidence!
        double ll_01_tot = (chrom_ploidy == 1) ? -1e30 : (sc.ll_01 + depth_lr_het);
        double ll_11_tot = sc.ll_11 + depth_lr_hom;
        double ll_dip_depth = (chrom_ploidy == 1) ? ll_11_tot : (log_sum_exp(ll_01_tot, ll_11_tot) - std::log(2.0));
        double ll_dip_base = (chrom_ploidy == 1) ? sc.ll_11 : (log_sum_exp(sc.ll_01, sc.ll_11) - std::log(2.0));
        double depth_delta = ll_dip_depth - ll_dip_base;
        double log_bf_tot = sc.log_bf_net + depth_delta;

        // Single unified continuous SV acceptance: depth-coupled log-BF directly integrates two-sided depth LLR!
        if (sup < 3 || log_bf_tot < 6.5) return;

        int64_t best_ps = -1;
        int best_ps_cnt = 0;
        for (const auto& kv : ps_votes) {
            if (kv.second > best_ps_cnt) { best_ps_cnt = kv.second; best_ps = kv.first; }
        }
        int8_t ph = forced_phase;
        if (enable_cavity_split && best_ps > 0 && (h0_sup + h1_sup) >= 4) {
            if (h0_sup >= 3 && h1_sup == 0) ph = +1;
            else if (h1_sup >= 3 && h0_sup == 0) ph = -1;
        }
        // Fold single-haplotype phasing evidence directly into ll_01_tot BEFORE selecting best_gt & PL (guarantees PL[GT] == 0!)
        if ((ph != 0 && depth_ratio > 0.25) || forced_phase != 0) {
            int single_hap_sup = std::max(h0_sup, h1_sup);
            ll_01_tot += std::max(0.0, single_hap_sup * std::log(2.0));
        }
        if (best_ps <= 0) ph = 0; // Never emit phased GT without a valid PS block!

        if (chrom_ploidy == 1) { ph = 0; ll_01_tot = -1e30; }
        double g0 = sc.ll_00, g1 = ll_01_tot, g2 = ll_11_tot;
        int best_gt = (chrom_ploidy == 1 || g2 > g1) ? 2 : 1;
        // Guarantee best_gt strictly matches minimum PL (g0 never wins since log_bf_tot >= 6.5)
        if (g0 > std::max(g1, g2)) return;
        double gmax = std::max({g0, g1, g2});
        auto to_pl = [&](double g) {
            return std::clamp(static_cast<int>(std::llround(-10.0 * (g - gmax) / std::log(10.0))), 0, 999);
        };
        std::array<int, 3> pl = {to_pl(g0), to_pl(g1), to_pl(g2)};
        int gq = 0;
        if (chrom_ploidy == 1) {
            gq = std::clamp(pl[0], 0, 99);
        } else {
            auto spl = pl; std::sort(spl.begin(), spl.end());
            gq = std::clamp(spl[1], 0, 99);
        }

        SvCall vc;
        vc.type = type;
        vc.pos0 = pos0;
        vc.end0 = end0;
        int32_t eff_len = (type == SvType::INS) ? abs_len : static_cast<int32_t>(std::max<int64_t>(1, end0 - pos0));
        vc.svlen = (type == SvType::DEL) ? -eff_len : eff_len;
        vc.support = sup;
        vc.ref_dp = std::max(0, n_eff - sup);
        vc.s0_sup = s0_sup;
        vc.s1_sup = s1_sup;
        vc.gt = best_gt;
        vc.phase = ph;
        vc.ps_id = (ph != 0) ? best_ps : -1;
        vc.pl = pl;
        vc.gq = gq;
        vc.log_bf_net = log_bf_tot;
        vc.depth_ratio = depth_ratio;
        vc.kirchhoff_coupled = (std::abs(depth_delta) > 1.0);
        vc.is_pe_only = strictly_pe_only;

        char anchor_b = std::toupper(static_cast<unsigned char>(chrom_ref[pos0 - chunk_beg]));
        if (base2idx(anchor_b) < 0) anchor_b = 'N';
        if (type == SvType::DEL && abs_len <= 25000 && (pos0 - chunk_beg + 1 + abs_len) <= static_cast<int64_t>(chrom_ref.size())) {
            vc.ref_allele = chrom_ref.substr(pos0 - chunk_beg, abs_len + 1);
            for (char& c : vc.ref_allele) {
                c = std::toupper(static_cast<unsigned char>(c));
                if (base2idx(c) < 0) c = 'N';
            }
            vc.alt_allele = std::string(1, anchor_b);
            left_normalize_allele(chrom_ref, chunk_beg, vc.pos0, vc.ref_allele, vc.alt_allele);
            vc.end0 = std::min<int64_t>(chrom_len - 1, vc.pos0 + static_cast<int64_t>(vc.ref_allele.size()) - 1);
        } else if (type == SvType::INS && !iseqs.empty() && abs_len <= 25000) {
            std::string cons = consensus_insertion_seq(iseqs);
            if (static_cast<int>(cons.size()) >= 50) {
                vc.ref_allele = std::string(1, anchor_b);
                vc.alt_allele = std::string(1, anchor_b) + cons;
                vc.svlen = static_cast<int32_t>(cons.size());
                left_normalize_allele(chrom_ref, chunk_beg, vc.pos0, vc.ref_allele, vc.alt_allele);
                vc.end0 = vc.pos0;
            } else {
                vc.ref_allele = std::string(1, anchor_b);
                vc.alt_allele = "<INS>";
            }
        } else {
            vc.ref_allele = std::string(1, anchor_b);
            vc.alt_allele = std::string("<") + svtype_str(type) + ">";
        }
        calls.push_back(std::move(vc));
    };

    for (const auto& c : clusters) {
        if (enable_cavity_split && (c.type == SvType::INS || c.type == SvType::DEL) && c.idxs.size() >= 6) {
            std::vector<size_t> h0_idx, h1_idx;
            std::vector<int> h0_lens, h1_lens;
            for (size_t idx : c.idxs) {
                if (sigs[idx].hap_p0 > 0.72f) { h0_idx.push_back(idx); h0_lens.push_back(std::abs(sigs[idx].svlen)); }
                else if (sigs[idx].hap_p0 < 0.28f) { h1_idx.push_back(idx); h1_lens.push_back(std::abs(sigs[idx].svlen)); }
            }
            if (h0_idx.size() >= 3 && h1_idx.size() >= 3) {
                std::sort(h0_lens.begin(), h0_lens.end());
                std::sort(h1_lens.begin(), h1_lens.end());
                int m0 = h0_lens[h0_lens.size() / 2];
                int m1 = h1_lens[h1_lens.size() / 2];
                if (std::abs(m0 - m1) >= std::max(20, static_cast<int>(0.15 * std::max(m0, m1)))) {
                    emit_cluster(c.type, h0_idx, +1);
                    emit_cluster(c.type, h1_idx, -1);
                    continue;
                }
            } else if (c.idxs.size() >= 10) {
                // Unphased tight bimodal length split (compound-het VNTR alleles separated by >= 25%)
                std::vector<std::pair<int, size_t>> sl;
                for (size_t idx : c.idxs) sl.push_back({std::abs(sigs[idx].svlen), idx});
                std::sort(sl.begin(), sl.end());
                size_t best_k = 0; int best_gap = 0;
                for (size_t k = 4; k + 4 <= sl.size(); ++k) {
                    int gap = sl[k].first - sl[k - 1].first;
                    if (gap > best_gap) { best_gap = gap; best_k = k; }
                }
                if (best_k >= 4) {
                    int m0 = sl[best_k / 2].first;
                    int m1 = sl[best_k + (sl.size() - best_k) / 2].first;
                    if (best_gap >= std::max(25, static_cast<int>(0.22 * m1)) &&
                        (m1 - m0) >= std::max(30, static_cast<int>(0.25 * m1))) {
                        std::vector<size_t> g0, g1;
                        for (size_t k = 0; k < best_k; ++k) g0.push_back(sl[k].second);
                        for (size_t k = best_k; k < sl.size(); ++k) g1.push_back(sl[k].second);
                        emit_cluster(c.type, g0, 0);
                        emit_cluster(c.type, g1, 0);
                        continue;
                    }
                }
            }
        }
        emit_cluster(c.type, c.idxs, 0);
    }

    std::sort(calls.begin(), calls.end(), [](const SvCall& a, const SvCall& b) {
        if (a.pos0 != b.pos0) return a.pos0 < b.pos0;
        return a.log_bf_net > b.log_bf_net;
    });
    std::vector<SvCall> dedup;
    for (auto& c : calls) {
        bool dup = false;
        for (auto& prev : dedup) {
            int64_t dp_sv = std::abs(prev.pos0 - c.pos0);
            int dl_sv = std::abs(std::abs(prev.svlen) - std::abs(c.svlen));
            if (prev.type == c.type && prev.type != SvType::INS && (prev.is_pe_only != c.is_pe_only)) {
                int64_t ov = std::min(prev.end0, c.end0) - std::max(prev.pos0, c.pos0);
                int64_t min_l = std::max<int64_t>(1, std::min(prev.end0 - prev.pos0, c.end0 - c.pos0));
                if (ov >= min_l / 2) {
                    if (c.log_bf_net > prev.log_bf_net) prev = c;
                    dup = true; break;
                }
            }
            int max_l_sv = std::max(std::abs(prev.svlen), std::abs(c.svlen));
            bool close_dup = (dp_sv <= 100 && dl_sv <= std::max(40, static_cast<int>(0.30 * max_l_sv))) ||
                             (dp_sv <= 220 && dl_sv <= std::max(25, static_cast<int>(0.15 * max_l_sv)));
            if (prev.type == c.type && close_dup &&
                (prev.phase == 0 || c.phase == 0 || prev.phase == c.phase)) {
                dup = true;
                break;
            }
        }
        if (!dup) dedup.push_back(std::move(c));
    }
    return dedup;
}

} // namespace chiasm
