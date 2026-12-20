#pragma once
// CHIASM: Joint Assembly + Read-Backed Unified Multi-Sample Phased Variant Caller
// Unifies SNPs, MNVs, small indels (1-49 bp), large indels & SVs (>=50 bp: INS/DEL/INV/DUP/BND)
// across 0 (Proband-only), 1 (Duo), or 2 (Full Trio) parents into ONE standards-compliant
// phased multi-sample VCF v4.3 (.vcf or natively BGZF-compressed .vcf.gz + .tbi via htslib).

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <exception>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <numeric>
#ifdef _OPENMP
#include <omp.h>
#else
#ifndef CHIASM_OMP_FALLBACK_DEFINED
#define CHIASM_OMP_FALLBACK_DEFINED
#include <chrono>
static inline double omp_get_wtime() {
    using clk = std::chrono::steady_clock;
    return std::chrono::duration<double>(clk::now().time_since_epoch()).count();
}
static inline int omp_get_max_threads() { return 1; }
static inline int omp_get_thread_num() { return 0; }
#endif
#endif
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

#include <htslib/bgzf.h>
#include <htslib/faidx.h>
#include <htslib/sam.h>
#include <htslib/tbx.h>

#include "caller.hpp"
#include "chiasm_version.hpp"
#include "native_align.hpp"

namespace chiasm {

struct TrioJointConfig {
    std::string ref_path;
    std::string hap1_bam;
    std::string hap2_bam;
    std::string proband_bam;
    std::string maternal_bam;
    std::string paternal_bam;
    std::string out_vcf;
    std::string region;
    std::string proband_name = "PROBAND";
    std::string maternal_name = "MATERNAL";
    std::string paternal_name = "PATERNAL";
    bool assembly_is_trio_binned = false;
    int threads = 8;
    bool verbose = true;
};

struct TrioJointSummary {
    int n_total_calls = 0;
    int n_snp = 0;
    int n_mnv = 0;
    int n_indel = 0;
    int n_sv = 0;
    int n_asm_and_read = 0;
    int n_asm_only = 0;
    int n_read_only = 0;
    int n_paternal = 0;
    int n_maternal = 0;
    int n_both = 0;
    int n_denovo = 0;
    int n_mendelian_violation = 0;
    int n_untransmitted = 0;
    double elapsed_s = 0.0;
};

namespace trio_detail {

struct BgzfCloser { void operator()(BGZF* g) const { if (g) bgzf_close(g); } };
using BgzfPtr = std::unique_ptr<BGZF, BgzfCloser>;

struct CovInterval {
    int64_t beg;
    int64_t end;
    int64_t block_id;
};

// Exact O(log N + k) chromosome-scale haplotype interval coverage map using prefix-max end bounds
struct HapCovMap {
    struct TidEntry {
        std::vector<CovInterval> ivs;
        std::vector<int64_t> prefix_max_end;
    };
    std::map<int, TidEntry> per_tid;

    void add(int tid, int64_t beg, int64_t end, int64_t block_id) {
        per_tid[tid].ivs.push_back({beg, end, block_id});
    }

    void finalize() {
        for (auto& kv : per_tid) {
            auto& v = kv.second.ivs;
            std::sort(v.begin(), v.end(), [](const CovInterval& a, const CovInterval& b) {
                if (a.beg != b.beg) return a.beg < b.beg;
                return a.end > b.end;
            });
            auto& pmax = kv.second.prefix_max_end;
            pmax.resize(v.size());
            int64_t m = -1;
            for (size_t i = 0; i < v.size(); ++i) {
                m = std::max(m, v[i].end);
                pmax[i] = m;
            }
        }
    }

    std::pair<int, int64_t> query(int tid, int64_t pos0) const {
        auto it = per_tid.find(tid);
        if (it == per_tid.end() || it->second.ivs.empty()) return {0, -1};
        const auto& v = it->second.ivs;
        const auto& pmax = it->second.prefix_max_end;
        auto ub = std::upper_bound(v.begin(), v.end(), pos0, [](int64_t p, const CovInterval& iv) {
            return p < iv.beg;
        });
        size_t idx = (size_t)(ub - v.begin());
        int cnt = 0;
        int64_t bid = -1;
        while (idx > 0) {
            --idx;
            // Sound early stop: no interval at <= idx reaches past pos0
            if (pmax[idx] <= pos0) break;
            if (v[idx].end > pos0) {
                ++cnt;
                if (bid < 0) bid = v[idx].block_id;
            }
        }
        return {cnt, bid};
    }
};

struct RawVariant {
    int tid = 0;
    std::string chrom;
    int64_t pos0 = 0;
    std::string ref;
    std::string alt;
    std::string vt = "SNP";
    std::string svtype;
    int32_t svlen = 0;
    int64_t end0 = 0; // 0-based exclusive end coordinate (VCF END = end0)
    bool is_sv = false;

    bool asm_h1 = false;
    bool asm_h2 = false;
    int asm_cov_h1 = 0;
    int asm_cov_h2 = 0;
    int64_t asm_ps_id = -1;
    int64_t asm_ps_h1 = -1;
    int64_t asm_ps_h2 = -1;

    bool from_proband_read = false;
    bool from_parent_read = false;
    double read_log_bf = 0.0;
    int8_t read_phase = 0;
    int64_t read_ps_id = -1;
};

static inline void left_normalize_variant(
    const std::string& rseq,
    int64_t& pos0,
    std::string& ref,
    std::string& alt
) {
    if (ref.empty() || alt.empty() || ref == alt) return;
    if (alt[0] == '<') return;
    while (ref.size() > 1 && alt.size() > 1 && ref.back() == alt.back()) {
        ref.pop_back();
        alt.pop_back();
    }
    if (ref.size() != alt.size()) {
        while (pos0 > 0) {
            if (ref.back() == alt.back()) {
                ref.pop_back();
                alt.pop_back();
                if (ref.empty() || alt.empty()) {
                    --pos0;
                    char b = rseq[(size_t)pos0];
                    ref.insert(ref.begin(), b);
                    alt.insert(alt.begin(), b);
                }
            } else {
                break;
            }
        }
    }
    while (ref.size() > 1 && alt.size() > 1 && ref.front() == alt.front()) {
        ref.erase(ref.begin());
        alt.erase(alt.begin());
        ++pos0;
    }
}

static inline std::string classify_vt(const std::string& ref, const std::string& alt, bool& is_sv, std::string& svtype, int32_t& svlen) {
    if (!alt.empty() && alt[0] == '<') {
        is_sv = true;
        return "SV";
    }
    int32_t diff = (int32_t)alt.size() - (int32_t)ref.size();
    svlen = diff;
    if (std::abs(diff) >= 50) {
        is_sv = true;
        svtype = (diff > 0) ? "INS" : "DEL";
        return "SV";
    }
    is_sv = false;
    svtype.clear();
    if (ref.size() == 1 && alt.size() == 1) return "SNP";
    if (ref.size() == alt.size()) return "MNV";
    return "INDEL";
}

// Uses chiasm::local_tandem_repeat_len directly from channel.hpp (identical convention to caller.hpp:638).

static inline bool is_pure_hp_indel(const std::string& rseq, int64_t pos0, const std::string& ref, const std::string& alt) {
    if (alt.empty() || alt[0] == '<' || ref.size() == alt.size()) return false;
    const std::string& diff_str = (alt.size() > ref.size()) ? alt : ref;
    if (diff_str.size() < 2) return false;
    char b = diff_str[1];
    for (size_t k = 2; k < diff_str.size(); ++k) if (diff_str[k] != b) return false;
    // Check that the repeated base matches the adjacent homopolymer run in reference
    int64_t p = pos0 + 1;
    int run = 0;
    while (p < (int64_t)rseq.size() && rseq[(size_t)p] == b && run < 20) { ++p; ++run; }
    return run >= 2;
}

// Parse SA:Z supplementary alignments of an assembly contig for split-contig <INV> and <DUP> SVs
// Uses FASTA rtid, breakpoint disjunction (works on arbitrarily long contigs!), and VCF padding-base POS.
struct RegionFilter {
    bool active = false;
    int tid = -1;
    int64_t beg = 0;
    int64_t end = INT64_MAX;
    bool contains(int t, int64_t pos0) const {
        return !active || (t == tid && pos0 >= beg && pos0 < end);
    }
};

static inline void extract_split_contig_svs(
    const bam1_t* b,
    const bam_hdr_t* hdr,
    int rtid,
    const std::string& rseq,
    int hap_idx,
    int64_t block_id,
    const RegionFilter& reg_flt,
    std::vector<RawVariant>& out
) {
    if (b->core.flag & (BAM_FSUPPLEMENTARY | BAM_FSECONDARY | BAM_FUNMAP)) return;
    if (b->core.qual < 20) return;
    uint8_t* sa_aux = bam_aux_get(b, "SA");
    if (!sa_aux) return;
    const char* sa_str = bam_aux2Z(sa_aux);
    if (!sa_str || !*sa_str) return;

    std::string chrom = hdr->target_name[b->core.tid];
    int64_t p_beg = b->core.pos;
    int64_t p_end = bam_endpos(b);
    bool p_rev = (b->core.flag & BAM_FREVERSE) != 0;

    std::stringstream ss(sa_str);
    std::string item;
    while (std::getline(ss, item, ';')) {
        if (item.empty()) continue;
        std::vector<std::string> f;
        std::stringstream is(item);
        std::string tok;
        while (std::getline(is, tok, ',')) f.push_back(tok);
        if (f.size() < 5 || f[0] != chrom) continue;
        if (std::atoi(f[4].c_str()) < 20) continue;
        int64_t s_beg = std::atoll(f[1].c_str()) - 1;
        bool s_rev = (f[2] == "-");
        int64_t s_rlen = 0, num = 0;
        for (char ch : f[3]) {
            if (ch >= '0' && ch <= '9') num = num * 10 + (ch - '0');
            else {
                if (ch == 'M' || ch == 'D' || ch == 'N' || ch == '=' || ch == 'X') s_rlen += num;
                num = 0;
            }
        }
        int64_t s_end = s_beg + s_rlen;
        if (s_rlen < 500) continue;

        if (s_rev != p_rev) {
            // Breakpoint adjacency (disjunction works cleanly on megabase contigs!)
            bool adj = (std::abs(s_beg - p_end) <= 500000 || std::abs(s_end - p_beg) <= 500000 ||
                        (s_beg >= p_beg - 500000 && s_end <= p_end + 500000));
            int64_t inv_beg = std::min(s_beg, s_end);
            int64_t inv_end = std::max(s_beg, s_end);
            int64_t inv_len = inv_end - inv_beg;
            int64_t pad_pos = std::max<int64_t>(0, inv_beg - 1);
            if (adj && inv_len >= 50 && inv_len <= 500000 && pad_pos < (int64_t)rseq.size() && reg_flt.contains(rtid, pad_pos)) {
                RawVariant rv;
                rv.tid = rtid; rv.chrom = chrom;
                rv.pos0 = pad_pos;
                rv.ref = std::string(1, rseq[(size_t)pad_pos]);
                rv.alt = "<INV>";
                rv.vt = "SV"; rv.svtype = "INV";
                rv.svlen = (int32_t)inv_len;
                rv.end0 = inv_end;
                rv.is_sv = true;
                if (hap_idx == 0) rv.asm_h1 = true; else rv.asm_h2 = true;
                rv.asm_ps_id = block_id;
                out.push_back(std::move(rv));
            }
        } else {
            int64_t ov_beg = std::max(p_beg, s_beg);
            int64_t ov_end = std::min(p_end, s_end);
            int64_t ov_len = ov_end - ov_beg;
            int64_t pad_pos = std::max<int64_t>(0, ov_beg - 1);
            if (ov_len >= 50 && ov_len <= 500000 && pad_pos < (int64_t)rseq.size() && reg_flt.contains(rtid, pad_pos)) {
                RawVariant rv;
                rv.tid = rtid; rv.chrom = chrom;
                rv.pos0 = pad_pos;
                rv.ref = std::string(1, rseq[(size_t)pad_pos]);
                rv.alt = "<DUP>";
                rv.vt = "SV"; rv.svtype = "DUP";
                rv.svlen = (int32_t)ov_len;
                rv.end0 = ov_end;
                rv.is_sv = true;
                if (hap_idx == 0) rv.asm_h1 = true; else rv.asm_h2 = true;
                rv.asm_ps_id = block_id;
                out.push_back(std::move(rv));
            }
        }
    }
}



static inline void extract_hap_bam_variants(
    const std::string& hap_bam,
    const std::string& ref_path,
    int hap_idx,
    const std::map<std::string, int>& ref_tid_map,
    const std::vector<std::string>& ref_seqs,
    const RegionFilter& reg_flt,
    HapCovMap& cov_map,
    std::vector<RawVariant>& vars_out
) {
    if (hap_bam.empty()) return;
    SamFilePtr fp = open_alignment_file(hap_bam, ref_path);
    BamHdrPtr hdr(sam_hdr_read(fp.get()));
    if (!hdr) throw std::runtime_error("Cannot read haplotype BAM header: " + hap_bam);

    Bam1Ptr b(bam_init1());
    std::vector<Bam1Ptr> recs;
    std::unordered_map<std::string, int64_t> qname_ps;
    int64_t next_ps = 1;
    int rc = 0;
    while ((rc = sam_read1(fp.get(), hdr.get(), b.get())) >= 0) {
        if (b->core.flag & (BAM_FUNMAP | BAM_FSECONDARY)) continue;
        if (b->core.qual < 20 || b->core.tid < 0) continue;
        std::string cname = hdr->target_name[b->core.tid];
        auto it = ref_tid_map.find(cname);
        if (it == ref_tid_map.end()) continue;
        int rtid = it->second;
        int64_t rbeg = b->core.pos;
        int64_t rend = bam_endpos(b.get());
        if (rend <= rbeg + 100) continue;
        std::string qn = bam_get_qname(b.get());
        auto pit = qname_ps.find(qn);
        int64_t ps_id = (pit == qname_ps.end()) ? (next_ps++) : pit->second;
        if (pit == qname_ps.end()) qname_ps[qn] = ps_id;
        cov_map.add(rtid, rbeg, rend, ps_id);
        recs.emplace_back(bam_dup1(b.get()));
    }
    if (rc < -1) throw std::runtime_error("Corrupt or truncated haplotype BAM: " + hap_bam);
    cov_map.finalize();

    for (const auto& r : recs) {
        std::string cname = hdr->target_name[r->core.tid];
        int rtid = ref_tid_map.at(cname);
        const std::string& rseq = ref_seqs[(size_t)rtid];
        int64_t rlen = (int64_t)rseq.size();
        int64_t ps_id = qname_ps[bam_get_qname(r.get())];

        extract_split_contig_svs(r.get(), hdr.get(), rtid, rseq, hap_idx, ps_id, reg_flt, vars_out);

        // Skip short supplementary contig alignments for small-variant extraction
        if (r->core.flag & BAM_FSUPPLEMENTARY) {
            int64_t rspan = bam_endpos(r.get()) - r->core.pos;
            if (rspan < 5000) continue;
        }

        uint32_t* cigar = bam_get_cigar(r.get());
        uint32_t n_cig = r->core.n_cigar;
        uint8_t* bseq = bam_get_seq(r.get());
        int64_t rp = r->core.pos;
        int64_t qp = 0;

        for (uint32_t ci = 0; ci < n_cig; ++ci) {
            uint32_t op = bam_cigar_op(cigar[ci]);
            uint32_t len = bam_cigar_oplen(cigar[ci]);
            if (op == BAM_CSOFT_CLIP) { qp += len; continue; }
            if (op == BAM_CHARD_CLIP || op == BAM_CPAD) continue;
            if (op == BAM_CREF_SKIP) { rp += len; continue; }

            if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                for (uint32_t k = 0; k < len; ++k) {
                    if (rp + k >= rlen || qp + k >= r->core.l_qseq) break;
                    char rb = rseq[(size_t)(rp + k)];
                    char qb = seq_nt16_str[bam_seqi(bseq, (int)(qp + k))];
                    if (rb == qb || rb == 'N' || qb == 'N') continue;
                    int64_t vpos = rp + k;
                    if (!reg_flt.contains(rtid, vpos)) continue;
                    if (cov_map.query(rtid, vpos).first != 1) continue;
                    RawVariant rv;
                    rv.tid = rtid; rv.chrom = cname;
                    rv.pos0 = vpos;
                    rv.ref = std::string(1, rb);
                    rv.alt = std::string(1, qb);
                    rv.vt = "SNP";
                    rv.end0 = vpos + 1;
                    if (hap_idx == 0) rv.asm_h1 = true; else rv.asm_h2 = true;
                    rv.asm_ps_id = ps_id;
                    vars_out.push_back(std::move(rv));
                }
                rp += len;
                qp += len;
            } else if (op == BAM_CINS) {
                if (rp > 0 && rp < rlen && reg_flt.contains(rtid, rp - 1) && cov_map.query(rtid, rp - 1).first == 1) {
                    int64_t vpos = rp - 1;
                    char anchor = rseq[(size_t)vpos];
                    if (anchor != 'N') {
                        std::string ins_seq;
                        ins_seq.reserve(len + 1);
                        ins_seq.push_back(anchor);
                        bool has_n = false;
                        for (uint32_t k = 0; k < len && qp + k < r->core.l_qseq; ++k) {
                            char qb = seq_nt16_str[bam_seqi(bseq, (int)(qp + k))];
                            if (qb == 'N') has_n = true;
                            ins_seq.push_back(qb);
                        }
                        if (!has_n && ins_seq.size() == len + 1) {
                            RawVariant rv;
                            rv.tid = rtid; rv.chrom = cname;
                            rv.pos0 = vpos;
                            rv.ref = std::string(1, anchor);
                            rv.alt = std::move(ins_seq);
                            left_normalize_variant(rseq, rv.pos0, rv.ref, rv.alt);
                            rv.vt = classify_vt(rv.ref, rv.alt, rv.is_sv, rv.svtype, rv.svlen);
                            rv.end0 = rv.pos0 + (int64_t)rv.ref.size();
                            if (hap_idx == 0) rv.asm_h1 = true; else rv.asm_h2 = true;
                            rv.asm_ps_id = ps_id;
                            vars_out.push_back(std::move(rv));
                        }
                    }
                }
                qp += len;
            } else if (op == BAM_CDEL) {
                if (rp > 0 && rp + len <= rlen && reg_flt.contains(rtid, rp - 1) && cov_map.query(rtid, rp - 1).first == 1) {
                    int64_t vpos = rp - 1;
                    char anchor = rseq[(size_t)vpos];
                    if (anchor != 'N') {
                        std::string del_ref = rseq.substr((size_t)vpos, (size_t)(len + 1));
                        if (del_ref.find('N') == std::string::npos) {
                            RawVariant rv;
                            rv.tid = rtid; rv.chrom = cname;
                            rv.pos0 = vpos;
                            rv.ref = std::move(del_ref);
                            rv.alt = std::string(1, anchor);
                            left_normalize_variant(rseq, rv.pos0, rv.ref, rv.alt);
                            rv.vt = classify_vt(rv.ref, rv.alt, rv.is_sv, rv.svtype, rv.svlen);
                            rv.end0 = rv.pos0 + (int64_t)rv.ref.size();
                            if (hap_idx == 0) rv.asm_h1 = true; else rv.asm_h2 = true;
                            rv.asm_ps_id = ps_id;
                            vars_out.push_back(std::move(rv));
                        }
                    }
                }
                rp += len;
            }
        }
    }
}

struct SampleGL {
    int dp = 0;
    int ad_ref = 0;
    int ad_alt = 0;
    int s0_alt = 0;
    int s1_alt = 0;
    std::array<double, 3> ll = {0.0, 0.0, 0.0}; // Normalized Beta-Binomial log P(D | 0/0, 0/1, 1/1)
    double log_bf_net = 0.0;
};

static inline std::vector<SampleGL> genotype_candidates_on_bam(
    const std::string& bam_path,
    const std::string& ref_path,
    const ChannelModel& cm,
    const std::vector<RawVariant>& cands,
    const std::vector<std::string>& ref_seqs,
    [[maybe_unused]] int threads
) {
    const size_t Nc = cands.size();
    std::vector<SampleGL> out(Nc);
    if (bam_path.empty() || Nc == 0) return out;

    struct GenChunk {
        int tid;
        std::string chrom;
        size_t i_beg, i_end;
        int64_t r_beg, r_end;
    };
    std::vector<GenChunk> chunks;
    size_t i = 0;
    while (i < Nc) {
        int tid = cands[i].tid;
        int64_t start_p = cands[i].pos0;
        size_t j = i;
        int64_t max_p = cands[i].end0;
        while (j < Nc && cands[j].tid == tid && cands[j].pos0 - start_p <= 250000) {
            max_p = std::max(max_p, cands[j].end0);
            ++j;
        }
        chunks.push_back({tid, cands[i].chrom, i, j, std::max<int64_t>(0, start_p - 500), max_p + 500});
        i = j;
    }

    std::exception_ptr worker_exc = nullptr;
    std::atomic<bool> worker_failed{false};
    #pragma omp parallel for num_threads(std::max(1, threads)) schedule(dynamic, 1)
    for (size_t ci = 0; ci < chunks.size(); ++ci) {
        if (worker_failed.load(std::memory_order_relaxed)) continue;
        try {
            const auto& ch = chunks[ci];
            SamFilePtr fp = open_alignment_file(bam_path, ref_path);
            BamHdrPtr hdr(sam_hdr_read(fp.get()));
            HtsIdxPtr idx(sam_index_load(fp.get(), bam_path.c_str()));
            if (!hdr || !idx) throw std::runtime_error("Cannot open BAM/index for genotyping: " + bam_path);
            int btid = bam_name2id(hdr.get(), ch.chrom.c_str());
            if (btid < 0) continue;

            struct LocalRead {
                int64_t pos, end;
                uint8_t strand, mapq;
                bool is_supp;
                std::string seq;
                std::vector<uint8_t> qual;
                std::vector<uint32_t> cigar;
                std::string sa_tag;
                CigarIndex cidx;
            };
            std::vector<LocalRead> lreads;
            HtsItrPtr it(sam_itr_queryi(idx.get(), btid, ch.r_beg, ch.r_end));
            Bam1Ptr b(bam_init1());
            int rc = 0;
            while (it && (rc = sam_itr_next(fp.get(), it.get(), b.get())) >= 0) {
                if (b->core.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FDUP | BAM_FQCFAIL)) continue;
                if (b->core.qual < 10) continue;
                LocalRead lr;
                lr.pos = b->core.pos;
                lr.end = bam_endpos(b.get());
                lr.strand = (b->core.flag & BAM_FREVERSE) ? 1 : 0;
                lr.mapq = b->core.qual;
                lr.is_supp = (b->core.flag & BAM_FSUPPLEMENTARY) != 0;
                int32_t ql = b->core.l_qseq;
                lr.seq.resize((size_t)ql);
                lr.qual.resize((size_t)ql, 30);
                uint8_t* bs = bam_get_seq(b.get());
                uint8_t* bq = bam_get_qual(b.get());
                for (int32_t k = 0; k < ql; ++k) {
                    lr.seq[(size_t)k] = seq_nt16_str[bam_seqi(bs, k)];
                    if (bq[0] != 0xFFu) lr.qual[(size_t)k] = bq[k];
                }
                uint32_t* cg = bam_get_cigar(b.get());
                lr.cigar.assign(cg, cg + b->core.n_cigar);
                if (uint8_t* sa = bam_aux_get(b.get(), "SA")) {
                    const char* s = bam_aux2Z(sa);
                    if (s) lr.sa_tag = s;
                }
                lr.cidx.build(b.get());
                lreads.push_back(std::move(lr));
            }
            if (rc < -1) throw std::runtime_error("Corrupt or truncated BAM during genotyping: " + bam_path);
            std::sort(lreads.begin(), lreads.end(), [](const LocalRead& a, const LocalRead& b) {
                return a.pos < b.pos;
            });

            const std::string& rseq = ref_seqs[(size_t)ch.tid];
            size_t r_head = 0;

            for (size_t vi = ch.i_beg; vi < ch.i_end; ++vi) {
                const auto& rv = cands[vi];
                SampleGL gl;
                // Keep r_head comfortably left of the widest SV breakpoint window (400 bp)
                while (r_head < lreads.size() && lreads[r_head].end < rv.pos0 - 450) ++r_head;

                int k0 = 0, n0 = 0, k1 = 0, n1 = 0, r0 = 0, r1 = 0;
                int exp_delta = (int)rv.alt.size() - (int)rv.ref.size();

                if (!rv.is_sv && rv.ref.size() == rv.alt.size()) {
                    int64_t vlen = (int64_t)rv.ref.size();
                    for (size_t ri = r_head; ri < lreads.size(); ++ri) {
                        const auto& lr = lreads[ri];
                        if (lr.pos > rv.pos0) break;
                        if (lr.is_supp || lr.end < rv.pos0 + vlen) continue;
                        auto cp_seek = lr.cidx.lower_seek(rv.pos0);
                        int64_t rp = cp_seek.rpos, qp = cp_seek.qpos, q_at = -1;
                        bool found = false, interrupted = false;
                        for (size_t ci_k = (size_t)cp_seek.cig_k; ci_k < lr.cigar.size(); ++ci_k) {
                            uint32_t cop = lr.cigar[ci_k];
                            uint32_t op = bam_cigar_op(cop), len = bam_cigar_oplen(cop);
                            if (op == BAM_CSOFT_CLIP || op == BAM_CINS) {
                                if (op == BAM_CINS && rp > rv.pos0 && rp < rv.pos0 + vlen) interrupted = true;
                                qp += len;
                            } else if (op == BAM_CDEL || op == BAM_CREF_SKIP) {
                                if (rp <= rv.pos0 && rp + (int64_t)len > rv.pos0) { interrupted = true; break; }
                                rp += len;
                            } else if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                                if (rp <= rv.pos0 && rp + (int64_t)len >= rv.pos0 + vlen) {
                                    q_at = qp + (rv.pos0 - rp);
                                    found = true;
                                    break;
                                }
                                rp += len; qp += len;
                            }
                        }
                        if (!found || interrupted || q_at < 0 || q_at + vlen > (int64_t)lr.seq.size()) continue;
                        uint8_t min_q = 60;
                        for (int64_t m = 0; m < vlen; ++m) min_q = std::min(min_q, lr.qual[(size_t)(q_at + m)]);
                        if (min_q < 8) continue;
                        bool is_alt = (std::memcmp(lr.seq.data() + q_at, rv.alt.data(), (size_t)vlen) == 0);
                        bool is_ref = (!is_alt && std::memcmp(lr.seq.data() + q_at, rv.ref.data(), (size_t)vlen) == 0);
                        if (lr.strand == 0) { ++n0; if (is_alt) ++k0; else if (is_ref) ++r0; }
                        else                { ++n1; if (is_alt) ++k1; else if (is_ref) ++r1; }
                    }
                } else if (!rv.alt.empty() && rv.alt[0] != '<') {
                    int64_t pad = rv.is_sv ? 300 : 12;
                    int64_t w_beg = std::max<int64_t>(0, rv.pos0 - pad);
                    int64_t w_end = std::min<int64_t>((int64_t)rseq.size(), rv.pos0 + (int64_t)rv.ref.size() + pad);
                    int tol = rv.is_sv ? std::max(10, std::abs(exp_delta) / 5) : 0;

                    std::string local_ref, local_alt;
                    if (!rv.is_sv && w_beg <= rv.pos0 && rv.pos0 + (int64_t)rv.ref.size() <= w_end) {
                        local_ref = rseq.substr((size_t)w_beg, (size_t)(w_end - w_beg));
                        local_alt = rseq.substr((size_t)w_beg, (size_t)(rv.pos0 - w_beg))
                                  + rv.alt
                                  + rseq.substr((size_t)(rv.pos0 + (int64_t)rv.ref.size()), (size_t)(w_end - (rv.pos0 + (int64_t)rv.ref.size())));
                    }

                    for (size_t ri = r_head; ri < lreads.size(); ++ri) {
                        const auto& lr = lreads[ri];
                        if (lr.pos > rv.pos0 + pad) break;
                        if (lr.end < rv.pos0 - pad) continue;
                        if (!rv.is_sv && lr.is_supp) continue;

                        bool spans = (lr.pos <= w_beg && lr.end >= w_end);
                        if (spans && !rv.is_sv && !local_ref.empty()) {
                            int64_t rp = lr.pos, qp = 0, q_beg = -1, q_end = -1;
                            for (uint32_t cop : lr.cigar) {
                                uint32_t op = bam_cigar_op(cop), len = bam_cigar_oplen(cop);
                                if (op == BAM_CSOFT_CLIP || op == BAM_CINS) { qp += len; continue; }
                                if (op == BAM_CREF_SKIP || op == BAM_CDEL) {
                                    if (q_beg < 0 && rp + (int64_t)len >= w_beg) q_beg = qp;
                                    if (q_end < 0 && rp + (int64_t)len >= w_end) { q_end = qp; break; }
                                    rp += len;
                                } else if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                                    if (q_beg < 0 && rp + (int64_t)len >= w_beg) q_beg = qp + std::max<int64_t>(0, w_beg - rp);
                                    if (q_end < 0 && rp + (int64_t)len >= w_end) { q_end = qp + std::max<int64_t>(0, w_end - rp); break; }
                                    rp += len; qp += len;
                                }
                            }
                            if (q_beg >= 0 && q_end >= q_beg && q_end <= (int64_t)lr.seq.size()) {
                                std::string rsub = lr.seq.substr((size_t)q_beg, (size_t)(q_end - q_beg));
                                auto edit_dist = [](const std::string& a, const std::string& b) -> int {
                                    const size_t n = a.size(), m = b.size();
                                    if (n == 0) return (int)m;
                                    if (m == 0) return (int)n;
                                    if (std::abs((int)n - (int)m) > 12) return 999;
                                    std::vector<int> prev(m + 1), cur(m + 1);
                                    for (size_t j = 0; j <= m; ++j) prev[j] = (int)j;
                                    for (size_t i = 1; i <= n; ++i) {
                                        cur[0] = (int)i;
                                        for (size_t j = 1; j <= m; ++j) {
                                            int cost = (a[i - 1] == b[j - 1]) ? 0 : 1;
                                            cur[j] = std::min({prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + cost});
                                        }
                                        prev.swap(cur);
                                    }
                                    return prev[m];
                                };
                                int d_alt = edit_dist(rsub, local_alt);
                                int d_ref = edit_dist(rsub, local_ref);
                                int d_other = 999999;
                                for (size_t vj = (vi > 4 ? vi - 4 : ch.i_beg); vj < std::min(ch.i_end, vi + 5); ++vj) {
                                    if (vj == vi) continue;
                                    const auto& rv2 = cands[vj];
                                    if (rv2.tid != rv.tid || rv2.is_sv || rv2.vt == "SNP") continue;
                                    if (std::abs(rv2.pos0 - rv.pos0) > 5) continue;
                                    if (w_beg <= rv2.pos0 && rv2.pos0 + (int64_t)rv2.ref.size() <= w_end) {
                                        std::string alt2 = rseq.substr((size_t)w_beg, (size_t)(rv2.pos0 - w_beg))
                                                         + rv2.alt
                                                         + rseq.substr((size_t)(rv2.pos0 + (int64_t)rv2.ref.size()), (size_t)(w_end - (rv2.pos0 + (int64_t)rv2.ref.size())));
                                        d_other = std::min(d_other, edit_dist(rsub, alt2));
                                    }
                                }
                                int max_allow = std::max(2, std::abs(exp_delta) / 4);
                                bool is_alt = (d_alt <= max_allow && d_alt < d_ref && d_alt < d_other);
                                bool is_ref = (!is_alt && d_ref <= max_allow && d_ref <= d_other);
                                if (lr.strand == 0) { ++n0; if (is_alt) ++k0; else if (is_ref) ++r0; }
                                else                { ++n1; if (is_alt) ++k1; else if (is_ref) ++r1; }
                            }
                        } else if (spans && rv.is_sv) {
                            int64_t rp = lr.pos;
                            int net_delta = 0;
                            for (uint32_t cop : lr.cigar) {
                                uint32_t op = bam_cigar_op(cop), len = bam_cigar_oplen(cop);
                                if (op == BAM_CSOFT_CLIP) { continue; }
                                if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) { rp += len; }
                                else if (op == BAM_CINS) {
                                    if (rp >= w_beg && rp <= w_end) net_delta += (int)len;
                                } else if (op == BAM_CDEL) {
                                    if (rp + (int64_t)len >= w_beg && rp <= w_end) net_delta -= (int)len;
                                    rp += len;
                                } else if (op == BAM_CREF_SKIP) {
                                    rp += len;
                                }
                            }
                            bool is_alt = (std::abs(net_delta - exp_delta) <= tol);
                            if (lr.strand == 0) { ++n0; if (is_alt) ++k0; else ++r0; }
                            else                { ++n1; if (is_alt) ++k1; else ++r1; }
                        } else if (rv.is_sv && !lr.cigar.empty()) {
                            uint32_t first_op = bam_cigar_op(lr.cigar.front());
                            uint32_t first_len = bam_cigar_oplen(lr.cigar.front());
                            uint32_t last_op = bam_cigar_op(lr.cigar.back());
                            uint32_t last_len = bam_cigar_oplen(lr.cigar.back());
                            bool left_clip_at = (first_op == BAM_CSOFT_CLIP && first_len >= 100 &&
                                                 (std::abs(lr.pos - rv.pos0) <= 100 || std::abs(lr.pos - rv.end0) <= 100));
                            bool right_clip_at = (last_op == BAM_CSOFT_CLIP && last_len >= 100 &&
                                                  (std::abs(lr.end - rv.pos0) <= 100 || std::abs(lr.end - rv.end0) <= 100));
                            if (left_clip_at || right_clip_at) {
                                if (lr.strand == 0) { ++n0; ++k0; } else { ++n1; ++k1; }
                            }
                        }
                    }
                } else {
                    // Symbolic SV (<INV>, <DUP>, <BND>): check reads near either left or right breakpoint
                    for (size_t ri = r_head; ri < lreads.size(); ++ri) {
                        const auto& lr = lreads[ri];
                        if (lr.pos > std::max(rv.pos0, rv.end0) + 400) break;
                        if (lr.end < rv.pos0 - 400) continue;
                        bool has_sa_support = false;
                        if (!lr.sa_tag.empty()) {
                            bool near_bp = (std::abs(lr.pos - rv.pos0) <= 300 || std::abs(lr.end - rv.pos0) <= 300 ||
                                            std::abs(lr.pos - rv.end0) <= 300 || std::abs(lr.end - rv.end0) <= 300);
                            if (near_bp && lr.sa_tag.find(rv.chrom + ",") != std::string::npos) has_sa_support = true;
                        }
                        if (has_sa_support) {
                            if (lr.strand == 0) { ++n0; ++k0; } else { ++n1; ++k1; }
                        } else if (lr.pos <= rv.pos0 - 200 && lr.end >= rv.pos0 + 200) {
                            if (lr.strand == 0) { ++n0; ++r0; } else { ++n1; ++r1; }
                        }
                    }
                }

                // Exact calibrated channel parameters matching caller.hpp & channel.hpp conventions (signed indel_len!)
                bool is_indel = (rv.vt == "INDEL" || rv.is_sv);
                int tr_len = (is_indel && rv.pos0 >= 0 && (size_t)rv.pos0 < rseq.size())
                           ? local_tandem_repeat_len(rseq, (size_t)rv.pos0)
                           : 1;
                bool pure_hp = is_indel && is_pure_hp_indel(rseq, rv.pos0, rv.ref, rv.alt);
                double e0 = 0.002, e1 = 0.002, kap0 = 40.0, kap1 = 40.0;
                double e_hom_use = cm.e_hom_sub_emp;
                double het_bias_use = 0.0;
                if (!is_indel) {
                    e0 = cm.e_sub_mean[0];
                    e1 = cm.e_sub_mean[1];
                    kap0 = cm.kappa_sub[0];
                    kap1 = cm.kappa_sub[1];
                } else {
                    int signed_len = (exp_delta == 0) ? 1 : exp_delta;
                    e0 = cm.indel_err(0, tr_len, signed_len, pure_hp);
                    e1 = cm.indel_err(1, tr_len, signed_len, pure_hp);
                    kap0 = cm.indel_kappa(0, tr_len, signed_len);
                    kap1 = cm.indel_kappa(1, tr_len, signed_len);
                    double p_slip_hp = pure_hp ? cm.hp_slip_rate(tr_len) : 0.0;
                    e_hom_use = cm.indel_hom_err(e0, e1, p_slip_hp, signed_len);
                    het_bias_use = cm.indel_het_bias(signed_len);
                }

                int s_ploidy = cm.ploidy_for(rv.chrom);
                AlleleScore sc = score_biallelic_locus(
                    k0, n0, k1, n1, e0, kap0, e1, kap1,
                    cm.log_pi_art_ratio, 0.0, 0.0, CavityCounts{},
                    e_hom_use, false, het_bias_use, false,
                    cm.k_het_emp, cm.k_hom_emp, 7.0, s_ploidy);

                gl.dp = n0 + n1;
                gl.ad_alt = k0 + k1;
                gl.ad_ref = r0 + r1;
                gl.s0_alt = k0;
                gl.s1_alt = k1;
                gl.ll = {sc.ll_00, sc.ll_01, sc.ll_11};
                gl.log_bf_net = sc.log_bf_net;
                out[vi] = gl;
            }
        } catch (...) {
            #pragma omp critical
            {
                if (!worker_exc) { worker_exc = std::current_exception(); worker_failed.store(true, std::memory_order_relaxed); }
            }
        }
    }
    if (worker_exc) std::rethrow_exception(worker_exc);
    return out;
}

static inline std::array<int, 3> lls_to_pl(const std::array<double, 3>& lls, int& best_g_out, int& gq_out, int ploidy = 2) {
    best_g_out = 0;
    if (ploidy != 1 && lls[1] > lls[best_g_out]) best_g_out = 1;
    if (lls[2] > lls[best_g_out]) best_g_out = 2;
    double lmax = lls[best_g_out];
    std::array<int, 3> pl{};
    for (int g = 0; g < 3; ++g) {
        double raw = std::clamp(-10.0 * (lls[g] - lmax) / std::log(10.0), 0.0, 999.0);
        pl[g] = static_cast<int>(std::llround(raw));
    }
    pl[best_g_out] = 0;
    if (ploidy == 1) {
        gq_out = std::clamp(std::max(pl[0], pl[2]), 0, 99);
    } else {
        auto spl = pl;
        std::sort(spl.begin(), spl.end());
        gq_out = std::clamp(spl[1], 0, 99);
    }
    return pl;
}

} // namespace trio_detail

// =============================================================================
// Public Entry Point: Unified Joint Assembly + Read-Backed Multi-Sample Caller
// =============================================================================
inline TrioJointSummary run_trio_joint_call(const TrioJointConfig& cfg) {
    using namespace trio_detail;
    double t0 = omp_get_wtime();
    TrioJointSummary summary;
    int nt = std::max(1, cfg.threads);

    bool has_mat = !cfg.maternal_bam.empty();
    bool has_pat = !cfg.paternal_bam.empty();

    // 1. Load reference FASTA safely via RAII GzFilePtr + EOF verification
    std::vector<std::string> ref_names;
    std::vector<std::string> ref_seqs;
    std::map<std::string, int> ref_tid_map;
    {
        align_detail::GzFilePtr gz(gzopen(cfg.ref_path.c_str(), "rb"));
        if (!gz) throw std::runtime_error("Cannot open reference FASTA: " + cfg.ref_path);
        gzbuffer(gz.get(), 1 << 20);
        std::vector<char> buf(65536);
        std::string line, cur_name, cur_seq;
        while (align_detail::gz_readline_fast(gz.get(), line, buf)) {
            if (line.empty()) continue;
            if (line[0] == '>') {
                if (!cur_name.empty()) {
                    ref_tid_map[cur_name] = (int)ref_names.size();
                    ref_names.push_back(std::move(cur_name));
                    ref_seqs.push_back(std::move(cur_seq));
                    cur_seq.clear();
                }
                size_t sp = line.find_first_of(" \t", 1);
                cur_name = (sp == std::string::npos) ? line.substr(1) : line.substr(1, sp - 1);
            } else {
                for (char c : line) cur_seq.push_back(align_detail::upper_nt(c));
            }
        }
        if (!cur_name.empty()) {
            ref_tid_map[cur_name] = (int)ref_names.size();
            ref_names.push_back(std::move(cur_name));
            ref_seqs.push_back(std::move(cur_seq));
        }
        align_detail::check_gz_eof(gz, cfg.ref_path);
    }

    // Parse optional genomic region filter consistently for BOTH read and assembly candidates
    RegionFilter reg_flt;
    if (!cfg.region.empty()) {
        size_t colon = cfg.region.find(':');
        std::string rchrom = (colon == std::string::npos) ? cfg.region : cfg.region.substr(0, colon);
        auto it = ref_tid_map.find(rchrom);
        if (it == ref_tid_map.end()) throw std::runtime_error("Region contig not in reference: " + rchrom);
        reg_flt.active = true;
        reg_flt.tid = it->second;
        reg_flt.beg = 0;
        reg_flt.end = (int64_t)ref_seqs[(size_t)reg_flt.tid].size();
        if (colon != std::string::npos) {
            std::string span = cfg.region.substr(colon + 1);
            size_t dash = span.find('-');
            if (dash != std::string::npos) {
                reg_flt.beg = std::max<int64_t>(0, std::atoll(span.substr(0, dash).c_str()) - 1);
                reg_flt.end = std::min<int64_t>(reg_flt.end, std::atoll(span.substr(dash + 1).c_str()));
            }
        }
    }

    // 2. Run CHIASM's native zero-flag read-backed caller on Proband (and Parents if supplied)
    CallConfig pcfg;
    pcfg.bam_path = cfg.proband_bam;
    pcfg.ref_path = cfg.ref_path;
    pcfg.region = cfg.region;
    pcfg.sample_name = cfg.proband_name;
    pcfg.threads = nt;
    pcfg.verbose = cfg.verbose;
    CollectedCalls prob_col = collect_chiasm_calls(pcfg);

    CollectedCalls mat_col, pat_col;
    if (has_mat) {
        CallConfig mcfg = pcfg;
        mcfg.bam_path = cfg.maternal_bam;
        mcfg.sample_name = cfg.maternal_name;
        mcfg.verbose = false;
        mat_col = collect_chiasm_calls(mcfg);
    }
    if (has_pat) {
        CallConfig fcfg = pcfg;
        fcfg.bam_path = cfg.paternal_bam;
        fcfg.sample_name = cfg.paternal_name;
        fcfg.verbose = false;
        pat_col = collect_chiasm_calls(fcfg);
    }

    // 3. Extract exact assembly variants & diploid coverage maps from lifted hap1_bam and hap2_bam
    HapCovMap cov_h1, cov_h2;
    std::vector<RawVariant> asm_vars;
    if (!cfg.hap1_bam.empty()) {
        extract_hap_bam_variants(cfg.hap1_bam, cfg.ref_path, 0, ref_tid_map, ref_seqs, reg_flt, cov_h1, asm_vars);
    }
    if (!cfg.hap2_bam.empty()) {
        extract_hap_bam_variants(cfg.hap2_bam, cfg.ref_path, 1, ref_tid_map, ref_seqs, reg_flt, cov_h2, asm_vars);
    }

    // 4. Unified deduplicated candidate union (Assembly + Proband Germline/SV Reads + Parent Reads)
    struct VarKey {
        int tid;
        int64_t pos0;
        std::string ref;
        std::string alt;
        bool operator<(const VarKey& o) const {
            if (tid != o.tid) return tid < o.tid;
            if (pos0 != o.pos0) return pos0 < o.pos0;
            if (ref != o.ref) return ref < o.ref;
            return alt < o.alt;
        }
    };
    std::map<VarKey, RawVariant> small_map;
    std::vector<RawVariant> sv_list;
    std::map<std::pair<int, int64_t>, std::vector<size_t>> sv_bins;

    auto add_candidate = [&](RawVariant rv) {
        if (!rv.is_sv) {
            VarKey k{rv.tid, rv.pos0, rv.ref, rv.alt};
            auto it = small_map.find(k);
            if (it == small_map.end()) {
                small_map.emplace(std::move(k), std::move(rv));
            } else {
                auto& dst = it->second;
                dst.asm_h1 = dst.asm_h1 || rv.asm_h1;
                dst.asm_h2 = dst.asm_h2 || rv.asm_h2;
                if (dst.asm_ps_id < 0 && rv.asm_ps_id > 0) dst.asm_ps_id = rv.asm_ps_id;
                dst.from_proband_read = dst.from_proband_read || rv.from_proband_read;
                dst.from_parent_read = dst.from_parent_read || rv.from_parent_read;
                if (rv.read_log_bf > dst.read_log_bf) dst.read_log_bf = rv.read_log_bf;
                if (dst.read_phase == 0 && rv.read_phase != 0) {
                    dst.read_phase = rv.read_phase;
                    dst.read_ps_id = rv.read_ps_id;
                }
            }
        } else {
            int64_t b0 = rv.pos0 / 500;
            for (int64_t bk = b0 - 1; bk <= b0 + 1; ++bk) {
                auto bit = sv_bins.find({rv.tid, bk});
                if (bit == sv_bins.end()) continue;
                for (size_t si : bit->second) {
                    auto& dst = sv_list[si];
                    if (dst.svtype != rv.svtype || std::abs(dst.pos0 - rv.pos0) > 250) continue;
                    int la = std::max(1, std::abs(dst.svlen));
                    int lb = std::max(1, std::abs(rv.svlen));
                    if (std::min(la, lb) * 10 < std::max(la, lb) * 7) continue;
                    if (dst.alt[0] == '<' && !rv.alt.empty() && rv.alt[0] != '<') {
                        dst.pos0 = rv.pos0; dst.ref = rv.ref; dst.alt = rv.alt;
                        dst.svlen = rv.svlen; dst.end0 = rv.end0;
                    }
                    dst.asm_h1 = dst.asm_h1 || rv.asm_h1;
                    dst.asm_h2 = dst.asm_h2 || rv.asm_h2;
                    if (dst.asm_ps_id < 0 && rv.asm_ps_id > 0) dst.asm_ps_id = rv.asm_ps_id;
                    dst.from_proband_read = dst.from_proband_read || rv.from_proband_read;
                    dst.from_parent_read = dst.from_parent_read || rv.from_parent_read;
                    if (rv.read_log_bf > dst.read_log_bf) dst.read_log_bf = rv.read_log_bf;
                    return;
                }
            }
            size_t new_si = sv_list.size();
            sv_list.push_back(std::move(rv));
            sv_bins[{sv_list[new_si].tid, b0}].push_back(new_si);
        }
    };

    for (auto& av : asm_vars) add_candidate(std::move(av));

    auto ingest_chiasm_records = [&](const std::vector<VcfRecord>& recs, bool is_proband) {
        for (const auto& r : recs) {
            // Skip low-VAF somatic mosaic calls when building the germline diploid trio callset
            if (r.is_mosaic) continue;
            auto it = ref_tid_map.find(r.chrom);
            if (it == ref_tid_map.end()) continue;
            int rtid = it->second;
            std::stringstream ss(r.alt);
            std::string alt_tok;
            while (std::getline(ss, alt_tok, ',')) {
                if (alt_tok.empty() || alt_tok == ".") continue;
                RawVariant rv;
                rv.tid = rtid;
                rv.chrom = r.chrom;
                rv.pos0 = r.pos0;
                rv.ref = r.ref;
                rv.alt = alt_tok;
                if (!r.is_sv) {
                    left_normalize_variant(ref_seqs[(size_t)rtid], rv.pos0, rv.ref, rv.alt);
                    rv.vt = classify_vt(rv.ref, rv.alt, rv.is_sv, rv.svtype, rv.svlen);
                    rv.end0 = rv.pos0 + (int64_t)rv.ref.size();
                } else {
                    rv.is_sv = true;
                    rv.vt = "SV";
                    rv.svtype = r.svtype;
                    rv.svlen = r.svlen;
                    // caller.hpp stores 0-based inclusive end0 -> convert cleanly to 0-based exclusive end0
                    rv.end0 = r.end0 + 1;
                }
                if (is_proband) {
                    rv.from_proband_read = true;
                    rv.read_log_bf = r.log_bf_net;
                    if (r.gt == "1|0") { rv.read_phase = +1; rv.read_ps_id = r.ps_id; }
                    else if (r.gt == "0|1") { rv.read_phase = -1; rv.read_ps_id = r.ps_id; }
                } else {
                    rv.from_parent_read = true;
                }
                add_candidate(std::move(rv));
            }
        }
    };

    ingest_chiasm_records(prob_col.calls, true);
    if (has_mat) ingest_chiasm_records(mat_col.calls, false);
    if (has_pat) ingest_chiasm_records(pat_col.calls, false);

    std::vector<RawVariant> cands;
    cands.reserve(small_map.size() + sv_list.size());
    for (auto& kv : small_map) cands.push_back(std::move(kv.second));
    for (auto& sv : sv_list) cands.push_back(std::move(sv));
    std::sort(cands.begin(), cands.end(), [](const RawVariant& a, const RawVariant& b) {
        if (a.tid != b.tid) return a.tid < b.tid;
        if (a.pos0 != b.pos0) return a.pos0 < b.pos0;
        if (a.ref != b.ref) return a.ref < b.ref;
        return a.alt < b.alt;
    });

    // Deduplicate haplotype-equivalent shifted small indels within +-25 bp (canonical left-normalized key)
    {
        std::vector<RawVariant> dedup;
        dedup.reserve(cands.size());
        for (auto& cur : cands) {
            bool merged = false;
            if (cur.vt == "INDEL" && !cur.is_sv) {
                int cur_delta = (int)cur.alt.size() - (int)cur.ref.size();
                const std::string& rseq = ref_seqs[(size_t)cur.tid];
                for (int back = (int)dedup.size() - 1; back >= 0; --back) {
                    auto& prev = dedup[(size_t)back];
                    if (prev.tid != cur.tid || cur.pos0 - prev.pos0 > 25) break;
                    if (prev.vt != "INDEL" || prev.is_sv) continue;
                    int prev_delta = (int)prev.alt.size() - (int)prev.ref.size();
                    if (prev_delta != cur_delta) continue;
                    int64_t w0 = std::min(prev.pos0, cur.pos0);
                    int64_t w1 = std::max(prev.pos0 + (int64_t)prev.ref.size(), cur.pos0 + (int64_t)cur.ref.size());
                    if (w0 < 0 || w1 > (int64_t)rseq.size() || w1 - w0 > 120) continue;
                    std::string h_prev = rseq.substr((size_t)w0, (size_t)(prev.pos0 - w0)) + prev.alt
                                       + rseq.substr((size_t)(prev.pos0 + (int64_t)prev.ref.size()), (size_t)(w1 - (prev.pos0 + (int64_t)prev.ref.size())));
                    std::string h_cur  = rseq.substr((size_t)w0, (size_t)(cur.pos0 - w0)) + cur.alt
                                       + rseq.substr((size_t)(cur.pos0 + (int64_t)cur.ref.size()), (size_t)(w1 - (cur.pos0 + (int64_t)cur.ref.size())));
                    if (h_prev == h_cur) {
                        prev.asm_h1 = prev.asm_h1 || cur.asm_h1;
                        prev.asm_h2 = prev.asm_h2 || cur.asm_h2;
                        if (prev.asm_ps_id < 0 && cur.asm_ps_id > 0) prev.asm_ps_id = cur.asm_ps_id;
                        prev.from_proband_read = prev.from_proband_read || cur.from_proband_read;
                        prev.from_parent_read = prev.from_parent_read || cur.from_parent_read;
                        if (cur.read_log_bf > prev.read_log_bf) prev.read_log_bf = cur.read_log_bf;
                        if (prev.read_phase == 0 && cur.read_phase != 0) {
                            prev.read_phase = cur.read_phase;
                            prev.read_ps_id = cur.read_ps_id;
                        }
                        merged = true;
                        break;
                    }
                }
            }
            if (!merged) dedup.push_back(std::move(cur));
        }
        cands.swap(dedup);
    }

    // Build collision-free proband-only assembly phase-set IDs:
    // two sites share a proband-only assembly PS iff they lie on the EXACT SAME (tid, hap1_contig, hap2_contig) pair!
    std::map<std::tuple<int, int64_t, int64_t>, int64_t> pair_ps_anchor;
    // Keep assembly PS IDs strictly disjoint from Cavity-BP read_ps_id (1-based genomic coordinates)!
    int64_t max_read_ps = 0;
    for (const auto& c_ps : cands) if (c_ps.read_ps_id > max_read_ps) max_read_ps = c_ps.read_ps_id;
    int64_t max_ref_len = 0;
    for (const auto& rsq : ref_seqs) if (static_cast<int64_t>(rsq.size()) > max_ref_len) max_ref_len = static_cast<int64_t>(rsq.size());
    int64_t next_asm_ps = (max_ref_len < 1500000000LL) ? (std::max(max_read_ps, max_ref_len) + 1) : (max_read_ps + 1);
    for (auto& rv : cands) {
        auto [c1, ps1] = cov_h1.query(rv.tid, rv.pos0);
        auto [c2, ps2] = cov_h2.query(rv.tid, rv.pos0);
        rv.asm_cov_h1 = c1;
        rv.asm_cov_h2 = c2;
        rv.asm_ps_h1 = ps1;
        rv.asm_ps_h2 = ps2;
        if (ps1 > 0 || ps2 > 0) {
            auto key = std::make_tuple(rv.tid, ps1, ps2);
            auto it = pair_ps_anchor.find(key);
            if (it == pair_ps_anchor.end()) {
                int64_t anchor = next_asm_ps++;
                pair_ps_anchor[key] = anchor;
                rv.asm_ps_id = anchor;
            } else {
                rv.asm_ps_id = it->second;
            }
        } else {
            rv.asm_ps_id = -1;
        }
    }

    // 5. Direct multi-sample read-backed genotyping across ALL supplied samples
    auto gl_prob = genotype_candidates_on_bam(cfg.proband_bam, cfg.ref_path, prob_col.cm, cands, ref_seqs, nt);
    std::vector<SampleGL> gl_mat, gl_pat;
    if (has_mat) gl_mat = genotype_candidates_on_bam(cfg.maternal_bam, cfg.ref_path, mat_col.cm, cands, ref_seqs, nt);
    if (has_pat) gl_pat = genotype_candidates_on_bam(cfg.paternal_bam, cfg.ref_path, pat_col.cm, cands, ref_seqs, nt);

    // 6. Unified Joint Bayesian Assembly + Read Reconciliation & Exact Mendelian Posterior
    // Fixed biological / model constants (documented openly):
    //   - Human germline de novo mutation rate: mu = 1.2e-8 (LOG_MU = -18.23836)
    //   - Polymorphic-site conditional HWE allele prior (neutral coalescent MAF ~ 0.20): {0.64, 0.32, 0.04}
    //   - Assembly error rate floor: eps_asm_floor = 1e-3 (scaled smoothly by Pass-0 channel error rate)
    constexpr double LOG_MU = -18.23836;
    constexpr double LOG_HALF = -0.693147;
    constexpr double LOG_1_MU = -1.2e-8;
    std::array<double, 3> pi_par = {0.64, 0.32, 0.04};
    if (has_mat || has_pat) {
        for (int em_it = 0; em_it < 15; ++em_it) {
            std::array<double, 3> cnt = {1.0, 0.5, 0.1};
            double tot = 1.6;
            size_t n_obs = 0;
            auto accum_par = [&](const std::vector<SampleGL>& gls) {
                for (size_t i = 0; i < gls.size(); ++i) {
                    if (gls[i].dp < 8) continue;
                    std::array<double, 3> lp = {
                        gls[i].ll[0] + std::log(pi_par[0]),
                        gls[i].ll[1] + std::log(pi_par[1]),
                        gls[i].ll[2] + std::log(pi_par[2])
                    };
                    double lm = std::max({lp[0], lp[1], lp[2]});
                    double w0 = std::exp(lp[0] - lm), w1 = std::exp(lp[1] - lm), w2 = std::exp(lp[2] - lm);
                    double ws = w0 + w1 + w2;
                    if (ws > 0.0) { cnt[0] += w0 / ws; cnt[1] += w1 / ws; cnt[2] += w2 / ws; tot += 1.0; ++n_obs; }
                }
            };
            if (has_mat) accum_par(gl_mat);
            if (has_pat) accum_par(gl_pat);
            if (n_obs < 20) break;
            double max_d = 0.0;
            for (int g = 0; g < 3; ++g) {
                double np = std::clamp(cnt[g] / tot, 0.005, 0.98);
                max_d = std::max(max_d, std::abs(np - pi_par[g]));
                pi_par[g] = np;
            }
            double s_p = pi_par[0] + pi_par[1] + pi_par[2];
            for (int g = 0; g < 3; ++g) pi_par[g] /= s_p;
            if (max_d < 1e-4) break;
        }
    }
    const std::array<double, 3> LOG_PI_PAR = {std::log(pi_par[0]), std::log(pi_par[1]), std::log(pi_par[2])};
    const double q_alt_hap = std::clamp(0.5 * pi_par[1] + pi_par[2], 1e-4, 1.0 - 1e-4);
    const std::array<double, 3> LOG_PI_PAR_HAP = {std::log(1.0 - q_alt_hap), -1e30, std::log(q_alt_hap)};
    auto log_pi_for = [&](int pl, int g) -> double { return (pl == 1) ? LOG_PI_PAR_HAP[g] : LOG_PI_PAR[g]; };

    auto log_trans = [&](int a, int pg) -> double {
        if (pg == 0) return (a == 0) ? LOG_1_MU : LOG_MU;
        if (pg == 1) return LOG_HALF;
        return (a == 1) ? LOG_1_MU : LOG_MU;
    };

    // Fit CHIASM's single unified empirical-Bayes CalibrationGate over all proband candidate read log-BFs!
    std::vector<double> all_prob_lbfs;
    all_prob_lbfs.reserve(cands.size());
    for (size_t i = 0; i < cands.size(); ++i) {
        if (cands[i].from_proband_read || cands[i].asm_h1 || cands[i].asm_h2) {
            all_prob_lbfs.push_back(gl_prob[i].log_bf_net);
        }
    }
    int64_t cov_bp = std::max<int64_t>(1000, prob_col.total_cov_bases);
    auto unified_gate = CalibrationGate::fit(all_prob_lbfs, cov_bp, 1e-3, 1e-7);

    struct FinalSite {
        size_t cand_idx = 0;
        double qual = 0.0;
        std::string evidence;
        std::string inheritance;
        std::string prob_gt = "0/0";
        int prob_gq = 0;
        std::array<int, 3> prob_pl = {0, 0, 0};
        int64_t prob_ps = -1;
        std::string mat_gt = "0/0";
        int mat_gq = 0;
        std::array<int, 3> mat_pl = {0, 0, 0};
        std::string pat_gt = "0/0";
        int pat_gq = 0;
        std::array<int, 3> pat_pl = {0, 0, 0};
        int prob_ploidy = 2, mat_ploidy = 2, pat_ploidy = 2;
        bool keep = false;
        bool oriented_to_parents = false;
    };

    std::vector<FinalSite> finals(cands.size());

    for (size_t i = 0; i < cands.size(); ++i) {
        const auto& rv = cands[i];
        const auto& gp = gl_prob[i];
        FinalSite fs;
        fs.cand_idx = i;

        bool has_asm = rv.asm_h1 || rv.asm_h2;
        if (has_asm && rv.from_proband_read) fs.evidence = "ASM+READ";
        else if (has_asm) fs.evidence = "ASM";
        else fs.evidence = "READ";

        // 4 ordered diploid proband states: 0=(0|0), 1=(0|1: mat alt), 2=(1|0: pat alt), 3=(1|1)
        std::array<double, 4> ll_c = {gp.ll[0], gp.ll[1], gp.ll[1], gp.ll[2]};

        // Calibrated assembly haplotype evidence weight derived smoothly from Pass-0 channel error rate
        bool is_indel = (rv.vt == "INDEL" || rv.is_sv);
        int tr_l = (is_indel && rv.pos0 >= 0 && (size_t)rv.pos0 < ref_seqs[(size_t)rv.tid].size()) ? local_tandem_repeat_len(ref_seqs[(size_t)rv.tid], (size_t)rv.pos0) : 1;
        bool pure_hp_l = is_indel && is_pure_hp_indel(ref_seqs[(size_t)rv.tid], rv.pos0, rv.ref, rv.alt);
        int s_delta = (int)rv.alt.size() - (int)rv.ref.size();
        if (s_delta == 0) s_delta = 1;
        double e_ch = is_indel
            ? prob_col.cm.indel_err(0, tr_l, s_delta, pure_hp_l)
            : 0.5 * (prob_col.cm.e_sub_mean[0] + prob_col.cm.e_sub_mean[1]);
        double e_asm = std::clamp(std::max(1e-3, 0.5 * e_ch), 1e-3, 0.15);
        double w_asm_loc = std::log((1.0 - e_asm) / e_asm);

        // Only break (1|0) vs (0|1) parental symmetry with hap1/hap2 when assembly was actually trio/duo-binned!
        bool orient_from_asm = cfg.assembly_is_trio_binned || (!has_pat && !has_mat);
        if (orient_from_asm) {
            if (rv.asm_cov_h1 == 1) {
                if (rv.asm_h1) { ll_c[2] += w_asm_loc; ll_c[3] += w_asm_loc; }
                else           { ll_c[0] += w_asm_loc; ll_c[1] += w_asm_loc; }
            }
            if (rv.asm_cov_h2 == 1) {
                if (rv.asm_h2) { ll_c[1] += w_asm_loc; ll_c[3] += w_asm_loc; }
                else           { ll_c[0] += w_asm_loc; ll_c[2] += w_asm_loc; }
            }
        } else if (rv.asm_cov_h1 == 1 && rv.asm_cov_h2 == 1) {
            // Unbinned assembly alongside parents: inform unphased dosage only (symmetric across 0|1 and 1|0)
            int asm_dos = (rv.asm_h1 ? 1 : 0) + (rv.asm_h2 ? 1 : 0);
            if (asm_dos == 0)      { ll_c[0] += 2.0 * w_asm_loc; ll_c[1] += w_asm_loc; ll_c[2] += w_asm_loc; }
            else if (asm_dos == 1) { ll_c[1] += 2.0 * w_asm_loc; ll_c[2] += 2.0 * w_asm_loc; ll_c[0] += w_asm_loc; ll_c[3] += w_asm_loc; }
            else                   { ll_c[3] += 2.0 * w_asm_loc; ll_c[1] += w_asm_loc; ll_c[2] += w_asm_loc; }
        }

        // Exact joint Mendelian posterior over (G_C, G_P, G_M)
        std::array<double, 3> post_c_unphased = {-1e30, -1e30, -1e30};
        std::array<double, 3> post_p = {-1e30, -1e30, -1e30};
        std::array<double, 3> post_m = {-1e30, -1e30, -1e30};
        double post_c_01 = -1e30, post_c_10 = -1e30;
        int map_p = 0, map_m = 0;

        int pl_c = prob_col.cm.ploidy_for(rv.chrom);
        int pl_m = has_mat ? mat_col.cm.ploidy_for(rv.chrom) : 2;
        int pl_p = has_pat ? pat_col.cm.ploidy_for(rv.chrom) : 2;
        bool male_chrY = (pl_c == 1 && has_pat && pl_p == 1 && (!has_mat || pl_m == 0 || gl_mat[i].dp == 0));
        bool male_chrX = (!male_chrY && pl_c == 1 && has_mat && pl_m == 2 && gl_mat[i].dp > 0 && (!has_pat || pl_p <= 1));

        if (has_pat && has_mat) {
            const auto& gpat = gl_pat[i];
            const auto& gmat = gl_mat[i];
            double best_lp = -1e30;
            for (int gc = 0; gc < 4; ++gc) {
                if (pl_c == 1 && (gc == 1 || gc == 2)) continue;
                int a = (gc == 2 || gc == 3) ? 1 : 0;
                int b = (gc == 1 || gc == 3) ? 1 : 0;
                int uc = a + b;
                for (int g_p = 0; g_p < 3; ++g_p) {
                    if (pl_p == 1 && g_p == 1) continue;
                    for (int g_m = 0; g_m < 3; ++g_m) {
                        if (pl_m == 1 && g_m == 1) continue;
                        double l_tr = 0.0;
                        if (male_chrX)      l_tr = log_trans(b, g_m);
                        else if (male_chrY) l_tr = log_trans(a, g_p);
                        else                l_tr = log_trans(a, g_p) + log_trans(b, g_m);
                        double lp = ll_c[gc] + gpat.ll[g_p] + gmat.ll[g_m] + l_tr
                                  + log_pi_for(pl_p, g_p) + log_pi_for(pl_m, g_m);
                        if (lp > best_lp) { best_lp = lp; map_p = g_p; map_m = g_m; }
                        post_c_unphased[uc] = log_sum_exp(post_c_unphased[uc], lp);
                        if (gc == 1) post_c_01 = log_sum_exp(post_c_01, lp);
                        if (gc == 2) post_c_10 = log_sum_exp(post_c_10, lp);
                        post_p[g_p] = log_sum_exp(post_p[g_p], lp);
                        post_m[g_m] = log_sum_exp(post_m[g_m], lp);
                    }
                }
            }
        } else if (has_mat) {
            const auto& gmat = gl_mat[i];
            double best_lp = -1e30;
            for (int gc = 0; gc < 4; ++gc) {
                if (pl_c == 1 && (gc == 1 || gc == 2)) continue;
                int a = (gc == 2 || gc == 3) ? 1 : 0;
                int b = (gc == 1 || gc == 3) ? 1 : 0;
                int uc = a + b;
                double log_pa = male_chrX ? 0.0 : -1e30;
                if (!male_chrX) {
                    for (int g_p = 0; g_p < 3; ++g_p) log_pa = log_sum_exp(log_pa, log_trans(a, g_p) + LOG_PI_PAR[g_p]);
                }
                for (int g_m = 0; g_m < 3; ++g_m) {
                    if (pl_m == 1 && g_m == 1) continue;
                    double lp = ll_c[gc] + gmat.ll[g_m] + log_pa + log_trans(b, g_m) + log_pi_for(pl_m, g_m);
                    if (lp > best_lp) { best_lp = lp; map_m = g_m; }
                    post_c_unphased[uc] = log_sum_exp(post_c_unphased[uc], lp);
                    if (gc == 1) post_c_01 = log_sum_exp(post_c_01, lp);
                    if (gc == 2) post_c_10 = log_sum_exp(post_c_10, lp);
                    post_m[g_m] = log_sum_exp(post_m[g_m], lp);
                }
            }
        } else if (has_pat) {
            const auto& gpat = gl_pat[i];
            double best_lp = -1e30;
            for (int gc = 0; gc < 4; ++gc) {
                if (pl_c == 1 && (gc == 1 || gc == 2)) continue;
                int a = (gc == 2 || gc == 3) ? 1 : 0;
                int b = (gc == 1 || gc == 3) ? 1 : 0;
                int uc = a + b;
                double log_pb = male_chrY ? 0.0 : -1e30;
                if (!male_chrY) {
                    for (int g_m = 0; g_m < 3; ++g_m) log_pb = log_sum_exp(log_pb, log_trans(b, g_m) + LOG_PI_PAR[g_m]);
                }
                for (int g_p = 0; g_p < 3; ++g_p) {
                    if (pl_p == 1 && g_p == 1) continue;
                    double lp = ll_c[gc] + gpat.ll[g_p] + log_trans(a, g_p) + log_pb + log_pi_for(pl_p, g_p);
                    if (lp > best_lp) { best_lp = lp; map_p = g_p; }
                    post_c_unphased[uc] = log_sum_exp(post_c_unphased[uc], lp);
                    if (gc == 1) post_c_01 = log_sum_exp(post_c_01, lp);
                    if (gc == 2) post_c_10 = log_sum_exp(post_c_10, lp);
                    post_p[g_p] = log_sum_exp(post_p[g_p], lp);
                }
            }
        } else {
            const std::array<double, 4> lp_prior = {
                LOG_PI_PAR[0], LOG_PI_PAR[1] + LOG_HALF, LOG_PI_PAR[1] + LOG_HALF, LOG_PI_PAR[2]
            };
            double best_lp = -1e30;
            for (int gc = 0; gc < 4; ++gc) {
                if (pl_c == 1 && (gc == 1 || gc == 2)) continue;
                int uc = (gc == 0) ? 0 : (gc == 3 ? 2 : 1);
                double lp = ll_c[gc] + ((pl_c == 1) ? LOG_PI_PAR_HAP[uc] : lp_prior[gc]);
                if (lp > best_lp) { best_lp = lp; }
                post_c_unphased[uc] = log_sum_exp(post_c_unphased[uc], lp);
                if (gc == 1) post_c_01 = log_sum_exp(post_c_01, lp);
                if (gc == 2) post_c_10 = log_sum_exp(post_c_10, lp);
            }
        }

        // Derive GT, PL, and GQ strictly from the SAME marginal posteriors -> guarantees PL[GT] == 0 always!
        int best_c_dos = 0, best_m = 0, best_p = 0;
        fs.prob_ploidy = pl_c; fs.mat_ploidy = pl_m; fs.pat_ploidy = pl_p;
        fs.prob_pl = lls_to_pl(post_c_unphased, best_c_dos, fs.prob_gq, pl_c);
        if (has_mat) fs.mat_pl = lls_to_pl(post_m, best_m, fs.mat_gq, pl_m == 0 ? 2 : pl_m);
        if (has_pat) fs.pat_pl = lls_to_pl(post_p, best_p, fs.pat_gq, pl_p == 0 ? 2 : pl_p);

        // Unified empirical-Bayes E-gate acceptance:
        //   - Proband call passes iff unified_gate is open, marginal dosage > 0, and read-verified posterior QUAL >= 13
        //   - Parent-only call passes iff discovered by CHIASM's calibrated parent E-gate & marginal parent dosage > 0
        double joint_lbf_c = std::max(post_c_unphased[1], post_c_unphased[2]) - post_c_unphased[0];
        double prob_cal_qual = unified_gate.phred_qual(gp.log_bf_net);
        bool prob_nonref = unified_gate.gate_open && (best_c_dos != 0) &&
                           (rv.from_proband_read || (prob_cal_qual >= 13.0 && gp.ad_alt >= 2));
        bool mat_nonref = has_mat && (best_m != 0) && (rv.from_parent_read || prob_nonref);
        bool pat_nonref = has_pat && (best_p != 0) && (rv.from_parent_read || prob_nonref);

        if (!prob_nonref && !mat_nonref && !pat_nonref) continue;
        // If a family member was not called variant, ensure its GT & PL remain mutually consistent
        if (!prob_nonref && best_c_dos != 0) continue;
        fs.keep = true;

        // Phasing assignment for proband GT
        bool phase_confident = (std::abs(post_c_10 - post_c_01) >= 2.3);
        if (best_c_dos == 0) {
            fs.prob_gt = (has_pat || has_mat) ? "0|0" : "0/0";
            fs.oriented_to_parents = (has_pat || has_mat);
        } else if (best_c_dos == 2) {
            fs.prob_gt = "1|1";
            fs.oriented_to_parents = (has_pat || has_mat);
            fs.prob_ps = (cfg.assembly_is_trio_binned || has_pat || has_mat) ? 1 : (rv.asm_ps_id > 0 ? rv.asm_ps_id : rv.read_ps_id);
        } else {
            if (phase_confident) {
                fs.prob_gt = (post_c_10 > post_c_01) ? "1|0" : "0|1";
                fs.oriented_to_parents = (has_pat || has_mat);
                if (has_pat || has_mat) fs.prob_ps = 1;
                else fs.prob_ps = (rv.asm_ps_id > 0) ? rv.asm_ps_id : rv.read_ps_id;
            } else if (rv.read_phase != 0 && rv.read_ps_id > 0) {
                fs.prob_gt = (rv.read_phase > 0) ? "1|0" : "0|1";
                fs.prob_ps = rv.read_ps_id;
                fs.oriented_to_parents = false;
            } else {
                fs.prob_gt = "0/1";
                fs.prob_ps = -1;
                fs.oriented_to_parents = false;
            }
        }

        auto gt_str = [](int g) -> std::string { return (g == 0) ? "0/0" : (g == 1 ? "0/1" : "1/1"); };
        if (has_mat) fs.mat_gt = gt_str(best_m);
        if (has_pat) fs.pat_gt = gt_str(best_p);

        double best_any_lbf = prob_nonref ? std::max(joint_lbf_c, rv.read_log_bf) : 0.0;
        if (mat_nonref) best_any_lbf = std::max(best_any_lbf, std::max(post_m[1], post_m[2]) - post_m[0]);
        if (pat_nonref) best_any_lbf = std::max(best_any_lbf, std::max(post_p[1], post_p[2]) - post_p[0]);
        fs.qual = std::clamp(10.0 * std::max(0.0, best_any_lbf) / std::log(10.0), 0.0, 999.0);

        if (pl_c == 1) {
            fs.prob_gt = (best_c_dos == 2) ? "1" : "0";
            fs.prob_ps = -1;
        }

        // Exact complete Mendelian inheritance classification (zero ad-hoc de novo filter ladder!)
        if (has_pat || has_mat) {
            if (has_pat && pl_p == 1) fs.pat_gt = (best_p == 2) ? "1" : "0";
            if (has_mat && pl_m == 1) fs.mat_gt = (best_m == 2) ? "1" : "0";
            if (has_mat && pl_m == 0) { fs.mat_gt = "./."; fs.mat_gq = 0; fs.mat_pl = {0, 0, 0}; }

            if (has_pat && has_mat) {
                if (male_chrX) {
                    bool x_mend_ok = (best_c_dos == 0) ? (best_m <= 1) : (best_m >= 1);
                    if (!x_mend_ok) {
                        fs.inheritance = (best_c_dos == 2 && best_m == 0 && map_m == 0 && gl_mat[i].dp > 0) ? "DE_NOVO" : "MENDELIAN_VIOLATION";
                    } else {
                        fs.inheritance = (best_c_dos == 0) ? "UNTRANSMITTED" : "MATERNAL";
                    }
                } else if (male_chrY) {
                    bool y_mend_ok = (best_c_dos == 0) ? (best_p == 0) : (best_p >= 1);
                    if (!y_mend_ok) {
                        fs.inheritance = (best_c_dos == 2 && best_p == 0 && map_p == 0 && gl_pat[i].dp > 0) ? "DE_NOVO" : "MENDELIAN_VIOLATION";
                    } else {
                        fs.inheritance = (best_c_dos == 0) ? "UNTRANSMITTED" : "PATERNAL";
                    }
                } else {
                    bool mendelian_ok = false;
                    if (best_c_dos == 0) mendelian_ok = (best_p <= 1 && best_m <= 1);
                    else if (best_c_dos == 2) mendelian_ok = (best_p >= 1 && best_m >= 1);
                    else mendelian_ok = !((best_p == 0 && best_m == 0) || (best_p == 2 && best_m == 2));

                    if (!mendelian_ok) {
                        if (best_c_dos == 1 && best_p == 0 && best_m == 0 && map_p == 0 && map_m == 0 &&
                            gl_pat[i].dp > 0 && gl_mat[i].dp > 0) {
                            fs.inheritance = "DE_NOVO";
                        } else {
                            fs.inheritance = "MENDELIAN_VIOLATION";
                        }
                    } else if (best_c_dos == 0) {
                        fs.inheritance = "UNTRANSMITTED";
                    } else if (best_c_dos == 2) {
                        fs.inheritance = "BOTH";
                    } else if (fs.oriented_to_parents && fs.prob_gt == "1|0") {
                        fs.inheritance = "PATERNAL";
                    } else if (fs.oriented_to_parents && fs.prob_gt == "0|1") {
                        fs.inheritance = "MATERNAL";
                    } else if (best_p >= 1 && best_m == 0) {
                        fs.inheritance = "PATERNAL";
                    } else if (best_m >= 1 && best_p == 0) {
                        fs.inheritance = "MATERNAL";
                    } else {
                        fs.inheritance = "BOTH";
                    }
                }
            } else if (has_mat) {
                bool mend_ok = !((best_c_dos == 2 && best_m == 0) || (best_c_dos == 0 && best_m == 2));
                if (!mend_ok) fs.inheritance = "MENDELIAN_VIOLATION";
                else if (best_c_dos == 0) fs.inheritance = "UNTRANSMITTED";
                else if (best_c_dos == 2) fs.inheritance = "BOTH";
                else if (best_m == 0) fs.inheritance = "PATERNAL";
                else if (best_m == 2 || (fs.oriented_to_parents && fs.prob_gt == "0|1")) fs.inheritance = "MATERNAL";
                else if (fs.oriented_to_parents && fs.prob_gt == "1|0") fs.inheritance = "PATERNAL";
                else fs.inheritance = "BOTH";
            } else {
                bool mend_ok = !((best_c_dos == 2 && best_p == 0) || (best_c_dos == 0 && best_p == 2));
                if (!mend_ok) fs.inheritance = "MENDELIAN_VIOLATION";
                else if (best_c_dos == 0) fs.inheritance = "UNTRANSMITTED";
                else if (best_c_dos == 2) fs.inheritance = "BOTH";
                else if (best_p == 0) fs.inheritance = "MATERNAL";
                else if (best_p == 2 || (fs.oriented_to_parents && fs.prob_gt == "1|0")) fs.inheritance = "PATERNAL";
                else if (fs.oriented_to_parents && fs.prob_gt == "0|1") fs.inheritance = "MATERNAL";
                else fs.inheritance = "BOTH";
            }
        }

        finals[i] = std::move(fs);
    }

    // 6b. Orient Cavity BP read_ps_id blocks to parental coordinates using high-concordance Mendelian anchors (>=80% agreement)
    if (has_pat || has_mat) {
        std::map<std::pair<int, int64_t>, std::pair<int, int>> block_votes; // (same_sign, opp_sign)
        for (size_t i = 0; i < finals.size(); ++i) {
            const auto& fs = finals[i];
            const auto& rv = cands[i];
            if (!fs.keep || !fs.oriented_to_parents || rv.read_phase == 0 || rv.read_ps_id <= 0) continue;
            auto& vc = block_votes[{rv.tid, rv.read_ps_id}];
            if (fs.prob_gt == "1|0") {
                if (rv.read_phase > 0) ++vc.first; else ++vc.second;
            } else if (fs.prob_gt == "0|1") {
                if (rv.read_phase < 0) ++vc.first; else ++vc.second;
            }
        }
        for (size_t i = 0; i < finals.size(); ++i) {
            auto& fs = finals[i];
            const auto& rv = cands[i];
            if (!fs.keep || fs.oriented_to_parents || rv.read_phase == 0 || rv.read_ps_id <= 0) continue;
            auto it = block_votes.find({rv.tid, rv.read_ps_id});
            if (it == block_votes.end()) continue;
            int n_same = it->second.first, n_opp = it->second.second;
            int n_tot = n_same + n_opp;
            if (n_tot >= 2 && std::max(n_same, n_opp) * 5 >= n_tot * 4 && std::abs(n_same - n_opp) >= 2) {
                int sgn = (n_same > n_opp) ? rv.read_phase : -rv.read_phase;
                fs.prob_gt = (sgn > 0) ? "1|0" : "0|1";
                fs.prob_ps = 1;
                fs.oriented_to_parents = true;
                if (fs.inheritance == "BOTH") fs.inheritance = (sgn > 0) ? "PATERNAL" : "MATERNAL";
            }
        }
    }

    // 6c. Diploid SV non-maximum suppression: physical ploidy constraint (<= 1 SV allele per haplotype within +-150 bp)
    {
        std::vector<size_t> sv_idxs;
        for (size_t i = 0; i < finals.size(); ++i) {
            if (finals[i].keep && cands[i].is_sv && finals[i].prob_gt != "0|0" && finals[i].prob_gt != "0/0" && finals[i].prob_gt != "0") {
                sv_idxs.push_back(i);
            }
        }
        auto sv_rank = [&](size_t idx) -> double {
            double r = finals[idx].qual;
            if (finals[idx].evidence == "ASM+READ") r += 1000.0;
            else if (finals[idx].evidence == "ASM") r += 500.0;
            return r;
        };
        std::sort(sv_idxs.begin(), sv_idxs.end(), [&](size_t a, size_t b) {
            double ra = sv_rank(a), rb = sv_rank(b);
            if (ra != rb) return ra > rb;
            return a < b;
        });
        struct KeptSV { int64_t pos0; std::string svtype; int hap_mask; };
        std::map<std::pair<int, int64_t>, std::vector<KeptSV>> kept_bins;
        for (size_t idx : sv_idxs) {
            const auto& rv = cands[idx];
            const auto& fs = finals[idx];
            int hmask = (fs.prob_gt == "1|1" || fs.prob_gt == "1/1" || fs.prob_gt == "1") ? 3 : (fs.prob_gt == "1|0" ? 1 : (fs.prob_gt == "0|1" ? 2 : 3));
            bool clash = false;
            int nearby_cnt = 0;
            int64_t b0 = rv.pos0 / 300;
            for (int64_t bk = b0 - 1; bk <= b0 + 1 && !clash; ++bk) {
                auto bit = kept_bins.find({rv.tid, bk});
                if (bit == kept_bins.end()) continue;
                for (const auto& k : bit->second) {
                    if (k.svtype == rv.svtype && std::abs(k.pos0 - rv.pos0) <= 150) {
                        ++nearby_cnt;
                        if ((k.hap_mask & hmask) != 0) { clash = true; break; }
                    }
                }
            }
            if (clash || nearby_cnt >= 2) finals[idx].keep = false;
            else kept_bins[{rv.tid, b0}].push_back({rv.pos0, rv.svtype, hmask});
        }
    }

    // 7. Write unified standards-compliant VCF v4.3 (plain .vcf OR native BGZF .vcf.gz + .tbi via htslib)
    bool write_bgzf = (cfg.out_vcf.size() >= 3 && cfg.out_vcf.substr(cfg.out_vcf.size() - 3) == ".gz");
    BgzfPtr bgz;
    std::ofstream ofs;
    if (write_bgzf) {
        bgz.reset(bgzf_open(cfg.out_vcf.c_str(), "w"));
        if (!bgz) throw std::runtime_error("Cannot open BGZF output VCF: " + cfg.out_vcf);
    } else {
        ofs.open(cfg.out_vcf);
        if (!ofs) throw std::runtime_error("Cannot open output VCF: " + cfg.out_vcf);
    }
    auto emit_str = [&](const std::string& s) {
        if (write_bgzf) {
            if (bgzf_write(bgz.get(), s.data(), s.size()) < 0) {
                throw std::runtime_error("bgzf_write failed on " + cfg.out_vcf);
            }
        } else {
            ofs.write(s.data(), (std::streamsize)s.size());
            if (!ofs) throw std::runtime_error("Write failed on output VCF: " + cfg.out_vcf);
        }
    };

    std::ostringstream hdr_ss;
    hdr_ss << "##fileformat=VCFv4.3\n";
    hdr_ss << "##source=CHIASM-TrioJoint-v" << CHIASM_VERSION << "\n";
    for (size_t t = 0; t < ref_names.size(); ++t) {
        hdr_ss << "##contig=<ID=" << ref_names[t] << ",length=" << ref_seqs[t].size() << ">\n";
    }
    hdr_ss << "##ALT=<ID=DEL,Description=\"Deletion\">\n";
    hdr_ss << "##ALT=<ID=INS,Description=\"Insertion\">\n";
    hdr_ss << "##ALT=<ID=INV,Description=\"Inversion\">\n";
    hdr_ss << "##ALT=<ID=DUP,Description=\"Tandem Duplication\">\n";
    hdr_ss << "##ALT=<ID=BND,Description=\"Breakend\">\n";
    hdr_ss << "##INFO=<ID=VT,Number=1,Type=String,Description=\"Variant type (SNP,INDEL,MNV,SV)\">\n";
    hdr_ss << "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type of structural variant (INS,DEL,INV,DUP,BND)\">\n";
    hdr_ss << "##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"Difference in length between REF and ALT alleles\">\n";
    hdr_ss << "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position of the variant\">\n";
    hdr_ss << "##INFO=<ID=EVIDENCE,Number=1,Type=String,Description=\"Supporting evidence source (ASM+READ,ASM,READ)\">\n";
    if (has_mat || has_pat) {
        hdr_ss << "##INFO=<ID=INHERITANCE,Number=1,Type=String,Description=\"Mendelian inheritance class (PATERNAL,MATERNAL,BOTH,DE_NOVO,MENDELIAN_VIOLATION,UNTRANSMITTED)\">\n";
    }
    hdr_ss << "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype (phased paternal|maternal when parental evidence available)\">\n";
    hdr_ss << "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">\n";
    hdr_ss << "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read Depth\">\n";
    hdr_ss << "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths for the ref and alt alleles\">\n";
    hdr_ss << "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Normalized Phred-scaled likelihoods for genotypes\">\n";
    hdr_ss << "##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set identifier\">\n";
    hdr_ss << "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" << cfg.proband_name;
    if (has_mat) hdr_ss << "\t" << cfg.maternal_name;
    if (has_pat) hdr_ss << "\t" << cfg.paternal_name;
    hdr_ss << "\n";
    emit_str(hdr_ss.str());

    std::string buf_out;
    buf_out.reserve(1 << 20);
    std::vector<uint8_t> consumed_ma(finals.size(), 0);
    for (size_t i = 0; i < finals.size(); ++i) {
        if (consumed_ma[i] || !finals[i].keep) continue;
        const auto& fs = finals[i];
        const auto& rv = cands[i];
        const auto& gp = gl_prob[i];

        // Merge complementary phased biallelic alleles sharing exact (tid, pos0, ref) into one 1|2 / 2|1 record
        size_t ma_j = SIZE_MAX;
        if (!rv.is_sv && (fs.prob_gt == "1|0" || fs.prob_gt == "0|1")) {
            for (size_t j = i + 1; j < finals.size() && cands[j].tid == rv.tid && cands[j].pos0 == rv.pos0; ++j) {
                if (consumed_ma[j] || !finals[j].keep || cands[j].is_sv) continue;
                if (cands[j].ref != rv.ref || cands[j].alt == rv.alt) continue;
                if ((fs.prob_gt == "1|0" && finals[j].prob_gt == "0|1") ||
                    (fs.prob_gt == "0|1" && finals[j].prob_gt == "1|0")) {
                    ma_j = j;
                    break;
                }
            }
        }
        if (ma_j != SIZE_MAX) {
            consumed_ma[ma_j] = 1;
            const auto& fs2 = finals[ma_j];
            const auto& rv2 = cands[ma_j];
            const auto& gp2 = gl_prob[ma_j];

            ++summary.n_total_calls;
            bool ma_is_snp = (rv.vt == "SNP" && rv2.vt == "SNP");
            if (ma_is_snp) ++summary.n_snp; else ++summary.n_indel;
            if (fs.evidence == "ASM+READ" || fs2.evidence == "ASM+READ") ++summary.n_asm_and_read;
            else if (fs.evidence == "ASM" || fs2.evidence == "ASM") ++summary.n_asm_only;
            else ++summary.n_read_only;
            if (has_mat || has_pat) ++summary.n_both;

            std::string ma_gt = (fs.prob_gt == "1|0") ? "1|2" : "2|1";
            int ma_dp = std::max(gp.dp, gp2.dp);
            int ma_a1 = gp.ad_alt, ma_a2 = gp2.ad_alt;
            int ma_ref = std::max(0, ma_dp - ma_a1 - ma_a2);
            int ma_tr_l = (!ma_is_snp && rv.pos0 >= 0 && (size_t)rv.pos0 < ref_seqs[(size_t)rv.tid].size())
                ? local_tandem_repeat_len(ref_seqs[(size_t)rv.tid], (size_t)rv.pos0) : 1;
            int ma_dl = static_cast<int>(rv.alt.size()) - static_cast<int>(rv.ref.size());
            if (ma_dl == 0) ma_dl = 1;
            bool ma_php = !ma_is_snp && is_pure_hp_indel(ref_seqs[(size_t)rv.tid], rv.pos0, rv.ref, rv.alt);
            double e_ma = ma_is_snp ? prob_col.cm.e_sub_mean[0] : prob_col.cm.indel_err(0, ma_tr_l, ma_dl, ma_php);
            auto mpl = compute_multiallelic_pl(ma_ref, ma_a1, ma_a2, e_ma, prob_col.cm.e_hom_sub_emp, 0.0, prob_col.cm.k_het_emp);
            // Guarantee PL[1/2] == 0 strictly on coalesced multiallelics
            if (mpl.pl[4] != 0) {
                int sh = mpl.pl[4];
                for (int k = 0; k < 6; ++k) mpl.pl[k] = std::max(0, mpl.pl[k] - sh);
                mpl.pl[4] = 0;
                auto spl = mpl.pl;
                std::sort(spl.begin(), spl.end());
                mpl.gq = std::clamp(spl[1], 0, 99);
            }
            int64_t ps_use = (fs.prob_ps > 0) ? fs.prob_ps : fs2.prob_ps;
            bool emit_ps = (ps_use > 0);

            std::ostringstream ls;
            ls << std::fixed << std::setprecision(1);
            ls << rv.chrom << "\t" << (rv.pos0 + 1) << "\t.\t" << rv.ref << "\t" << rv.alt << "," << rv2.alt << "\t"
               << std::max(fs.qual, fs2.qual) << "\tPASS\tVT=" << (ma_is_snp ? "SNP" : "INDEL")
               << ";EVIDENCE=" << ((fs.evidence == "ASM+READ" || fs2.evidence == "ASM+READ") ? "ASM+READ" : fs.evidence);
            if (has_mat || has_pat) ls << ";INHERITANCE=BOTH";
            ls << "\t" << (emit_ps ? "GT:GQ:DP:AD:PL:PS" : "GT:GQ:DP:AD:PL") << "\t"
               << ma_gt << ":" << mpl.gq << ":" << ma_dp << ":" << ma_ref << "," << ma_a1 << "," << ma_a2
               << ":" << mpl.pl[0] << "," << mpl.pl[1] << "," << mpl.pl[2] << "," << mpl.pl[3] << "," << mpl.pl[4] << "," << mpl.pl[5];
            if (emit_ps) ls << ":" << ps_use;

            auto emit_par_ma = [&](const SampleGL& g1, const SampleGL& g2, const ChannelModel& pcm) {
                int dp = std::max(g1.dp, g2.dp);
                int a1 = g1.ad_alt, a2 = g2.ad_alt;
                int rf = std::max(0, dp - a1 - a2);
                double e_p = ma_is_snp ? pcm.e_sub_mean[0] : pcm.indel_err(0, ma_tr_l, ma_dl, ma_php);
                auto pm = compute_multiallelic_pl(rf, a1, a2, e_p, pcm.e_hom_sub_emp, 0.0, pcm.k_het_emp);
                // Select GT strictly from argmin(pm.pl) so PL[GT] == 0 always holds!
                static const char* MA_GTS[6] = {"0/0", "0/1", "1/1", "0/2", "1/2", "2/2"};
                int best_k = 0;
                for (int k = 1; k < 6; ++k) if (pm.pl[k] < pm.pl[best_k]) best_k = k;
                ls << "\t" << MA_GTS[best_k] << ":" << pm.gq << ":" << dp << ":" << rf << "," << a1 << "," << a2
                   << ":" << pm.pl[0] << "," << pm.pl[1] << "," << pm.pl[2] << "," << pm.pl[3] << "," << pm.pl[4] << "," << pm.pl[5];
                if (emit_ps) ls << ":.";
            };
            if (has_mat) emit_par_ma(gl_mat[i], gl_mat[ma_j], mat_col.cm);
            if (has_pat) emit_par_ma(gl_pat[i], gl_pat[ma_j], pat_col.cm);
            ls << "\n";
            buf_out += ls.str();
            continue;
        }

        ++summary.n_total_calls;
        if (rv.vt == "SNP") ++summary.n_snp;
        else if (rv.vt == "MNV") ++summary.n_mnv;
        else if (rv.vt == "INDEL") ++summary.n_indel;
        else ++summary.n_sv;
        if (fs.evidence == "ASM+READ") ++summary.n_asm_and_read;
        else if (fs.evidence == "ASM") ++summary.n_asm_only;
        else ++summary.n_read_only;
        if (fs.inheritance == "PATERNAL") ++summary.n_paternal;
        else if (fs.inheritance == "MATERNAL") ++summary.n_maternal;
        else if (fs.inheritance == "BOTH") ++summary.n_both;
        else if (fs.inheritance == "DE_NOVO") ++summary.n_denovo;
        else if (fs.inheritance == "MENDELIAN_VIOLATION") ++summary.n_mendelian_violation;
        else if (fs.inheritance == "UNTRANSMITTED") ++summary.n_untransmitted;

        std::ostringstream ls;
        ls << std::fixed << std::setprecision(1);
        ls << rv.chrom << "\t" << (rv.pos0 + 1) << "\t.\t" << rv.ref << "\t" << rv.alt << "\t"
           << fs.qual << "\tPASS\tVT=" << rv.vt << ";EVIDENCE=" << fs.evidence;
        if (rv.is_sv) {
            ls << ";SVTYPE=" << rv.svtype << ";SVLEN=" << rv.svlen << ";END=" << std::max(rv.pos0 + 1, rv.end0);
        }
        if (!fs.inheritance.empty()) ls << ";INHERITANCE=" << fs.inheritance;

        bool emit_ps = (fs.prob_ps > 0 && fs.prob_gt.find('|') != std::string::npos);
        ls << "\t" << (emit_ps ? "GT:GQ:DP:AD:PL:PS" : "GT:GQ:DP:AD:PL") << "\t";
        ls << fs.prob_gt << ":" << fs.prob_gq << ":" << gp.dp << ":" << gp.ad_ref << "," << gp.ad_alt
           << ":" << fs.prob_pl[0] << "," << (fs.prob_ploidy == 1 ? std::to_string(fs.prob_pl[2]) : (std::to_string(fs.prob_pl[1]) + "," + std::to_string(fs.prob_pl[2])));
        if (emit_ps) ls << ":" << fs.prob_ps;

        if (has_mat) {
            const auto& gm = gl_mat[i];
            ls << "\t" << fs.mat_gt << ":" << fs.mat_gq << ":" << gm.dp << ":" << gm.ad_ref << "," << gm.ad_alt
               << ":" << fs.mat_pl[0] << "," << (fs.mat_ploidy == 1 ? std::to_string(fs.mat_pl[2]) : (std::to_string(fs.mat_pl[1]) + "," + std::to_string(fs.mat_pl[2])));
            if (emit_ps) ls << ":.";
        }
        if (has_pat) {
            const auto& gf = gl_pat[i];
            ls << "\t" << fs.pat_gt << ":" << fs.pat_gq << ":" << gf.dp << ":" << gf.ad_ref << "," << gf.ad_alt
               << ":" << fs.pat_pl[0] << "," << (fs.pat_ploidy == 1 ? std::to_string(fs.pat_pl[2]) : (std::to_string(fs.pat_pl[1]) + "," + std::to_string(fs.pat_pl[2])));
            if (emit_ps) ls << ":.";
        }
        ls << "\n";
        buf_out += ls.str();
        if (buf_out.size() >= (1 << 19)) {
            emit_str(buf_out);
            buf_out.clear();
        }
    }
    if (!buf_out.empty()) emit_str(buf_out);

    if (write_bgzf) {
        if (bgzf_close(bgz.release()) != 0) throw std::runtime_error("bgzf_close failed on " + cfg.out_vcf);
        if (tbx_index_build(cfg.out_vcf.c_str(), 0, &tbx_conf_vcf) != 0) {
            throw std::runtime_error("tbx_index_build failed on " + cfg.out_vcf);
        }
    } else {
        ofs.flush();
        if (!ofs) throw std::runtime_error("Failed flushing output VCF: " + cfg.out_vcf);
        ofs.close();
    }

    summary.elapsed_s = omp_get_wtime() - t0;
    if (cfg.verbose) {
        std::cerr << "[CHIASM-TRIO] Done in " << std::fixed << std::setprecision(2) << summary.elapsed_s
                  << "s | total=" << summary.n_total_calls
                  << " (SNP=" << summary.n_snp << " MNV=" << summary.n_mnv
                  << " INDEL=" << summary.n_indel << " SV=" << summary.n_sv << ")"
                  << " | EVID(A+R=" << summary.n_asm_and_read << " A=" << summary.n_asm_only
                  << " R=" << summary.n_read_only << ")"
                  << " | INH(PAT=" << summary.n_paternal << " MAT=" << summary.n_maternal
                  << " BOTH=" << summary.n_both << " DNM=" << summary.n_denovo
                  << " MV=" << summary.n_mendelian_violation << ")\n";
    }
    return summary;
}

} // namespace chiasm
