#pragma once
// CHIASM Native C++20/OpenMP Minimizer-Chaining + 2-Piece Convex Affine Banded Aligner
// Lifts BOTH assembled diploid haplotypes (hap1/hap2) AND raw unaligned long reads
// (FASTQ / FASTA / uBAM / BAM) directly to a reference genome into sorted, indexed BAMs
// via htslib with zero external aligner or indexer binaries required.

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <deque>
#include <exception>
#include <fstream>
#include <iostream>
#include <limits>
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
#include <unordered_map>
#include <utility>
#include <vector>
#include <queue>
#include <cstdio>
#include <zlib.h>
#include <htslib/sam.h>
#include <htslib/faidx.h>

namespace chiasm {

namespace align_detail {

// RAII guards for zlib / htslib C handles (zero leaks on any exception path!)
struct GzCloser { void operator()(gzFile g) const { if (g) gzclose(g); } };
using GzFilePtr = std::unique_ptr<gzFile_s, GzCloser>;

struct SamCloserLocal { void operator()(samFile* f) const { if (f) sam_close(f); } };
using SamFileLocalPtr = std::unique_ptr<samFile, SamCloserLocal>;

struct HdrDestroyerLocal { void operator()(bam_hdr_t* h) const { if (h) bam_hdr_destroy(h); } };
using BamHdrLocalPtr = std::unique_ptr<bam_hdr_t, HdrDestroyerLocal>;

struct BamDestroyerLocal { void operator()(bam1_t* b) const { if (b) bam_destroy1(b); } };
using Bam1LocalPtr = std::unique_ptr<bam1_t, BamDestroyerLocal>;

// Unified 2-piece convex affine-gap scoring objective used consistently across DP, Z-drop, and AS calculation
static constexpr int SC_MATCH = 1;
static constexpr int SC_MISMATCH = -4;
static constexpr int SC_O1 = 6;
static constexpr int SC_E1 = 2;
static constexpr int SC_O2 = 26;
static constexpr int SC_E2 = 1;
static constexpr int SC_ZDROP = 200;

static inline uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static inline int base2bit(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

static inline char comp_nt(char c) {
    switch (c) {
        case 'A': case 'a': return 'T';
        case 'C': case 'c': return 'G';
        case 'G': case 'g': return 'C';
        case 'T': case 't': return 'A';
        default: return 'N';
    }
}

static inline std::string revcomp_seq(const std::string& s) {
    std::string r(s.size(), 'N');
    for (size_t i = 0; i < s.size(); ++i) r[i] = comp_nt(s[s.size() - 1 - i]);
    return r;
}

static inline char upper_nt(char c) {
    switch (c) {
        case 'a': case 'A': return 'A';
        case 'c': case 'C': return 'C';
        case 'g': case 'G': return 'G';
        case 't': case 'T': return 'T';
        default: return 'N';
    }
}

struct QuerySeq {
    std::string name;
    std::string seq;
    std::string qual; // Phred+33 ASCII (empty => missing quality '*' in BAM for assemblies)
};

static inline bool gz_readline_fast(gzFile gz, std::string& line, std::vector<char>& buf) {
    line.clear();
    while (true) {
        char* r = gzgets(gz, buf.data(), (int)buf.size());
        if (!r) return !line.empty();
        size_t len = std::strlen(r);
        if (len > 0 && r[len - 1] == '\n') {
            --len;
            if (len > 0 && r[len - 1] == '\r') --len;
            line.append(r, len);
            return true;
        }
        line.append(r, len);
        if (gzeof(gz)) return !line.empty();
    }
}

static inline void check_gz_eof(GzFilePtr& gz, const std::string& path) {
    int gz_err = Z_OK;
    gzerror(gz.get(), &gz_err);
    bool eof_ok = (gzeof(gz.get()) != 0) && (gz_err == Z_OK || gz_err == Z_STREAM_END);
    int close_rc = gzclose(gz.release());
    if (!eof_ok || close_rc != Z_OK) {
        throw std::runtime_error("Corrupt or truncated input stream: " + path);
    }
}

static inline bool is_bam_or_sam_file(const std::string& path) {
    GzFilePtr gz(gzopen(path.c_str(), "rb"));
    if (!gz) return false;
    char magic[4] = {0, 0, 0, 0};
    int r = gzread(gz.get(), magic, 4);
    if (r == 4 && std::memcmp(magic, "BAM\1", 4) == 0) return true;
    // Require exact 4-byte SAM header tags with trailing tab so FASTQ read names like @HD001 never misclassify!
    if (r == 4 && (std::memcmp(magic, "@HD\t", 4) == 0 || std::memcmp(magic, "@SQ\t", 4) == 0)) return true;
    return false;
}

static inline std::vector<QuerySeq> load_query_sequences(const std::string& path) {
    std::vector<QuerySeq> out;
    if (is_bam_or_sam_file(path)) {
        SamFileLocalPtr fp(sam_open(path.c_str(), "r"));
        if (!fp) throw std::runtime_error("Cannot open BAM/uBAM input: " + path);
        BamHdrLocalPtr hdr(sam_hdr_read(fp.get()));
        if (!hdr) throw std::runtime_error("Cannot read BAM/uBAM header: " + path);
        Bam1LocalPtr b(bam_init1());
        int rc = 0;
        while ((rc = sam_read1(fp.get(), hdr.get(), b.get())) >= 0) {
            if (b->core.flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY)) continue;
            int32_t l_seq = b->core.l_qseq;
            if (l_seq <= 0) continue;
            QuerySeq qs;
            qs.name = bam_get_qname(b.get());
            qs.seq.resize((size_t)l_seq);
            uint8_t* bseq = bam_get_seq(b.get());
            for (int32_t i = 0; i < l_seq; ++i) qs.seq[(size_t)i] = seq_nt16_str[bam_seqi(bseq, i)];
            uint8_t* bqual = bam_get_qual(b.get());
            if (bqual[0] != 0xFFu) {
                qs.qual.resize((size_t)l_seq);
                for (int32_t i = 0; i < l_seq; ++i) {
                    uint8_t qv = bqual[i] > 93 ? 93 : bqual[i];
                    qs.qual[(size_t)i] = (char)(qv + 33);
                }
            }
            if ((b->core.flag & BAM_FREVERSE) && !(b->core.flag & BAM_FUNMAP)) {
                qs.seq = revcomp_seq(qs.seq);
                if (!qs.qual.empty()) std::reverse(qs.qual.begin(), qs.qual.end());
            }
            out.push_back(std::move(qs));
        }
        if (rc < -1) throw std::runtime_error("Corrupt or truncated BAM/uBAM stream: " + path);
        return out;
    }

    GzFilePtr gz(gzopen(path.c_str(), "rb"));
    if (!gz) throw std::runtime_error("Cannot open query sequence file: " + path);
    gzbuffer(gz.get(), 1 << 20);
    std::vector<char> buf(65536);
    std::string line;
    while (gz_readline_fast(gz.get(), line, buf)) {
        if (line.empty()) continue;
        if (line[0] == '@') {
            std::string seq, plus, qual;
            if (!gz_readline_fast(gz.get(), seq, buf)) break;
            if (!gz_readline_fast(gz.get(), plus, buf)) break;
            if (!gz_readline_fast(gz.get(), qual, buf)) break;
            if (seq.empty()) continue;
            QuerySeq qs;
            size_t sp = line.find_first_of(" \t", 1);
            qs.name = (sp == std::string::npos) ? line.substr(1) : line.substr(1, sp - 1);
            for (char& c : seq) c = upper_nt(c);
            qs.seq = std::move(seq);
            if (qual.size() == qs.seq.size()) qs.qual = std::move(qual);
            out.push_back(std::move(qs));
        } else if (line[0] == '>') {
            QuerySeq cur;
            size_t sp = line.find_first_of(" \t", 1);
            cur.name = (sp == std::string::npos) ? line.substr(1) : line.substr(1, sp - 1);
            while (gz_readline_fast(gz.get(), line, buf)) {
                if (line.empty()) continue;
                if (line[0] == '>') {
                    if (!cur.seq.empty()) out.push_back(std::move(cur));
                    cur = QuerySeq{};
                    size_t sp2 = line.find_first_of(" \t", 1);
                    cur.name = (sp2 == std::string::npos) ? line.substr(1) : line.substr(1, sp2 - 1);
                } else {
                    for (char c : line) cur.seq.push_back(upper_nt(c));
                }
            }
            if (!cur.seq.empty()) out.push_back(std::move(cur));
            break;
        }
    }
    check_gz_eof(gz, path);
    return out;
}

// =============================================================================

struct StreamingQueryReader {
    std::string path;
    bool is_sam = false;
    bool eof_reached = false;
    bool header_checked = false;
    SamFileLocalPtr sam_fp;
    BamHdrLocalPtr sam_hdr;
    Bam1LocalPtr sam_b;
    GzFilePtr gz;
    std::vector<char> buf;
    std::string pending_line;
    bool has_pending = false;

    explicit StreamingQueryReader(const std::string& p) : path(p), buf(65536) {
        is_sam = is_bam_or_sam_file(path);
        if (is_sam) {
            sam_fp.reset(sam_open(path.c_str(), "r"));
            if (!sam_fp) throw std::runtime_error("Cannot open BAM/uBAM input: " + path);
            sam_hdr.reset(sam_hdr_read(sam_fp.get()));
            if (!sam_hdr) throw std::runtime_error("Cannot read BAM/uBAM header: " + path);
            sam_b.reset(bam_init1());
        } else {
            gz.reset(gzopen(path.c_str(), "rb"));
            if (!gz) throw std::runtime_error("Cannot open query sequence file: " + path);
            gzbuffer(gz.get(), 1 << 20);
        }
    }

    size_t next_batch(std::vector<QuerySeq>& out, size_t max_bases) {
        out.clear();
        if (eof_reached) return 0;
        size_t tot_bases = 0;

        if (is_sam) {
            int rc = 0;
            while (tot_bases < max_bases && (rc = sam_read1(sam_fp.get(), sam_hdr.get(), sam_b.get())) >= 0) {
                if (sam_b->core.flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY)) continue;
                int32_t l_seq = sam_b->core.l_qseq;
                if (l_seq <= 0) continue;
                QuerySeq qs;
                qs.name = bam_get_qname(sam_b.get());
                qs.seq.resize((size_t)l_seq);
                uint8_t* bseq = bam_get_seq(sam_b.get());
                for (int32_t i = 0; i < l_seq; ++i) qs.seq[(size_t)i] = seq_nt16_str[bam_seqi(bseq, i)];
                uint8_t* bqual = bam_get_qual(sam_b.get());
                if (bqual[0] != 0xFFu) {
                    qs.qual.resize((size_t)l_seq);
                    for (int32_t i = 0; i < l_seq; ++i) {
                        uint8_t qv = bqual[i] > 93 ? 93 : bqual[i];
                        qs.qual[(size_t)i] = (char)(qv + 33);
                    }
                }
                if ((sam_b->core.flag & BAM_FREVERSE) && !(sam_b->core.flag & BAM_FUNMAP)) {
                    qs.seq = revcomp_seq(qs.seq);
                    if (!qs.qual.empty()) std::reverse(qs.qual.begin(), qs.qual.end());
                }
                tot_bases += qs.seq.size();
                out.push_back(std::move(qs));
            }
            if (rc < -1) throw std::runtime_error("Corrupt or truncated BAM/uBAM stream: " + path);
            if (rc == -1) eof_reached = true;
            return out.size();
        }

        std::string line;
        while (tot_bases < max_bases) {
            if (has_pending) {
                line = std::move(pending_line);
                has_pending = false;
            } else {
                if (!gz_readline_fast(gz.get(), line, buf)) {
                    eof_reached = true;
                    check_gz_eof(gz, path);
                    break;
                }
            }
            if (line.empty()) continue;
            if (line[0] == '@') {
                std::string seq, plus, qual;
                if (!gz_readline_fast(gz.get(), seq, buf) ||
                    !gz_readline_fast(gz.get(), plus, buf) ||
                    !gz_readline_fast(gz.get(), qual, buf)) {
                    eof_reached = true;
                    check_gz_eof(gz, path);
                    break;
                }
                if (seq.empty()) continue;
                QuerySeq qs;
                size_t sp = line.find_first_of(" \t", 1);
                qs.name = (sp == std::string::npos) ? line.substr(1) : line.substr(1, sp - 1);
                for (char& c : seq) c = upper_nt(c);
                qs.seq = std::move(seq);
                if (qual.size() == qs.seq.size()) qs.qual = std::move(qual);
                tot_bases += qs.seq.size();
                out.push_back(std::move(qs));
            } else if (line[0] == '>') {
                QuerySeq cur;
                size_t sp = line.find_first_of(" \t", 1);
                cur.name = (sp == std::string::npos) ? line.substr(1) : line.substr(1, sp - 1);
                while (gz_readline_fast(gz.get(), line, buf)) {
                    if (line.empty()) continue;
                    if (line[0] == '>') {
                        pending_line = std::move(line);
                        has_pending = true;
                        break;
                    }
                    for (char c : line) cur.seq.push_back(upper_nt(c));
                }
                if (!has_pending) {
                    eof_reached = true;
                    check_gz_eof(gz, path);
                }
                if (!cur.seq.empty()) {
                    tot_bases += cur.seq.size();
                    out.push_back(std::move(cur));
                }
                if (eof_reached) break;
            }
        }
        return out.size();
    }
};

// Canonical (w=10, k=19) Minimizer Extraction in O(L) with Monotonic Deque
// =============================================================================
static constexpr int MM_K = 19;
static constexpr int MM_W = 10;
static constexpr uint64_t MM_MASK = (1ULL << (2 * MM_K)) - 1ULL;

struct Minimizer {
    uint64_t key;
    uint32_t pos;
    uint8_t strand;
};

static inline void extract_minimizers(const std::string& seq, std::vector<Minimizer>& out) {
    out.clear();
    const size_t L = seq.size();
    if (L < (size_t)MM_K) return;
    out.reserve((L * 2) / (MM_W + 1) + 16);

    struct Entry { uint64_t hash; uint64_t key; uint32_t pos; uint8_t strand; };
    std::deque<Entry> dq;

    uint64_t fwd = 0, rev = 0;
    int run = 0;
    uint32_t last_emitted_pos = UINT32_MAX;

    for (size_t i = 0; i < L; ++i) {
        int b = base2bit(seq[i]);
        if (b < 0) { fwd = 0; rev = 0; run = 0; dq.clear(); continue; }
        fwd = ((fwd << 2) | (uint64_t)b) & MM_MASK;
        rev = (rev >> 2) | ((uint64_t)(3 - b) << (2 * (MM_K - 1)));
        if (++run < MM_K) continue;

        uint32_t kpos = (uint32_t)(i + 1 - MM_K);
        if (fwd == rev) continue;
        uint8_t strand = (fwd < rev) ? 0 : 1;
        uint64_t ck = strand ? rev : fwd;
        uint64_t h = splitmix64(ck);

        while (!dq.empty() && dq.back().hash > h) dq.pop_back();
        dq.push_back({h, ck, kpos, strand});

        uint32_t win_start = (kpos >= (uint32_t)(MM_W - 1)) ? (kpos - (uint32_t)(MM_W - 1)) : 0;
        while (!dq.empty() && dq.front().pos < win_start) dq.pop_front();

        if (run >= MM_K + MM_W - 1 && !dq.empty()) {
            const auto& mn = dq.front();
            if (mn.pos != last_emitted_pos) {
                out.push_back({mn.key, mn.pos, mn.strand});
                last_emitted_pos = mn.pos;
            }
        }
    }
    if (out.empty() && !dq.empty()) {
        out.push_back({dq.front().key, dq.front().pos, dq.front().strand});
    }
}

struct RefContig {
    std::string name;
    std::string seq;
};

struct MinimizerIndex {
    std::vector<RefContig> refs;
    std::vector<uint64_t> uniq_keys;
    std::vector<uint64_t> offsets;   // 64-bit offsets support arbitrary multi-Gb references
    std::vector<uint64_t> locs;      // (tid << 33) | (pos << 1) | strand
    std::array<uint32_t, 65537> bucket_beg{};
    uint32_t max_occ = 500;

    static inline uint64_t pack_loc(uint32_t tid, uint32_t pos, uint8_t strand) {
        return ((uint64_t)tid << 33) | ((uint64_t)pos << 1) | (uint64_t)(strand & 1u);
    }
    static inline uint32_t loc_tid(uint64_t v) { return (uint32_t)(v >> 33); }
    static inline uint32_t loc_pos(uint64_t v) { return (uint32_t)((v >> 1) & 0xFFFFFFFFULL); }
    static inline uint8_t  loc_strand(uint64_t v) { return (uint8_t)(v & 1ULL); }
    static inline uint32_t key_bucket(uint64_t key) { return (uint32_t)(splitmix64(key) >> 48); }

    void build(const std::string& ref_fasta, [[maybe_unused]] int n_threads) {
        refs.clear();
        GzFilePtr gz(gzopen(ref_fasta.c_str(), "rb"));
        if (!gz) throw std::runtime_error("Cannot open reference FASTA: " + ref_fasta);
        gzbuffer(gz.get(), 1 << 20);
        std::vector<char> buf(65536);
        std::string line;
        RefContig cur;
        while (gz_readline_fast(gz.get(), line, buf)) {
            if (line.empty()) continue;
            if (line[0] == '>') {
                if (!cur.name.empty()) refs.push_back(std::move(cur));
                cur = RefContig{};
                size_t sp = line.find_first_of(" \t", 1);
                cur.name = (sp == std::string::npos) ? line.substr(1) : line.substr(1, sp - 1);
            } else {
                for (char c : line) cur.seq.push_back(upper_nt(c));
            }
        }
        if (!cur.name.empty()) refs.push_back(std::move(cur));
        check_gz_eof(gz, ref_fasta);
        if (refs.empty()) throw std::runtime_error("Reference FASTA is empty: " + ref_fasta);

        std::vector<std::vector<std::pair<uint64_t, uint64_t>>> per_ref(refs.size());
        #pragma omp parallel for num_threads(std::max(1, n_threads)) schedule(dynamic, 1)
        for (size_t tid = 0; tid < refs.size(); ++tid) {
            std::vector<Minimizer> mms;
            extract_minimizers(refs[tid].seq, mms);
            auto& dst = per_ref[tid];
            dst.reserve(mms.size());
            for (const auto& m : mms) dst.emplace_back(m.key, pack_loc((uint32_t)tid, m.pos, m.strand));
        }

        constexpr uint32_t NB = 65536;
        constexpr uint32_t N_PART = 64;
        std::array<std::vector<std::pair<uint64_t, uint64_t>>, N_PART> parts;
        for (size_t tid = 0; tid < refs.size(); ++tid) {
            for (const auto& kv : per_ref[tid]) parts[key_bucket(kv.first) >> 10].push_back(kv);
            per_ref[tid].clear();
            per_ref[tid].shrink_to_fit();
        }

        std::array<std::vector<uint64_t>, N_PART> p_keys;
        std::array<std::vector<uint32_t>, N_PART> p_cnts;
        std::array<std::vector<uint64_t>, N_PART> p_locs;

        #pragma omp parallel for num_threads(std::max(1, n_threads)) schedule(dynamic, 1)
        for (uint32_t p = 0; p < N_PART; ++p) {
            auto& vec = parts[p];
            std::sort(vec.begin(), vec.end(), [](const auto& a, const auto& b) {
                uint32_t ba = key_bucket(a.first);
                uint32_t bb = key_bucket(b.first);
                if (ba != bb) return ba < bb;
                if (a.first != b.first) return a.first < b.first;
                return a.second < b.second;
            });
            auto& pk = p_keys[p];
            auto& pc = p_cnts[p];
            auto& pl = p_locs[p];
            pk.reserve(vec.size() / 2 + 16);
            pc.reserve(vec.size() / 2 + 16);
            pl.reserve(vec.size());
            size_t i = 0;
            while (i < vec.size()) {
                uint64_t k = vec[i].first;
                size_t j = i;
                while (j < vec.size() && vec[j].first == k) {
                    pl.push_back(vec[j].second);
                    ++j;
                }
                pk.push_back(k);
                pc.push_back((uint32_t)(j - i));
                i = j;
            }
            vec.clear();
            vec.shrink_to_fit();
        }

        size_t tot_k = 0, tot_l = 0;
        for (uint32_t p = 0; p < N_PART; ++p) {
            tot_k += p_keys[p].size();
            tot_l += p_locs[p].size();
        }
        uniq_keys.reserve(tot_k);
        offsets.reserve(tot_k + 1);
        locs.reserve(tot_l);
        offsets.push_back(0);

        std::vector<uint32_t> occ_sample;
        occ_sample.reserve(std::min<size_t>(tot_k, 500000));
        size_t sample_step = std::max<size_t>(1, tot_k / 500000);
        size_t global_idx = 0;

        for (uint32_t p = 0; p < N_PART; ++p) {
            for (size_t i = 0; i < p_keys[p].size(); ++i) {
                uniq_keys.push_back(p_keys[p][i]);
                offsets.push_back(offsets.back() + (uint64_t)p_cnts[p][i]);
                if ((global_idx++ % sample_step) == 0) occ_sample.push_back(p_cnts[p][i]);
            }
            locs.insert(locs.end(), p_locs[p].begin(), p_locs[p].end());
            p_keys[p].clear(); p_cnts[p].clear(); p_locs[p].clear();
        }

        bucket_beg.fill((uint32_t)uniq_keys.size());
        for (uint32_t i = 0; i < (uint32_t)uniq_keys.size(); ++i) {
            uint32_t b = key_bucket(uniq_keys[i]);
            if (bucket_beg[b] == (uint32_t)uniq_keys.size()) bucket_beg[b] = i;
        }
        bucket_beg[NB] = (uint32_t)uniq_keys.size();
        for (int b = (int)NB - 1; b >= 0; --b) {
            if (bucket_beg[b] == (uint32_t)uniq_keys.size()) bucket_beg[b] = bucket_beg[b + 1];
        }

        // Frequency cap: empirical 99.98th percentile bounded in [128, 1024] for repeat masking
        if (!occ_sample.empty()) {
            std::sort(occ_sample.begin(), occ_sample.end());
            uint32_t p9998 = occ_sample[std::min(occ_sample.size() - 1, (occ_sample.size() * 9998) / 10000)];
            max_occ = std::clamp<uint32_t>(p9998, 128u, 1024u);
        } else {
            max_occ = 500;
        }
    }

    inline std::pair<const uint64_t*, uint32_t> lookup(uint64_t key) const {
        uint32_t b = key_bucket(key);
        uint32_t lo = bucket_beg[b];
        uint32_t hi = bucket_beg[b + 1];
        while (lo < hi) {
            uint32_t mid = (lo + hi) >> 1;
            uint64_t mk = uniq_keys[mid];
            if (mk < key) lo = mid + 1;
            else if (mk > key) hi = mid;
            else {
                uint64_t beg = offsets[mid];
                uint32_t cnt = (uint32_t)(offsets[mid + 1] - beg);
                return {locs.data() + beg, cnt};
            }
        }
        return {nullptr, 0};
    }
};

struct Anchor {
    uint32_t tid;
    uint32_t rpos;
    uint32_t qpos;
    uint8_t is_rev;
};

struct Chain {
    uint32_t tid = 0;
    uint8_t is_rev = 0;
    int32_t score = 0;
    uint32_t q_beg = 0, q_end = 0;
    uint32_t r_beg = 0, r_end = 0;
    std::vector<std::pair<uint32_t, uint32_t>> anchors;
    uint8_t mapq = 60;
    bool is_primary = true;
    int32_t comp_score = 0;
    uint32_t comp_tid = 0;
    uint8_t comp_is_rev = 0;
    std::vector<std::pair<uint32_t, uint32_t>> comp_anchors;
};

static inline std::vector<Chain> chain_query(
    const MinimizerIndex& idx,
    const std::string& qseq,
    bool is_assembly_contig
) {
    std::vector<Chain> out;
    const uint32_t qlen = (uint32_t)qseq.size();
    if (qlen < (uint32_t)MM_K) return out;

    std::vector<Minimizer> qmms;
    extract_minimizers(qseq, qmms);
    if (qmms.empty()) return out;
    constexpr size_t MAX_Q_MINIMIZERS = 1000000ULL;
    if (qmms.size() > MAX_Q_MINIMIZERS) {
        size_t stride = (qmms.size() + MAX_Q_MINIMIZERS - 1) / MAX_Q_MINIMIZERS;
        std::vector<Minimizer> thinned;
        thinned.reserve(qmms.size() / stride + 2);
        for (size_t i = 0; i < qmms.size(); i += stride) thinned.push_back(qmms[i]);
        if (thinned.back().pos != qmms.back().pos) thinned.push_back(qmms.back());
        qmms.swap(thinned);
    }

    std::vector<Anchor> ancs;
    ancs.reserve(qmms.size() * 2);
    for (const auto& m : qmms) {
        auto [ptr, cnt] = idx.lookup(m.key);
        if (cnt == 0 || cnt > idx.max_occ) continue;
        for (uint32_t i = 0; i < cnt; ++i) {
            uint64_t lv = ptr[i];
            uint32_t tid = MinimizerIndex::loc_tid(lv);
            uint32_t rpos = MinimizerIndex::loc_pos(lv);
            uint8_t rstr = MinimizerIndex::loc_strand(lv);
            uint8_t is_rev = (rstr != m.strand) ? 1 : 0;
            uint32_t qpos_adj = is_rev ? (qlen - m.pos - (uint32_t)MM_K) : m.pos;
            ancs.push_back({tid, rpos, qpos_adj, is_rev});
        }
    }
    if (ancs.empty()) return out;

    std::sort(ancs.begin(), ancs.end(), [](const Anchor& a, const Anchor& b) {
        if (a.tid != b.tid) return a.tid < b.tid;
        if (a.is_rev != b.is_rev) return a.is_rev < b.is_rev;
        if (a.rpos != b.rpos) return a.rpos < b.rpos;
        return a.qpos < b.qpos;
    });
    ancs.erase(std::unique(ancs.begin(), ancs.end(), [](const Anchor& a, const Anchor& b) {
        return a.tid == b.tid && a.is_rev == b.is_rev && a.rpos == b.rpos && a.qpos == b.qpos;
    }), ancs.end());

    const int32_t MAX_GAP = is_assembly_contig ? 100000 : 50000;
    const int MAX_LOOKBACK = 64;
    const int MAX_SKIP = 25;
    const int32_t MIN_CHAIN_SCORE = is_assembly_contig ? 100 : 60;

    std::vector<Chain> raw_chains;
    size_t g_beg = 0;
    while (g_beg < ancs.size()) {
        size_t g_end = g_beg + 1;
        while (g_end < ancs.size() && ancs[g_end].tid == ancs[g_beg].tid &&
               ancs[g_end].is_rev == ancs[g_beg].is_rev) {
            ++g_end;
        }
        const size_t n = g_end - g_beg;
        if (n < 3) { g_beg = g_end; continue; }

        std::vector<int32_t> f(n, MM_K);
        std::vector<int32_t> pred(n, -1);

        for (size_t i = 0; i < n; ++i) {
            const Anchor& ai = ancs[g_beg + i];
            int32_t best_f = MM_K;
            int32_t best_j = -1;
            int n_skip = 0;
            size_t j_lo = (i > (size_t)MAX_LOOKBACK) ? (i - MAX_LOOKBACK) : 0;
            for (int64_t j = (int64_t)i - 1; j >= (int64_t)j_lo; --j) {
                const Anchor& aj = ancs[g_beg + (size_t)j];
                int32_t dr = (int32_t)ai.rpos - (int32_t)aj.rpos;
                if (dr > MAX_GAP) break;
                if (dr <= 0) continue;
                int32_t dq = (int32_t)ai.qpos - (int32_t)aj.qpos;
                if (dq <= 0 || dq > MAX_GAP) continue;
                int32_t dd = std::abs(dr - dq);
                if (dd > MAX_GAP) continue;
                int32_t gain = std::min({dr, dq, MM_K});
                int32_t pen = 0;
                if (dd > 0) {
                    pen = (int32_t)(0.01 * MM_K * dd + 0.5 * std::log2((double)dd + 1.0));
                }
                int32_t sc = f[(size_t)j] + gain - pen;
                if (sc > best_f) {
                    best_f = sc;
                    best_j = (int32_t)j;
                    n_skip = 0;
                } else if (++n_skip >= MAX_SKIP) {
                    break;
                }
            }
            f[i] = best_f;
            pred[i] = best_j;
        }

        std::vector<uint32_t> order(n);
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
            if (f[a] != f[b]) return f[a] > f[b];
            return a < b;
        });
        std::vector<uint8_t> used(n, 0);
        for (uint32_t end_idx : order) {
            if (f[end_idx] < MIN_CHAIN_SCORE || used[end_idx]) continue;
            std::vector<uint32_t> path;
            int32_t cur = (int32_t)end_idx;
            while (cur >= 0 && !used[(size_t)cur]) {
                path.push_back((uint32_t)cur);
                cur = pred[(size_t)cur];
            }
            if (path.size() < 3) continue;
            for (uint32_t p : path) used[p] = 1;
            std::reverse(path.begin(), path.end());

            Chain ch;
            ch.tid = ancs[g_beg].tid;
            ch.is_rev = ancs[g_beg].is_rev;
            ch.score = f[end_idx] - (cur >= 0 ? f[(size_t)cur] : 0);
            if (ch.score < MIN_CHAIN_SCORE) continue;
            ch.anchors.reserve(path.size());
            for (uint32_t p : path) {
                const auto& a = ancs[g_beg + p];
                ch.anchors.emplace_back(a.qpos, a.rpos);
            }
            ch.q_beg = ch.anchors.front().first;
            ch.q_end = ch.anchors.back().first + MM_K;
            ch.r_beg = ch.anchors.front().second;
            ch.r_end = ch.anchors.back().second + MM_K;
            raw_chains.push_back(std::move(ch));
        }

        g_beg = g_end;
    }

    if (raw_chains.empty()) return out;

    std::sort(raw_chains.begin(), raw_chains.end(), [](const Chain& a, const Chain& b) {
        if (a.score != b.score) return a.score > b.score;
        if (a.tid != b.tid) return a.tid < b.tid;
        if (a.r_beg != b.r_beg) return a.r_beg < b.r_beg;
        return a.is_rev < b.is_rev;
    });

    auto orig_qspan = [&](const Chain& c) -> std::pair<uint32_t, uint32_t> {
        if (!c.is_rev) return {c.q_beg, c.q_end};
        return {qlen - c.q_end, qlen - c.q_beg};
    };

    const size_t MAX_SUPP = is_assembly_contig ? 256 : 8;
    std::vector<int32_t> second_best(raw_chains.size(), 0);
    std::vector<size_t> second_idx(raw_chains.size(), SIZE_MAX);
    std::vector<uint8_t> kept(raw_chains.size(), 0);
    std::vector<std::pair<uint32_t, uint32_t>> kept_spans;

    for (size_t i = 0; i < raw_chains.size(); ++i) {
        auto [qb, qe] = orig_qspan(raw_chains[i]);
        uint32_t span = (qe > qb) ? (qe - qb) : 1;
        uint32_t ovl_bp = 0;
        size_t best_parent = SIZE_MAX;
        for (size_t k = 0; k < kept_spans.size(); ++k) {
            uint32_t ob = std::max(qb, kept_spans[k].first);
            uint32_t oe = std::min(qe, kept_spans[k].second);
            if (oe > ob) {
                uint32_t ov = oe - ob;
                if (ov > ovl_bp) { ovl_bp = ov; best_parent = k; }
            }
        }
        if (ovl_bp * 2 >= span) {
            if (best_parent != SIZE_MAX) {
                size_t kept_seen = 0;
                for (size_t m = 0; m < i; ++m) {
                    if (kept[m]) {
                        if (kept_seen == best_parent) {
                            if (raw_chains[i].score > second_best[m]) {
                                second_best[m] = raw_chains[i].score;
                                second_idx[m] = i;
                            }
                            break;
                        }
                        ++kept_seen;
                    }
                }
            }
            continue;
        }
        uint32_t min_supp_span = is_assembly_contig ? 2000u : 500u;
        if (!kept_spans.empty() && (span < min_supp_span || kept_spans.size() >= MAX_SUPP)) continue;
        kept[i] = 1;
        kept_spans.emplace_back(qb, qe);
    }

    bool first_kept = true;
    for (size_t i = 0; i < raw_chains.size(); ++i) {
        if (!kept[i]) continue;
        Chain ch = std::move(raw_chains[i]);
        ch.is_primary = first_kept;
        first_kept = false;
        double s1 = std::max(1.0, (double)ch.score);
        double s2 = (double)second_best[i];
        double ratio = std::clamp(1.0 - s2 / s1, 0.0, 1.0);
        // Smooth chain-ratio mapping quality estimate (refined by exact base-level AS when a competitor exists)
        double id_scale = std::clamp(std::log(s1 / 20.0) / 3.5, 0.25, 1.0);
        int mq = (int)std::llround(60.0 * ratio * id_scale);
        ch.mapq = (uint8_t)std::clamp(mq, 0, 60);
        // Whenever an overlapping competing alignment exists, attach it for unified base-level AS comparison
        if (second_idx[i] != SIZE_MAX) {
            const auto& comp = raw_chains[second_idx[i]];
            ch.comp_score = comp.score;
            ch.comp_tid = comp.tid;
            ch.comp_is_rev = comp.is_rev;
            ch.comp_anchors = comp.anchors;
        }
        out.push_back(std::move(ch));
    }
    return out;
}

// =============================================================================
// 2-Piece Convex Affine-Gap Banded Gotoh DP (Unified SC_MATCH..SC_E2 objective)
// + Hierarchical local k=13 re-anchoring for large anchor-free repeat gaps
// =============================================================================
static inline void push_cigar_op(std::vector<uint32_t>& cigar, uint32_t op, uint32_t len) {
    if (len == 0) return;
    if (!cigar.empty() && (cigar.back() & 0xFu) == op) {
        cigar.back() = (((cigar.back() >> 4) + len) << 4) | op;
    } else {
        cigar.push_back((len << 4) | op);
    }
}

static inline void align_gap_2piece(
    const char* q, int lq,
    const char* r, int lr,
    std::vector<uint32_t>& cigar,
    int depth = 0
);

// Hierarchical local k=13 exact sub-anchoring for any gap exceeding the exact full-DP budget (mq*mr > 500k).
// Returns true if local sub-anchors split the gap cleanly; false falls back to banded DP (<=4096 bp) or
// pure DEL+INS (>4096 bp, e.g. novel SVs or extreme pure-tandem arrays lacking unique 13-mers).
static inline bool align_large_gap_reanchor(
    const char* qm, int mq,
    const char* rm, int mr,
    std::vector<uint32_t>& cigar,
    int depth
) {
    constexpr int LK = 13;
    constexpr uint32_t LMASK = (1u << (2 * LK)) - 1u;
    if (depth >= 2 || mq < LK || mr < LK) return false;

    std::unordered_map<uint32_t, std::vector<int>> r_idx;
    r_idx.reserve((size_t)(mr / 2 + 16));
    uint32_t kv = 0;
    int run = 0;
    for (int j = 0; j < mr; ++j) {
        int b = base2bit(rm[j]);
        if (b < 0) { kv = 0; run = 0; continue; }
        kv = ((kv << 2) | (uint32_t)b) & LMASK;
        if (++run >= LK && (j & 1) == 0) {
            auto& v = r_idx[kv];
            if (v.size() < 8) v.push_back(j + 1 - LK);
        }
    }
    std::vector<std::pair<int, int>> hits;
    kv = 0; run = 0;
    for (int i = 0; i < mq; ++i) {
        int b = base2bit(qm[i]);
        if (b < 0) { kv = 0; run = 0; continue; }
        kv = ((kv << 2) | (uint32_t)b) & LMASK;
        if (++run >= LK) {
            auto it = r_idx.find(kv);
            if (it != r_idx.end() && it->second.size() <= 4) {
                int qp = i + 1 - LK;
                for (int rp : it->second) hits.emplace_back(rp, qp);
            }
        }
    }
    if (hits.size() < 3) return false;
    std::sort(hits.begin(), hits.end());
    const size_t nh = hits.size();
    std::vector<int> f(nh, LK), pred(nh, -1);
    int best_sc = 0, best_end = -1;
    for (size_t i = 0; i < nh; ++i) {
        int ri = hits[i].first, qi = hits[i].second;
        int bf = LK, bj = -1;
        size_t j_lo = (i > 64) ? (i - 64) : 0;
        for (int64_t j = (int64_t)i - 1; j >= (int64_t)j_lo; --j) {
            int dr = ri - hits[(size_t)j].first;
            int dq = qi - hits[(size_t)j].second;
            if (dr <= 0 || dq <= 0) continue;
            int dd = std::abs(dr - dq);
            int gain = std::min({dr, dq, LK});
            // Concave sub-linear gap penalty matching SC_O2/SC_E2 so large interior indels chain cleanly!
            int pen = (dd > 0) ? (int)(std::min(SC_O1 + SC_E1 * dd, SC_O2 + SC_E2 * dd) / 2) : 0;
            int sc = f[(size_t)j] + gain - pen;
            if (sc > bf) { bf = sc; bj = (int)j; }
        }
        f[i] = bf; pred[i] = bj;
        if (bf > best_sc) { best_sc = bf; best_end = (int)i; }
    }
    if (best_end < 0 || best_sc < 40) return false;
    std::vector<std::pair<int, int>> chain;
    for (int cur = best_end; cur >= 0; cur = pred[(size_t)cur]) chain.push_back(hits[(size_t)cur]);
    std::reverse(chain.begin(), chain.end());

    int cq = 0, cr = 0;
    for (const auto& [rp, qp] : chain) {
        if (qp < cq || rp < cr) continue;
        if (qp > cq || rp > cr) {
            align_gap_2piece(qm + cq, qp - cq, rm + cr, rp - cr, cigar, depth + 1);
        }
        int klen = std::min({LK, mq - qp, mr - rp});
        push_cigar_op(cigar, BAM_CMATCH, (uint32_t)klen);
        cq = qp + klen;
        cr = rp + klen;
    }
    if (cq < mq || cr < mr) {
        align_gap_2piece(qm + cq, mq - cq, rm + cr, mr - cr, cigar, depth + 1);
    }
    return true;
}

static inline void align_gap_2piece(
    const char* q, int lq,
    const char* r, int lr,
    std::vector<uint32_t>& cigar,
    int depth
) {
    // 1. Exact longest common prefix & suffix trim
    int lcp = 0;
    int lim = std::min(lq, lr);
    while (lcp < lim && q[lcp] == r[lcp]) ++lcp;
    int lcs = 0;
    while (lcs < lim - lcp && q[lq - 1 - lcs] == r[lr - 1 - lcs]) ++lcs;

    if (lcp > 0) push_cigar_op(cigar, BAM_CMATCH, (uint32_t)lcp);
    int mq = lq - lcp - lcs;
    int mr = lr - lcp - lcs;
    const char* qm = q + lcp;
    const char* rm = r + lcp;

    if (mq == 0 && mr == 0) {
        if (lcs > 0) push_cigar_op(cigar, BAM_CMATCH, (uint32_t)lcs);
        return;
    }
    if (mq == 0) {
        push_cigar_op(cigar, BAM_CDEL, (uint32_t)mr);
        if (lcs > 0) push_cigar_op(cigar, BAM_CMATCH, (uint32_t)lcs);
        return;
    }
    if (mr == 0) {
        push_cigar_op(cigar, BAM_CINS, (uint32_t)mq);
        if (lcs > 0) push_cigar_op(cigar, BAM_CMATCH, (uint32_t)lcs);
        return;
    }

    // Any gap exceeding exact full-DP budget (mq*mr > 500k): first try local k=13 re-anchoring!
    // If no unique local k=13 anchors exist (e.g. novel SV or pure tandem array): banded DP up to 4096 bp, else DEL+INS.
    if ((int64_t)mq * (int64_t)mr > 500000) {
        if (align_large_gap_reanchor(qm, mq, rm, mr, cigar, depth)) {
            if (lcs > 0) push_cigar_op(cigar, BAM_CMATCH, (uint32_t)lcs);
            return;
        }
        if (std::max(mq, mr) > 4096) {
            if (mr > 0) push_cigar_op(cigar, BAM_CDEL, (uint32_t)mr);
            if (mq > 0) push_cigar_op(cigar, BAM_CINS, (uint32_t)mq);
            if (lcs > 0) push_cigar_op(cigar, BAM_CMATCH, (uint32_t)lcs);
            return;
        }
    }

    // 2-piece convex affine-gap banded Gotoh DP (unified SC_MATCH..SC_E2)
    constexpr int NEG_INF = -100000000;
    // Full exact DP for moderate gaps (<= 500k cells); generous adaptive band for larger gaps
    int bw = std::max(std::abs(mr - mq) + 64, std::min(512, std::max(mq, mr) / 2 + 64));
    if ((int64_t)mq * (int64_t)mr <= 500000) bw = std::max(mq, mr) + 2;

    const int W = 2 * bw + 1;
    auto col_c = [&](int i) -> int { return (int)((int64_t)i * mr / std::max(1, mq)); };

    std::vector<int> H(W, NEG_INF), E1v(W, NEG_INF), E2v(W, NEG_INF);
    std::vector<int> Hn(W, NEG_INF), E1n(W, NEG_INF), E2n(W, NEG_INF);
    // Backtrack bits: bits 0..2 = H state (0=diag, 1=F1/del1, 2=F2/del2, 3=E1/ins1, 4=E2/ins2),
    // bit 3 = F1 ext, bit 4 = F2 ext, bit 5 = E1 ext, bit 6 = E2 ext
    std::vector<uint8_t> bt((size_t)(mq + 1) * (size_t)W, 0);

    for (int j = 0; j <= std::min(mr, bw); ++j) {
        int k = j + bw;
        if (j == 0) {
            H[k] = 0;
        } else {
            int d1 = -(SC_O1 + SC_E1 * j);
            int d2 = -(SC_O2 + SC_E2 * j);
            if (d1 >= d2) { H[k] = d1; bt[k] = 1; }
            else          { H[k] = d2; bt[k] = 2; }
            if (j > 1) bt[k] |= (1u << 3) | (1u << 4);
        }
    }

    for (int i = 1; i <= mq; ++i) {
        int c_prev = col_c(i - 1);
        int c_cur  = col_c(i);
        int j_lo = std::max(0, c_cur - bw);
        int j_hi = std::min(mr, c_cur + bw);
        std::fill(Hn.begin(), Hn.end(), NEG_INF);
        std::fill(E1n.begin(), E1n.end(), NEG_INF);
        std::fill(E2n.begin(), E2n.end(), NEG_INF);

        int f1 = NEG_INF, f2 = NEG_INF;
        size_t row_off = (size_t)i * (size_t)W;

        for (int j = j_lo; j <= j_hi; ++j) {
            int k = j - c_cur + bw;
            uint8_t b = 0;

            int kp = j - c_prev + bw;
            int e1_cur = NEG_INF, e2_cur = NEG_INF;
            if (kp >= 0 && kp < W) {
                int o1_v = H[kp] - SC_O1 - SC_E1;
                int x1_v = E1v[kp] - SC_E1;
                if (x1_v >= o1_v) { e1_cur = x1_v; b |= (1u << 5); }
                else              { e1_cur = o1_v; }

                int o2_v = H[kp] - SC_O2 - SC_E2;
                int x2_v = E2v[kp] - SC_E2;
                if (x2_v >= o2_v) { e2_cur = x2_v; b |= (1u << 6); }
                else              { e2_cur = o2_v; }
            }
            E1n[k] = e1_cur;
            E2n[k] = e2_cur;

            if (j > j_lo) {
                int h_left = Hn[k - 1];
                int o1_h = h_left - SC_O1 - SC_E1;
                int x1_h = f1 - SC_E1;
                if (x1_h >= o1_h) { f1 = x1_h; b |= (1u << 3); }
                else              { f1 = o1_h; }

                int o2_h = h_left - SC_O2 - SC_E2;
                int x2_h = f2 - SC_E2;
                if (x2_h >= o2_h) { f2 = x2_h; b |= (1u << 4); }
                else              { f2 = o2_h; }
            } else {
                f1 = NEG_INF; f2 = NEG_INF;
            }

            int h_best = NEG_INF;
            uint8_t st = 0;
            if (j > 0) {
                int kd = (j - 1) - c_prev + bw;
                if (kd >= 0 && kd < W && H[kd] > NEG_INF / 2) {
                    h_best = H[kd] + ((qm[i - 1] == rm[j - 1]) ? SC_MATCH : SC_MISMATCH);
                    st = 0;
                }
            }
            if (f1 > h_best) { h_best = f1; st = 1; }
            if (f2 > h_best) { h_best = f2; st = 2; }
            if (e1_cur > h_best) { h_best = e1_cur; st = 3; }
            if (e2_cur > h_best) { h_best = e2_cur; st = 4; }

            Hn[k] = h_best;
            bt[row_off + (size_t)k] = b | st;
        }
        H.swap(Hn); E1v.swap(E1n); E2v.swap(E2n);
    }

    std::vector<uint32_t> rev_ops;
    rev_ops.reserve((size_t)(mq + mr));
    int i = mq, j = mr, state = 0;
    while (i > 0 || j > 0) {
        int c_cur = col_c(i);
        int k = j - c_cur + bw;
        if (k < 0 || k >= W) break;
        uint8_t b = bt[(size_t)i * (size_t)W + (size_t)k];
        if (state == 0) state = (int)(b & 7u);
        if (state == 0) {
            if (i <= 0 || j <= 0) break;
            rev_ops.push_back(BAM_CMATCH);
            --i; --j;
        } else if (state == 1) {
            rev_ops.push_back(BAM_CDEL);
            state = (b & (1u << 3)) ? 1 : 0;
            --j;
        } else if (state == 2) {
            rev_ops.push_back(BAM_CDEL);
            state = (b & (1u << 4)) ? 2 : 0;
            --j;
        } else if (state == 3) {
            rev_ops.push_back(BAM_CINS);
            state = (b & (1u << 5)) ? 3 : 0;
            --i;
        } else {
            rev_ops.push_back(BAM_CINS);
            state = (b & (1u << 6)) ? 4 : 0;
            --i;
        }
    }
    while (i > 0) { rev_ops.push_back(BAM_CINS); --i; }
    while (j > 0) { rev_ops.push_back(BAM_CDEL); --j; }

    for (auto it = rev_ops.rbegin(); it != rev_ops.rend(); ++it) push_cigar_op(cigar, *it, 1);
    if (lcs > 0) push_cigar_op(cigar, BAM_CMATCH, (uint32_t)lcs);
}

// Terminal banded Z-drop extension (unified SC_MATCH/SC_MISMATCH/SC_O1/SC_E1/SC_ZDROP objective)
static inline std::pair<int, int> extend_terminal_zdrop(
    const char* q, int max_q,
    const char* r, int max_r,
    int dir,
    std::vector<uint32_t>& ops_out
) {
    ops_out.clear();
    int lim_q = std::min(max_q, 600);
    int lim_r = std::min(max_r, 600);
    if (lim_q <= 0 || lim_r <= 0) return {0, 0};

    int eq = 0;
    int lim = std::min(lim_q, lim_r);
    while (eq < lim && q[dir * eq] == r[dir * eq]) ++eq;
    if (eq == lim_q || eq == lim_r) {
        if (eq > 0) push_cigar_op(ops_out, BAM_CMATCH, (uint32_t)eq);
        return {eq, eq};
    }

    constexpr int BW = 48;
    constexpr int NEG_INF = -100000000;
    const int W = 2 * BW + 1;
    std::vector<int> H(W, NEG_INF), E(W, NEG_INF), Hn(W, NEG_INF), En(W, NEG_INF);
    std::vector<uint8_t> bt((size_t)(lim_q + 1) * (size_t)W, 0);

    H[BW] = 0;
    for (int j = 1; j <= std::min(lim_r, BW); ++j) {
        H[j + BW] = -(SC_O1 + SC_E1 * j);
        bt[j + BW] = 1 | (j > 1 ? 8u : 0u);
    }
    int best_sc = 0, best_i = 0, best_j = 0;

    for (int i = 1; i <= lim_q; ++i) {
        int j_lo = std::max(0, i - BW);
        int j_hi = std::min(lim_r, i + BW);
        std::fill(Hn.begin(), Hn.end(), NEG_INF);
        std::fill(En.begin(), En.end(), NEG_INF);
        int f = NEG_INF;
        int row_max = NEG_INF, row_best_j = j_lo;
        size_t ro = (size_t)i * (size_t)W;

        for (int j = j_lo; j <= j_hi; ++j) {
            int k = j - i + BW;
            uint8_t b = 0;
            int e_cur = NEG_INF;
            if (k + 1 < W) {
                int ov = H[k + 1] - SC_O1 - SC_E1;
                int xv = E[k + 1] - SC_E1;
                if (xv >= ov) { e_cur = xv; b |= 16u; }
                else e_cur = ov;
            }
            En[k] = e_cur;
            if (j > j_lo) {
                int oh = Hn[k - 1] - SC_O1 - SC_E1;
                int xh = f - SC_E1;
                if (xh >= oh) { f = xh; b |= 8u; }
                else f = oh;
            } else f = NEG_INF;
            int hb = NEG_INF;
            uint8_t st = 0;
            if (j > 0 && H[k] > NEG_INF / 2) {
                char qb = q[dir * (i - 1)];
                char rb = r[dir * (j - 1)];
                hb = H[k] + ((qb == rb) ? SC_MATCH : SC_MISMATCH);
                st = 0;
            }
            if (f > hb) { hb = f; st = 1; }
            if (e_cur > hb) { hb = e_cur; st = 2; }
            Hn[k] = hb;
            bt[ro + (size_t)k] = b | st;
            if (hb > row_max) { row_max = hb; row_best_j = j; }
        }
        H.swap(Hn); E.swap(En);
        if (row_max > best_sc) {
            best_sc = row_max;
            best_i = i;
            best_j = row_best_j;
        } else if (best_sc - row_max > SC_ZDROP) {
            break;
        }
    }
    if (best_sc <= 0 || best_i == 0 || best_j == 0) return {0, 0};

    std::vector<uint32_t> rev_ops;
    int i = best_i, j = best_j, st = 0;
    while (i > 0 || j > 0) {
        int k = j - i + BW;
        if (k < 0 || k >= W) break;
        uint8_t b = bt[(size_t)i * (size_t)W + (size_t)k];
        if (st == 0) st = (int)(b & 3u);
        if (st == 0) {
            if (i <= 0 || j <= 0) break;
            rev_ops.push_back(BAM_CMATCH); --i; --j;
        } else if (st == 1) {
            rev_ops.push_back(BAM_CDEL);
            st = (b & 8u) ? 1 : 0; --j;
        } else {
            rev_ops.push_back(BAM_CINS);
            st = (b & 16u) ? 2 : 0; --i;
        }
    }
    if (dir == +1) {
        for (auto it = rev_ops.rbegin(); it != rev_ops.rend(); ++it) push_cigar_op(ops_out, *it, 1);
    } else {
        for (uint32_t op : rev_ops) push_cigar_op(ops_out, op, 1);
    }
    return {best_i, best_j};
}

// Strictly score-preserving left-normalization of indels in CIGAR
static inline void left_normalize_cigar(
    const std::string& qseq,
    const std::string& rseq,
    int64_t r_start,
    std::vector<uint32_t>& cigar
) {
    int64_t qp = 0, rp = r_start;
    for (size_t idx = 0; idx < cigar.size(); ++idx) {
        uint32_t op = cigar[idx] & 0xFu;
        uint32_t len = cigar[idx] >> 4;
        if (op == BAM_CSOFT_CLIP) { qp += len; continue; }
        if (op == BAM_CMATCH) { qp += len; rp += len; continue; }
        if ((op == BAM_CDEL || op == BAM_CINS) && idx > 0 && idx + 1 < cigar.size()) {
            uint32_t prev_op = cigar[idx - 1] & 0xFu;
            uint32_t prev_len = cigar[idx - 1] >> 4;
            uint32_t next_op = cigar[idx + 1] & 0xFu;
            uint32_t next_len = cigar[idx + 1] >> 4;
            if (prev_op == BAM_CMATCH && next_op == BAM_CMATCH && prev_len > 1) {
                uint32_t shift = 0;
                if (op == BAM_CDEL) {
                    while (shift + 1 < prev_len &&
                           qp - (int64_t)shift - 1 >= 0 &&
                           rp - (int64_t)shift - 1 >= 0 &&
                           rp + (int64_t)len - (int64_t)shift - 1 < (int64_t)rseq.size() &&
                           qseq[(size_t)(qp - (int64_t)shift - 1)] == rseq[(size_t)(rp - (int64_t)shift - 1)] &&
                           rseq[(size_t)(rp - (int64_t)shift - 1)] == rseq[(size_t)(rp + (int64_t)len - (int64_t)shift - 1)]) {
                        ++shift;
                    }
                } else {
                    while (shift + 1 < prev_len &&
                           qp - (int64_t)shift - 1 >= 0 &&
                           rp - (int64_t)shift - 1 >= 0 &&
                           qp + (int64_t)len - (int64_t)shift - 1 < (int64_t)qseq.size() &&
                           qseq[(size_t)(qp - (int64_t)shift - 1)] == rseq[(size_t)(rp - (int64_t)shift - 1)] &&
                           qseq[(size_t)(qp - (int64_t)shift - 1)] == qseq[(size_t)(qp + (int64_t)len - (int64_t)shift - 1)]) {
                        ++shift;
                    }
                }
                if (shift > 0) {
                    cigar[idx - 1] = ((prev_len - shift) << 4) | BAM_CMATCH;
                    cigar[idx + 1] = ((next_len + shift) << 4) | BAM_CMATCH;
                    qp -= (int64_t)shift;
                    rp -= (int64_t)shift;
                }
            }
        }
        if (op == BAM_CDEL) rp += len;
        else if (op == BAM_CINS) qp += len;
    }
}

struct BuiltAln {
    uint32_t tid = 0;
    int64_t pos = 0;
    uint16_t flag = 0;
    uint8_t mapq = 60;
    int32_t nm = 0;
    int32_t as_score = 0;
    std::string qname;
    std::string seq;
    std::string qual;
    std::vector<uint32_t> cigar;
    std::string sa_tag;
};

static inline BuiltAln materialize_chain(
    const MinimizerIndex& idx,
    const QuerySeq& qs,
    const std::string& q_aligned,
    const std::string& qual_aligned,
    const Chain& ch
) {
    BuiltAln aln;
    aln.tid = ch.tid;
    aln.qname = qs.name;
    aln.flag = (ch.is_rev ? BAM_FREVERSE : 0) | (ch.is_primary ? 0 : BAM_FSUPPLEMENTARY);
    aln.mapq = ch.mapq;
    aln.seq = q_aligned;
    aln.qual = qual_aligned;

    const std::string& rseq = idx.refs[ch.tid].seq;
    const uint32_t qlen = (uint32_t)q_aligned.size();
    const uint32_t rlen = (uint32_t)rseq.size();

    uint32_t first_q = ch.anchors.front().first;
    uint32_t first_r = ch.anchors.front().second;

    std::vector<uint32_t> left_ops;
    int lq_ext = 0, lr_ext = 0;
    if (first_q > 0 && first_r > 0) {
        auto [eq, er] = extend_terminal_zdrop(
            q_aligned.data() + first_q - 1, (int)first_q,
            rseq.data() + first_r - 1, (int)first_r,
            -1, left_ops);
        lq_ext = eq; lr_ext = er;
    }
    uint32_t q_start = first_q - (uint32_t)lq_ext;
    uint32_t r_start = first_r - (uint32_t)lr_ext;
    aln.pos = (int64_t)r_start;

    if (q_start > 0) push_cigar_op(aln.cigar, BAM_CSOFT_CLIP, q_start);
    for (uint32_t op : left_ops) push_cigar_op(aln.cigar, op & 0xFu, op >> 4);

    uint32_t cur_q = first_q;
    uint32_t cur_r = first_r;
    for (size_t i = 0; i < ch.anchors.size(); ++i) {
        uint32_t aq = ch.anchors[i].first;
        uint32_t ar = ch.anchors[i].second;
        if (aq < cur_q || ar < cur_r) {
            uint32_t aq_end = aq + MM_K;
            uint32_t ar_end = ar + MM_K;
            if (aq_end > cur_q && ar_end > cur_r && (aq_end - cur_q) == (ar_end - cur_r)) {
                uint32_t adv = aq_end - cur_q;
                push_cigar_op(aln.cigar, BAM_CMATCH, adv);
                cur_q = aq_end;
                cur_r = ar_end;
            }
            continue;
        }
        int gq = (int)(aq - cur_q);
        int gr = (int)(ar - cur_r);
        if (gq > 0 || gr > 0) {
            align_gap_2piece(q_aligned.data() + cur_q, gq, rseq.data() + cur_r, gr, aln.cigar);
        }
        uint32_t klen = std::min<uint32_t>(MM_K, std::min(qlen - aq, rlen - ar));
        push_cigar_op(aln.cigar, BAM_CMATCH, klen);
        cur_q = aq + klen;
        cur_r = ar + klen;
    }

    if (cur_q < qlen && cur_r < rlen) {
        std::vector<uint32_t> right_ops;
        auto [eq, er] = extend_terminal_zdrop(
            q_aligned.data() + cur_q, (int)(qlen - cur_q),
            rseq.data() + cur_r, (int)(rlen - cur_r),
            +1, right_ops);
        for (uint32_t op : right_ops) push_cigar_op(aln.cigar, op & 0xFu, op >> 4);
        cur_q += (uint32_t)eq;
        cur_r += (uint32_t)er;
    }
    if (cur_q < qlen) push_cigar_op(aln.cigar, BAM_CSOFT_CLIP, qlen - cur_q);

    // Score-preserving left-normalization & exact NM / unified 2-piece AS calculation
    left_normalize_cigar(q_aligned, rseq, aln.pos, aln.cigar);
    int64_t qp = 0, rp = aln.pos;
    int32_t nm = 0, as_sc = 0;
    for (uint32_t cop : aln.cigar) {
        uint32_t op = cop & 0xFu, len = cop >> 4;
        if (op == BAM_CSOFT_CLIP) { qp += len; }
        else if (op == BAM_CMATCH) {
            for (uint32_t k = 0; k < len; ++k) {
                if (qp + k < (int64_t)q_aligned.size() && rp + k < (int64_t)rseq.size()) {
                    if (q_aligned[(size_t)(qp + k)] == rseq[(size_t)(rp + k)]) {
                        as_sc += SC_MATCH;
                    } else {
                        ++nm; as_sc += SC_MISMATCH;
                    }
                }
            }
            qp += len; rp += len;
        } else if (op == BAM_CINS) {
            nm += (int32_t)len;
            as_sc -= std::min(SC_O1 + SC_E1 * (int32_t)len, SC_O2 + SC_E2 * (int32_t)len);
            qp += len;
        } else if (op == BAM_CDEL) {
            nm += (int32_t)len;
            as_sc -= std::min(SC_O1 + SC_E1 * (int32_t)len, SC_O2 + SC_E2 * (int32_t)len);
            rp += len;
        }
    }
    aln.nm = nm;
    aln.as_score = as_sc;
    // MAPQ comes strictly from alignment-score separation against competing chains (never penalizing raw read error rate!)
    return aln;
}

static inline std::string format_cigar_str(const std::vector<uint32_t>& cigar) {
    static const char OPS[] = "MIDNSHP=X";
    std::string s;
    for (uint32_t cop : cigar) {
        s += std::to_string(cop >> 4);
        uint32_t op = cop & 0xFu;
        s.push_back(op < 9 ? OPS[op] : 'M');
    }
    return s;
}

} // namespace align_detail

struct AlignStats {
    size_t n_queries = 0;
    size_t n_mapped = 0;
    size_t n_primary = 0;
    size_t n_supplementary = 0;
    double elapsed_s = 0.0;
};

inline AlignStats native_align_to_bam(
    const std::string& ref_fasta,
    const std::string& query_path,
    const std::string& out_bam,
    const std::string& sample_name = "SAMPLE",
    int hp_tag = 0,
    bool is_assembly = false,
    int threads = 8,
    const align_detail::MinimizerIndex* shared_index = nullptr
) {
    using namespace align_detail;
    double t0 = omp_get_wtime();
    int nt = std::max(1, threads);

    MinimizerIndex local_idx;
    const MinimizerIndex* idx_ptr = shared_index;
    if (!idx_ptr) {
        local_idx.build(ref_fasta, nt);
        idx_ptr = &local_idx;
    }

    BamHdrLocalPtr hdr(sam_hdr_init());
    if (!hdr) throw std::runtime_error("sam_hdr_init failed");
    sam_hdr_add_line(hdr.get(), "HD", "VN", "1.6", "SO", "coordinate", nullptr);
    size_t max_ref_contig = 0;
    for (const auto& r : idx_ptr->refs) {
        if (r.seq.size() > max_ref_contig) max_ref_contig = r.seq.size();
        std::string slen = std::to_string(r.seq.size());
        sam_hdr_add_line(hdr.get(), "SQ", "SN", r.name.c_str(), "LN", slen.c_str(), nullptr);
    }
    sam_hdr_add_line(hdr.get(), "RG", "ID", sample_name.c_str(), "SM", sample_name.c_str(), nullptr);
    sam_hdr_add_line(hdr.get(), "PG", "ID", "chiasm-align", "PN", "chiasm-align", "VN", CHIASM_VERSION, nullptr);

    auto write_alns_to_bam = [&](const std::string& bam_dest, const std::vector<BuiltAln>& alns) {
        SamFileLocalPtr fp(sam_open(bam_dest.c_str(), "wb"));
        if (!fp) throw std::runtime_error("Cannot open output BAM for writing: " + bam_dest);
        hts_set_threads(fp.get(), std::min(8, nt));
        if (sam_hdr_write(fp.get(), hdr.get()) < 0) {
            throw std::runtime_error("Failed writing BAM header: " + bam_dest);
        }
        Bam1LocalPtr b(bam_init1());
        std::vector<uint8_t> qbuf;
        for (const auto& a : alns) {
            const char* qual_ptr = nullptr;
            if (a.qual.size() == a.seq.size()) {
                qbuf.resize(a.qual.size());
                for (size_t i = 0; i < a.qual.size(); ++i) {
                    int qv = (int)(unsigned char)a.qual[i] - 33;
                    qbuf[i] = (uint8_t)std::clamp(qv, 0, 93);
                }
                qual_ptr = reinterpret_cast<const char*>(qbuf.data());
            }
            if (bam_set1(b.get(), a.qname.size(), a.qname.c_str(), a.flag, (int32_t)a.tid, a.pos, a.mapq,
                         a.cigar.size(), a.cigar.data(), -1, -1, 0,
                         a.seq.size(), a.seq.c_str(), qual_ptr, 0) < 0) {
                throw std::runtime_error("bam_set1 failed for " + a.qname);
            }
            int32_t nm_v = a.nm;
            int32_t as_v = a.as_score;
            bam_aux_append(b.get(), "NM", 'i', 4, reinterpret_cast<const uint8_t*>(&nm_v));
            bam_aux_append(b.get(), "AS", 'i', 4, reinterpret_cast<const uint8_t*>(&as_v));
            bam_aux_append(b.get(), "RG", 'Z', (int)(sample_name.size() + 1), reinterpret_cast<const uint8_t*>(sample_name.c_str()));
            if (hp_tag > 0) {
                int32_t hp_v = hp_tag;
                bam_aux_append(b.get(), "HP", 'i', 4, reinterpret_cast<const uint8_t*>(&hp_v));
            }
            if (!a.sa_tag.empty()) {
                bam_aux_append(b.get(), "SA", 'Z', (int)(a.sa_tag.size() + 1), reinterpret_cast<const uint8_t*>(a.sa_tag.c_str()));
            }
            if (sam_write1(fp.get(), hdr.get(), b.get()) < 0) {
                throw std::runtime_error("sam_write1 failed for " + a.qname);
            }
        }
        b.reset();
        if (sam_close(fp.release()) != 0) {
            throw std::runtime_error("sam_close failed while finalizing BAM: " + bam_dest);
        }
    };

    struct TempCleanup {
        std::vector<std::string> files;
        ~TempCleanup() { for (const auto& f : files) std::remove(f.c_str()); }
    } tmp_guard;

    // Stream queries in bounded 64 Mb batches (~256 MB peak per batch regardless of WGS coverage!)
    constexpr size_t BATCH_MAX_BASES = 64ULL << 20;
    StreamingQueryReader reader(query_path);
    AlignStats stats;
    std::vector<QuerySeq> queries;
    std::vector<BuiltAln> batch_alns;
    int part_idx = 0;

    while (reader.next_batch(queries, BATCH_MAX_BASES) > 0) {
        stats.n_queries += queries.size();
        std::vector<std::vector<BuiltAln>> per_q(queries.size());
        std::exception_ptr worker_exc = nullptr;
        std::atomic<bool> worker_failed{false};

        #pragma omp parallel for num_threads(nt) schedule(dynamic, 4)
        for (size_t qi = 0; qi < queries.size(); ++qi) {
            if (worker_failed.load(std::memory_order_relaxed)) continue;
            try {
                const auto& qs = queries[qi];
                auto chains = chain_query(*idx_ptr, qs.seq, is_assembly);
                if (chains.empty()) continue;

                std::string rc_seq, rc_qual;
                bool has_rc = false;

                auto& dst = per_q[qi];
                dst.reserve(chains.size());
                for (const auto& ch : chains) {
                    if (ch.is_rev && !has_rc) {
                        rc_seq = revcomp_seq(qs.seq);
                        rc_qual = qs.qual;
                        if (!rc_qual.empty()) std::reverse(rc_qual.begin(), rc_qual.end());
                        has_rc = true;
                    }
                    BuiltAln ba = materialize_chain(
                        *idx_ptr, qs,
                        ch.is_rev ? rc_seq : qs.seq,
                        ch.is_rev ? rc_qual : qs.qual,
                        ch);
                    if (!ch.comp_anchors.empty()) {
                        Chain c2;
                        c2.tid = ch.comp_tid;
                        c2.is_rev = ch.comp_is_rev;
                        c2.score = ch.comp_score;
                        c2.anchors = ch.comp_anchors;
                        c2.mapq = ch.mapq;
                        c2.is_primary = ch.is_primary;
                        if (c2.is_rev && !has_rc) {
                            rc_seq = revcomp_seq(qs.seq);
                            rc_qual = qs.qual;
                            if (!rc_qual.empty()) std::reverse(rc_qual.begin(), rc_qual.end());
                            has_rc = true;
                        }
                        BuiltAln ba2 = materialize_chain(
                            *idx_ptr, qs,
                            c2.is_rev ? rc_seq : qs.seq,
                            c2.is_rev ? rc_qual : qs.qual,
                            c2);
                        int32_t as1 = ba.as_score, as2 = ba2.as_score;
                        if (as2 > as1) {
                            std::swap(ba, ba2);
                            std::swap(as1, as2);
                        }
                        double diff_as = std::max(0.0, (double)(as1 - as2));
                        int mq_as = (int)std::llround(std::min(60.0, diff_as * 1.204));
                        ba.mapq = (uint8_t)std::clamp(mq_as, 0, 60);
                    }
                    dst.push_back(std::move(ba));
                }

                if (dst.size() >= 2) {
                    std::vector<std::string> sa_entries(dst.size());
                    for (size_t k = 0; k < dst.size(); ++k) {
                        const auto& a = dst[k];
                        char strand_c = (a.flag & BAM_FREVERSE) ? '-' : '+';
                        sa_entries[k] = idx_ptr->refs[a.tid].name + "," + std::to_string(a.pos + 1) + "," +
                                        std::string(1, strand_c) + "," + format_cigar_str(a.cigar) + "," +
                                        std::to_string((int)a.mapq) + "," + std::to_string(a.nm) + ";";
                    }
                    for (size_t k = 0; k < dst.size(); ++k) {
                        std::string sa;
                        for (size_t m = 0; m < dst.size(); ++m) if (m != k) sa += sa_entries[m];
                        dst[k].sa_tag = std::move(sa);
                    }
                }
            } catch (...) {
                #pragma omp critical
                {
                    if (!worker_exc) { worker_exc = std::current_exception(); worker_failed.store(true, std::memory_order_relaxed); }
                }
            }
        }
        if (worker_exc) std::rethrow_exception(worker_exc);

        batch_alns.clear();
        for (auto& v : per_q) {
            if (!v.empty()) ++stats.n_mapped;
            for (auto& a : v) {
                if (a.flag & BAM_FSUPPLEMENTARY) ++stats.n_supplementary;
                else ++stats.n_primary;
                batch_alns.push_back(std::move(a));
            }
            v.clear();
        }
        queries.clear();

        std::sort(batch_alns.begin(), batch_alns.end(), [](const BuiltAln& a, const BuiltAln& b) {
            if (a.tid != b.tid) return a.tid < b.tid;
            if (a.pos != b.pos) return a.pos < b.pos;
            if (a.qname != b.qname) return a.qname < b.qname;
            if (a.flag != b.flag) return a.flag < b.flag;
            if (a.as_score != b.as_score) return a.as_score > b.as_score;
            return a.cigar < b.cigar;
        });

        // Fast path: entire input fit in one batch -> write directly to out_bam with zero temp spill!
        if (reader.eof_reached && part_idx == 0) {
            write_alns_to_bam(out_bam, batch_alns);
            batch_alns.clear();
            batch_alns.shrink_to_fit();
            break;
        }

        std::string part_path = out_bam + ".part_" + std::to_string(part_idx++) + ".bam";
        tmp_guard.files.push_back(part_path);
        write_alns_to_bam(part_path, batch_alns);
        batch_alns.clear();
        batch_alns.shrink_to_fit();
    }

    // Handle empty input (0 queries) cleanly
    if (stats.n_queries == 0 && tmp_guard.files.empty()) {
        write_alns_to_bam(out_bam, batch_alns);
    }

    // Multi-pass bounded-fanin (<= 64 open FDs) external k-way streaming BAM merge
    if (!tmp_guard.files.empty()) {
        auto merge_group = [&](const std::vector<std::string>& inputs, const std::string& dest_bam) {
            size_t K = inputs.size();
            std::vector<SamFileLocalPtr> rfps(K);
            std::vector<BamHdrLocalPtr> rhdrs(K);
            std::vector<Bam1LocalPtr> rrecs(K);
            std::vector<bool> rvalid(K, false);
            for (size_t k = 0; k < K; ++k) {
                rfps[k].reset(sam_open(inputs[k].c_str(), "rb"));
                if (!rfps[k]) throw std::runtime_error("Cannot open spilled BAM run: " + inputs[k]);
                rhdrs[k].reset(sam_hdr_read(rfps[k].get()));
                rrecs[k].reset(bam_init1());
                int rc = sam_read1(rfps[k].get(), rhdrs[k].get(), rrecs[k].get());
                if (rc < -1) throw std::runtime_error("Corrupt spilled BAM run: " + inputs[k]);
                rvalid[k] = (rc >= 0);
            }
            auto cmp_idx = [&](size_t i, size_t j) {
                const bam1_t* a = rrecs[i].get();
                const bam1_t* b = rrecs[j].get();
                if (a->core.tid != b->core.tid) return a->core.tid > b->core.tid;
                if (a->core.pos != b->core.pos) return a->core.pos > b->core.pos;
                int qc = std::strcmp(bam_get_qname(a), bam_get_qname(b));
                if (qc != 0) return qc > 0;
                if (a->core.flag != b->core.flag) return a->core.flag > b->core.flag;
                return i > j;
            };
            std::priority_queue<size_t, std::vector<size_t>, decltype(cmp_idx)> pq(cmp_idx);
            for (size_t k = 0; k < K; ++k) if (rvalid[k]) pq.push(k);
            SamFileLocalPtr ofp(sam_open(dest_bam.c_str(), "wb"));
            if (!ofp) throw std::runtime_error("Cannot open output BAM for k-way merge: " + dest_bam);
            hts_set_threads(ofp.get(), std::min(8, nt));
            if (sam_hdr_write(ofp.get(), hdr.get()) < 0) {
                throw std::runtime_error("Failed writing merged BAM header: " + dest_bam);
            }
            while (!pq.empty()) {
                size_t k = pq.top();
                pq.pop();
                if (sam_write1(ofp.get(), hdr.get(), rrecs[k].get()) < 0) {
                    throw std::runtime_error("Failed writing merged BAM record to: " + dest_bam);
                }
                int rc = sam_read1(rfps[k].get(), rhdrs[k].get(), rrecs[k].get());
                if (rc < -1) throw std::runtime_error("Corrupt spilled BAM during k-way merge: " + inputs[k]);
                if (rc >= 0) pq.push(k);
            }
            if (sam_close(ofp.release()) != 0) {
                throw std::runtime_error("sam_close failed while finalizing merged BAM: " + dest_bam);
            }
        };

        constexpr size_t MAX_MERGE_FANIN = 64;
        std::vector<std::string> cur_runs = tmp_guard.files;
        int merge_pass = 0;
        while (cur_runs.size() > MAX_MERGE_FANIN) {
            std::vector<std::string> next_runs;
            for (size_t off = 0; off < cur_runs.size(); off += MAX_MERGE_FANIN) {
                size_t cnt = std::min(MAX_MERGE_FANIN, cur_runs.size() - off);
                std::vector<std::string> grp(cur_runs.begin() + (ptrdiff_t)off, cur_runs.begin() + (ptrdiff_t)(off + cnt));
                std::string mid_path = out_bam + ".m" + std::to_string(merge_pass) + "_" + std::to_string(off) + ".bam";
                tmp_guard.files.push_back(mid_path);
                merge_group(grp, mid_path);
                for (const auto& f : grp) std::remove(f.c_str());
                next_runs.push_back(mid_path);
            }
            cur_runs.swap(next_runs);
            ++merge_pass;
        }
        merge_group(cur_runs, out_bam);
    }
    hdr.reset();

    // Auto-select CSI (min_shift=14) for contigs > 512 Mb, standard BAI (min_shift=0) otherwise
    int idx_shift = (max_ref_contig > 512000000ULL) ? 14 : 0;
    if (sam_index_build3(out_bam.c_str(), nullptr, idx_shift, std::min(8, nt)) < 0) {
        throw std::runtime_error("sam_index_build3 failed for " + out_bam);
    }

    stats.elapsed_s = omp_get_wtime() - t0;
    return stats;
}

} // namespace chiasm
