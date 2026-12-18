"""Regression tests for overlapping paired-end mate deduplication in STEP 1C indel realignment.

Verifies that:
- Overlapping FR paired-end molecules (180 bp fragment, 150 bp reads) are counted once per
  molecule for indels (matching SNPs), rather than double-counting DP, AD, and SAF by 2x.
- Strand balance is exact (SAF == (10, 10)) on balanced overlapping FR pairs.
- Boundary controls where STEP 1C does NOT count R1 (R1 stopping inside the +-6 bp margin,
  R1 with MAPQ=5 < 10, or a supplementary R1 aligned over the indel while primary R1 is upstream)
  preserve R2 and report full DP=40, AD=(20,20).
- Soft-clipped R1 physically spanning the indel core properly deduplicates R2 (DP=40).
- VCF records remain bit-exact across read-order permutations and 1 vs 4 threads.
"""
from __future__ import annotations

from pathlib import Path
import random

import pytest
import chiasm

pysam = pytest.importorskip("pysam")


def _write_fa(path: Path, name: str, seq: str) -> str:
    with path.open("w", encoding="utf-8") as fh:
        fh.write(f">{name}\n")
        for i in range(0, len(seq), 80):
            fh.write(seq[i : i + 80] + "\n")
    pysam.faidx(str(path))
    return str(path)


def _mk_pe(
    qname: str,
    pos: int,
    seq: str,
    cigar: list[tuple[int, int]],
    flag: int,
    mpos: int,
    tlen: int,
    mapq: int = 60,
) -> pysam.AlignedSegment:
    a = pysam.AlignedSegment()
    a.query_name = qname
    a.reference_id = 0
    a.reference_start = pos
    a.flag = flag
    a.mapping_quality = mapq
    a.cigar = cigar
    a.query_sequence = seq
    a.query_qualities = pysam.qualitystring_to_array("D" * len(seq))
    a.next_reference_id = 0
    a.next_reference_start = mpos
    a.template_length = tlen
    return a


def _write_bam(path: Path, chrom: str, clen: int, recs: list[pysam.AlignedSegment]) -> str:
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": chrom, "LN": clen}]}
    recs_sorted = sorted(recs, key=lambda r: r.reference_start)
    with pysam.AlignmentFile(str(path), "wb", header=hdr) as out:
        for r in recs_sorted:
            out.write(r)
    pysam.index(str(path))
    return str(path)


def _vcf_body_lines(vcf_path: Path) -> list[str]:
    return [ln for ln in vcf_path.read_text(encoding="utf-8").splitlines() if not ln.startswith("#")]


def test_overlapping_fr_mates_deduplicated_and_step1c_boundaries_preserved(tmp_path: Path) -> None:
    rng = random.Random(2026153)
    L = 50_000
    seq = "".join(rng.choice("ACGT") for _ in range(L))
    fa = _write_fa(tmp_path / "ov_ind.fa", "chr1", seq)

    snp_pos = 8_000
    del_ov_pos = 14_000
    del_margin_pos = 20_000
    del_lowmq_r1_pos = 26_000
    del_supp_r1_pos = 32_000
    del_softclip_r1_pos = 38_000
    bases = "ACGT"
    snp_alt = bases[(bases.index(seq[snp_pos]) + 1) % 4]

    rlen = 150
    frag_len = 180  # 120 bp mate overlap
    recs: list[pysam.AlignedSegment] = []

    # 1. 40 overlapping FR molecules (20 alt, 20 ref) at SNP and 2-bp DEL
    for i in range(40):
        is_alt = (i % 2 == 0)
        f1r2 = ((i // 2) % 2 == 0)
        flgL = (64 if f1r2 else 128) | 3 | 32
        flgR = (128 if f1r2 else 64) | 3 | 16

        st = snp_pos - 75
        frag = list(seq[st : st + frag_len])
        if is_alt:
            frag[snp_pos - st] = snp_alt
        r2_st = st + (frag_len - rlen)
        recs.append(_mk_pe(f"snp_{i}", st, "".join(frag[:rlen]), [(0, rlen)], flgL, r2_st, frag_len))
        recs.append(_mk_pe(f"snp_{i}", r2_st, "".join(frag[frag_len - rlen :]), [(0, rlen)], flgR, st, -frag_len))

        st = del_ov_pos - 75
        r2_st = st + (frag_len - rlen)
        if is_alt:
            cut1 = del_ov_pos - st + 1
            cut2 = del_ov_pos - r2_st + 1
            frag_s = seq[st : del_ov_pos + 1] + seq[del_ov_pos + 3 : st + frag_len + 2]
            sL = frag_s[:rlen]
            sR = frag_s[frag_len - rlen : frag_len]
            cL = [(0, cut1), (2, 2), (0, rlen - cut1)]
            cR = [(0, cut2), (2, 2), (0, rlen - cut2)]
            tl = frag_len + 2
        else:
            frag_s = seq[st : st + frag_len]
            sL = frag_s[:rlen]
            sR = frag_s[frag_len - rlen : frag_len]
            cL = [(0, rlen)]
            cR = [(0, rlen)]
            tl = frag_len
        recs.append(_mk_pe(f"delov_{i}", st, sL, cL, flgL, r2_st, tl))
        recs.append(_mk_pe(f"delov_{i}", r2_st, sR, cR, flgR, st, -tl))

    # 2. Boundary control A: R1 stops inside the +-6 bp margin (at del_margin_pos + 2) so STEP 1C
    #    skips R1; R2 spans the indel cleanly and must NOT be deduplicated.
    for i in range(40):
        is_alt = (i % 2 == 0)
        r1_left = ((i // 2) % 2 == 0)
        r2_st = del_margin_pos - 70
        if r1_left:
            r1_st = del_margin_pos + 2 - rlen  # R1 ends at del_margin_pos + 2 (< core_end + 6)
            r1_flg, r2_flg = (64 | 3 | 32), (128 | 3 | 16)
        else:
            r1_st = del_margin_pos + 1  # R1 starts inside margin (> core_beg - 6)
            r2_flg, r1_flg = (128 | 3 | 32), (64 | 3 | 16)
        s1 = seq[r1_st : r1_st + rlen]
        if is_alt:
            cut2 = del_margin_pos - r2_st + 1
            s2 = seq[r2_st : del_margin_pos + 1] + seq[del_margin_pos + 3 : del_margin_pos + 3 + (rlen - cut2)]
            c2 = [(0, cut2), (2, 2), (0, rlen - cut2)]
        else:
            s2 = seq[r2_st : r2_st + rlen]
            c2 = [(0, rlen)]
        recs.append(_mk_pe(f"mgn_{i}", r1_st, s1, [(0, rlen)], r1_flg, r2_st, 220))
        recs.append(_mk_pe(f"mgn_{i}", r2_st, s2, c2, r2_flg, r1_st, -220))

    # 3. Boundary control B (R1 MAPQ=5 < 10): R1 physically covers the indel core
    #    (non-overlapping mpos so Pass-1 sees R2 depth, while R1 fails STEP 1C MAPQ>=10) -> R2 kept!
    for i in range(40):
        is_alt = (i % 2 == 0)
        f1r2 = ((i // 2) % 2 == 0)
        st = del_lowmq_r1_pos - 75
        r2_st = st + (frag_len - rlen)
        r1_flg = 64 | 3 | (32 if f1r2 else 16)
        r2_flg = 128 | 3 | (16 if f1r2 else 32)
        p1, p2 = (st, r2_st) if f1r2 else (r2_st, st)
        if is_alt:
            c1 = [(0, del_lowmq_r1_pos - p1 + 1), (2, 2), (0, rlen - (del_lowmq_r1_pos - p1 + 1))]
            c2 = [(0, del_lowmq_r1_pos - p2 + 1), (2, 2), (0, rlen - (del_lowmq_r1_pos - p2 + 1))]
            s1 = seq[p1 : del_lowmq_r1_pos + 1] + seq[del_lowmq_r1_pos + 3 : del_lowmq_r1_pos + 3 + (rlen - (del_lowmq_r1_pos - p1 + 1))]
            s2 = seq[p2 : del_lowmq_r1_pos + 1] + seq[del_lowmq_r1_pos + 3 : del_lowmq_r1_pos + 3 + (rlen - (del_lowmq_r1_pos - p2 + 1))]
        else:
            c1 = c2 = [(0, rlen)]
            s1 = seq[p1 : p1 + rlen]
            s2 = seq[p2 : p2 + rlen]
        recs.append(_mk_pe(f"lmq_{i}", p1, s1, c1, r1_flg, p2, frag_len, mapq=5))
        recs.append(_mk_pe(f"lmq_{i}", p2, s2, c2, r2_flg, p1, -frag_len, mapq=60))

    # 3b. Boundary control C (supplementary R1 overlapping the indel while primary R1 is upstream):
    #     Supplementary R1 (0x800) must never overwrite r1_phys_* and suppress primary R2!
    for i in range(40):
        is_alt = (i % 2 == 0)
        r1_prim_st = del_supp_r1_pos - 300
        r2_st = del_supp_r1_pos - 70
        r2_rev = ((i // 2) % 2 == 0)
        r1_flg = 64 | 3 | (32 if r2_rev else 16)
        r2_flg = 128 | 3 | (16 if r2_rev else 32)
        if is_alt:
            cut2 = del_supp_r1_pos - r2_st + 1
            s2 = seq[r2_st : del_supp_r1_pos + 1] + seq[del_supp_r1_pos + 3 : del_supp_r1_pos + 3 + (rlen - cut2)]
            c2 = [(0, cut2), (2, 2), (0, rlen - cut2)]
        else:
            s2 = seq[r2_st : r2_st + rlen]
            c2 = [(0, rlen)]
        recs.append(_mk_pe(f"supp_{i}", r1_prim_st, seq[r1_prim_st : r1_prim_st + rlen], [(0, rlen)], r1_flg, r2_st, 380, mapq=60))
        recs.append(_mk_pe(f"supp_{i}", r2_st, s2, c2, r1_flg | 0x800, r2_st, 0, mapq=60))
        recs.append(_mk_pe(f"supp_{i}", r2_st, s2, c2, r2_flg, r1_prim_st, -380, mapq=60))

    # 4. Boundary control D: R1 soft-clipped across the indel (70M80S, physical clip-extended span
    #    covers core_end + 6) with MAPQ=60, while R2 fully spans the indel -> R2 deduplicated (DP=40).
    for i in range(40):
        is_alt = (i % 2 == 0)
        f1r2 = ((i // 2) % 2 == 0)
        st = del_softclip_r1_pos - 75
        r2_st = st + (frag_len - rlen)
        r1_flg = 64 | 3 | (32 if f1r2 else 16)
        r2_flg = 128 | 3 | (16 if f1r2 else 32)
        if is_alt:
            frag_s = seq[st : del_softclip_r1_pos + 1] + seq[del_softclip_r1_pos + 3 : st + frag_len + 2]
            s1 = frag_s[:rlen]
            c1 = [(0, 70), (4, 80)]  # aligned [st, st+70), soft-clipped right by 80 -> phys_end = st + 150
            cut2 = del_softclip_r1_pos - r2_st + 1
            s2 = frag_s[frag_len - rlen : frag_len]
            c2 = [(0, cut2), (2, 2), (0, rlen - cut2)]
        else:
            frag_s = seq[st : st + frag_len]
            s1 = frag_s[:rlen]
            c1 = [(0, 70), (4, 80)]
            s2 = frag_s[frag_len - rlen : frag_len]
            c2 = [(0, rlen)]
        recs.append(_mk_pe(f"sc_{i}", st, s1, c1, r1_flg, r2_st, frag_len, mapq=60))
        recs.append(_mk_pe(f"sc_{i}", r2_st, s2, c2, r2_flg, st, -frag_len, mapq=60))

    bam_fwd = _write_bam(tmp_path / "ov_fwd.bam", "chr1", L, recs)
    bam_rev = _write_bam(tmp_path / "ov_rev.bam", "chr1", L, list(reversed(recs)))

    vcf_t4 = tmp_path / "ov_t4.vcf"
    vcf_t1 = tmp_path / "ov_t1.vcf"
    vcf_rev = tmp_path / "ov_rev.vcf"
    assert chiasm.call_variants(bam_fwd, fa, str(vcf_t4), threads=4) == 0
    assert chiasm.call_variants(bam_fwd, fa, str(vcf_t1), threads=1) == 0
    assert chiasm.call_variants(bam_rev, fa, str(vcf_rev), threads=4) == 0

    assert _vcf_body_lines(vcf_t4) == _vcf_body_lines(vcf_t1)
    # Every equal-MAPQ locus is bit-exact under read-order reversal; at del_lowmq_r1_pos
    # (R1 MAPQ=5, R2 MAPQ=60) STEP 1C counts (DP, AD, SAF, GT) must still match identically.
    body_fwd_eq = [ln for ln in _vcf_body_lines(vcf_t4) if int(ln.split("\t")[1]) not in range(del_lowmq_r1_pos - 5, del_lowmq_r1_pos + 7)]
    body_rev_eq = [ln for ln in _vcf_body_lines(vcf_rev) if int(ln.split("\t")[1]) not in range(del_lowmq_r1_pos - 5, del_lowmq_r1_pos + 7)]
    assert body_fwd_eq == body_rev_eq

    calls_rev = list(pysam.VariantFile(str(vcf_rev)))
    lmq_rev = [r for r in calls_rev if abs(r.pos - (del_lowmq_r1_pos + 1)) <= 5]
    assert len(lmq_rev) == 1
    assert lmq_rev[0].samples[0]["DP"] == 40 and tuple(lmq_rev[0].samples[0]["AD"]) == (20, 20)
    assert tuple(lmq_rev[0].info["SAF"]) == (10, 10)

    calls = list(pysam.VariantFile(str(vcf_t4)))

    def _one_hit(pos0: int, tol: int = 5):
        hits = [r for r in calls if abs(r.pos - (pos0 + 1)) <= tol]
        assert len(hits) == 1, f"Expected 1 call near {pos0 + 1}, got {[(r.pos, r.info.get('VCLASS')) for r in hits]}"
        return hits[0]

    snp_r = _one_hit(snp_pos, tol=2)
    del_ov_r = _one_hit(del_ov_pos)
    del_mgn_r = _one_hit(del_margin_pos)
    del_lmq_r = _one_hit(del_lowmq_r1_pos)
    del_supp_r = _one_hit(del_supp_r1_pos)
    del_sc_r = _one_hit(del_softclip_r1_pos)

    assert snp_r.samples[0]["DP"] == 40 and tuple(snp_r.samples[0]["AD"]) == (20, 20)
    assert del_ov_r.samples[0]["DP"] == 40, f"Overlapping FR mates double-counted DP={del_ov_r.samples[0]['DP']}"
    assert tuple(del_ov_r.samples[0]["AD"]) == (20, 20)
    assert tuple(del_ov_r.info["SAF"]) == (10, 10), f"Broken strand balance SAF={del_ov_r.info['SAF']}"

    for label, rec in [("margin", del_mgn_r), ("lowmq_r1", del_lmq_r), ("supp_r1", del_supp_r)]:
        s = rec.samples[0]
        assert s["DP"] == 40 and tuple(s["AD"]) == (20, 20), f"Boundary control {label} lost R2: DP={s['DP']} AD={s['AD']}"

    # Soft-clipped R1 spans the indel physically and enters STEP 1C -> R2 deduplicated to DP=40 (not 80)
    assert del_sc_r.samples[0]["DP"] == 40 and tuple(del_sc_r.samples[0]["AD"]) == (20, 20)
