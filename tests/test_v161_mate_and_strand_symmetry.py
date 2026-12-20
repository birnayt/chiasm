"""Regression tests for CHIASM v1.6.1: evidence-based overlapping-mate deduplication
across STEP 1A SNPs and STEP 1B/1C indels (MAPQ -> local BQ, exact molecule conservation
on tied FR pairs, symmetric conflict handling, R1<->R2 & strand-swap invariance),
strand-symmetric SV rounding, VCF version header, and paired-end multi-size structureless nulls."""
from __future__ import annotations

from pathlib import Path
import random

import pytest
import chiasm

pysam = pytest.importorskip("pysam")


def _write_fa(path: Path, seq: str, cname: str = "chr1") -> str:
    with path.open("w", encoding="utf-8") as fh:
        fh.write(f">{cname}\n")
        for i in range(0, len(seq), 80):
            fh.write(seq[i : i + 80] + "\n")
    pysam.faidx(str(path))
    return str(path)


def _mk(qn: str, pos: int, seq: str, cig: list[tuple[int, int]], flg: int, mq: int = 60, bq: int = 35, mpos: int = -1, tlen: int = 0) -> pysam.AlignedSegment:
    a = pysam.AlignedSegment()
    a.query_name = qn
    a.reference_id = 0
    a.reference_start = pos
    a.query_sequence = seq
    a.flag = flg
    a.mapping_quality = mq
    a.cigartuples = cig
    a.query_qualities = pysam.qualitystring_to_array(chr(bq + 33) * len(seq))
    if mpos >= 0:
        a.next_reference_id = 0
        a.next_reference_start = mpos
        a.template_length = tlen
    return a


def _write_bam(path: Path, recs: list[pysam.AlignedSegment], length: int, cname: str = "chr1") -> str:
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": cname, "LN": length}]}
    with pysam.AlignmentFile(str(path), "wb", header=hdr) as out:
        for r in sorted(recs, key=lambda x: (x.reference_start, x.query_name)):
            out.write(r)
    pysam.index(str(path))
    return str(path)


def _call_sig(vcf_path: Path, lo: int, hi: int) -> list[tuple]:
    out = []
    for r in pysam.VariantFile(str(vcf_path)):
        if lo <= r.pos <= hi:
            s = r.samples[0]
            out.append((r.pos, r.ref, r.alts, s["GT"], s["DP"], s["AD"], s["GQ"], tuple(s["PL"]), round(float(r.qual), 1)))
    return out


def _bg_reads(ref: str, gate_dels: list[int], gate_snps: list[int], rng: random.Random, skip_lo: int, skip_hi: int, n_pairs: int = 3500) -> list[pysam.AlignedSegment]:
    recs: list[pysam.AlignedSegment] = []
    for i in range(n_pairs):
        p = rng.randint(0, len(ref) - 300)
        if skip_lo <= p <= skip_hi:
            continue
        sl = list(ref[p : p + 150])
        cig = [(0, 150)]
        gs = next((g for g in gate_snps if p + 25 <= g <= p + 125), None)
        if gs is not None:
            sl[gs - p] = "ACGT"[("ACGT".index(ref[gs]) + 1) % 4]
        s = "".join(sl)
        gd = next((g for g in gate_dels if p + 25 <= g <= p + 125), None)
        if gd is not None:
            o = gd - p
            s = s[:o] + s[o + 2 :] + ref[p + 150 : p + 152]
            cig = [(0, o), (2, 2), (0, 150 - o)]
        st0 = 16 if (i & 1) else 32
        st1 = 32 if (i & 1) else 16
        recs.append(_mk(f"bg_{i}", p, s, cig, 1 | 2 | 64 | st0, 60, 35, p, 150))
        recs.append(_mk(f"bg_{i}", p, s, cig, 1 | 2 | 128 | st1, 60, 35, p, -150))
    return recs


def _swap_r1_r2(recs: list[pysam.AlignedSegment]) -> list[pysam.AlignedSegment]:
    out = []
    for r in recs:
        flg = r.flag
        if (flg & 0x40) and not (flg & 0x80):
            flg = (flg & ~0x40) | 0x80
        elif (flg & 0x80) and not (flg & 0x40):
            flg = (flg & ~0x80) | 0x40
        out.append(_mk(r.query_name, r.reference_start, r.query_sequence, list(r.cigartuples), flg, r.mapping_quality, int(r.query_qualities[0]), r.next_reference_start, r.template_length))
    return out


def _swap_strands(recs: list[pysam.AlignedSegment]) -> list[pysam.AlignedSegment]:
    out = []
    for r in recs:
        flg = r.flag ^ 0x10
        if flg & 0x1:
            flg ^= 0x20
        out.append(_mk(r.query_name, r.reference_start, r.query_sequence, list(r.cigartuples), flg, r.mapping_quality, int(r.query_qualities[0]), r.next_reference_start, r.template_length))
    return out


def test_overlapping_mate_mismatched_mapq_bq_and_tied_conservation(tmp_path: Path) -> None:
    """PR #2 bug fix for BOTH SNPs and indels: mismatched MAPQ (1 vs 60) and BQ (15 vs 37) call identically
    in both R1/R2 orders and under strand swap; tied equal-evidence FR pairs conserve exact molecule count (DP == n)."""
    rng = random.Random(2026161)
    ref = "".join(rng.choice("ACGT") for _ in range(30_000))
    fa = _write_fa(tmp_path / "r.fa", ref)
    gate_dels = [2000 + i * 900 for i in range(15)]
    gate_snps = [2500 + i * 900 for i in range(15)]
    bg = _bg_reads(ref, gate_dels, gate_snps, rng, 19750, 20250)

    def build_indel_target(n: int, k: int, mq1: int, mq2: int, bq1: int = 35, bq2: int = 35) -> list[pysam.AlignedSegment]:
        recs = list(bg)
        for i in range(n):
            p1, p2 = 19940, 19942
            is_del = i < k
            def ms(p: int) -> tuple[str, list[tuple[int, int]]]:
                if not is_del:
                    return ref[p : p + 150], [(0, 150)]
                o = 20000 - p
                return ref[p : p + o] + ref[p + o + 2 : p + 152], [(0, o), (2, 2), (0, 150 - o)]
            s1, c1 = ms(p1)
            s2, c2 = ms(p2)
            f1 = 1 | 2 | 64 | (32 if (i % 2 == 0) else 16)
            f2 = 1 | 2 | 128 | (16 if (i % 2 == 0) else 32)
            recs.append(_mk(f"tg_{i}", p1, s1, c1, f1, mq1, bq1, p2, 152))
            recs.append(_mk(f"tg_{i}", p2, s2, c2, f2, mq2, bq2, p1, -152))
        return recs

    # 1. Indel mismatched MAPQ (1 vs 60) in both orders + R1<->R2 swap + strand swap + VCF header check!
    r_mq_a = build_indel_target(14, 7, 1, 60)
    r_mq_b = build_indel_target(14, 7, 60, 1)
    sigs = []
    for name, rr in [("mq_1_60", r_mq_a), ("mq_60_1", r_mq_b), ("mq_r12", _swap_r1_r2(r_mq_a)), ("mq_str", _swap_strands(r_mq_a))]:
        bam = _write_bam(tmp_path / f"{name}.bam", rr, len(ref))
        vcf = tmp_path / f"{name}.vcf"
        chiasm.call_variants(bam, fa, str(vcf), threads=4)
        assert f"##source=CHIASM-v{chiasm.__version__}" in vcf.read_text(encoding="utf-8")
        sg = _call_sig(vcf, 19995, 20005)
        assert len(sg) == 1 and sg[0][4] == 14 and sg[0][5] == (7, 7), f"{name}: {sg}"
        sigs.append(sg)
    assert sigs[0] == sigs[1] == sigs[2] == sigs[3]

    # 2. Indel tied MAPQ=60, mismatched BQ (15 vs 37) under R1<->R2 & strand swap
    r_bq_a = build_indel_target(14, 7, 60, 60, 15, 37)
    bq_sigs = []
    for name, rr in [("bq_orig", r_bq_a), ("bq_r12", _swap_r1_r2(r_bq_a)), ("bq_str", _swap_strands(r_bq_a))]:
        bam = _write_bam(tmp_path / f"{name}.bam", rr, len(ref))
        vcf = tmp_path / f"{name}.vcf"
        chiasm.call_variants(bam, fa, str(vcf), threads=4)
        sg = _call_sig(vcf, 19995, 20005)
        assert len(sg) == 1 and sg[0][4] == 14 and sg[0][5] == (7, 7)
        bq_sigs.append(sg)
    assert bq_sigs[0] == bq_sigs[1] == bq_sigs[2]

    # 3. Equal-evidence tied-FR molecule conservation sweep (no phantom +1 reads on odd counts!)
    for n, k, expect_call in [(14, 7, True), (14, 3, True), (15, 15, True), (40, 9, True), (100, 9, False)]:
        rr = build_indel_target(n, k, 60, 60, 35, 35)
        bam = _write_bam(tmp_path / f"tied_{n}_{k}.bam", rr, len(ref))
        vcf = tmp_path / f"tied_{n}_{k}.vcf"
        chiasm.call_variants(bam, fa, str(vcf), threads=4)
        sg = _call_sig(vcf, 19995, 20005)
        if expect_call:
            assert len(sg) == 1 and sg[0][4] == n and sg[0][5] == (n - k, k), f"tied({n},{k}): {sg}"
        else:
            assert sg == [], f"tied({n},{k}) expected no call, got {sg}"

    # 4. STEP 1A SNP overlapping mates: mismatched MAPQ (1 vs 60), tied (60 vs 60), R1<->R2 swap & strand swap!
    alt_b = "ACGT"[("ACGT".index(ref[20000]) + 1) % 4]
    def build_snp_target(mq1: int, mq2: int, disc: bool = False) -> list[pysam.AlignedSegment]:
        recs = list(bg)
        for i in range(14):
            p1, p2 = 19940, 19942
            s1 = list(ref[p1 : p1 + 150])
            s2 = list(ref[p2 : p2 + 150])
            if i < 7:
                s1[20000 - p1] = alt_b
                if not disc:
                    s2[20000 - p2] = alt_b
            f1 = 1 | 2 | 64 | (32 if (i % 2 == 0) else 16)
            f2 = 1 | 2 | 128 | (16 if (i % 2 == 0) else 32)
            recs.append(_mk(f"sp_{i}", p1, "".join(s1), [(0, 150)], f1, mq1, 35, p2, 152))
            recs.append(_mk(f"sp_{i}", p2, "".join(s2), [(0, 150)], f2, mq2, 35, p1, -152))
        return recs

    snp_a = build_snp_target(1, 60)
    snp_b = build_snp_target(60, 1)
    snp_sigs = []
    for name, rr in [("snp_1_60", snp_a), ("snp_60_1", snp_b), ("snp_r12", _swap_r1_r2(snp_a)), ("snp_str", _swap_strands(snp_a))]:
        bam = _write_bam(tmp_path / f"{name}.bam", rr, len(ref))
        vcf = tmp_path / f"{name}.vcf"
        chiasm.call_variants(bam, fa, str(vcf), threads=4)
        sg = _call_sig(vcf, 19995, 20005)
        assert len(sg) == 1 and sg[0][4] == 14 and sg[0][5] == (7, 7), f"{name}: {sg}"
        snp_sigs.append(sg)
    assert snp_sigs[0] == snp_sigs[1] == snp_sigs[2] == snp_sigs[3]

    # Tied SNP (60 vs 60) conserves DP == 14, AD == (7, 7)!
    bam_st = _write_bam(tmp_path / "snp_tied.bam", build_snp_target(60, 60), len(ref))
    vcf_st = tmp_path / "snp_tied.vcf"
    chiasm.call_variants(bam_st, fa, str(vcf_st), threads=4)
    sg_st = _call_sig(vcf_st, 19995, 20005)
    assert len(sg_st) == 1 and sg_st[0][4] == 14 and sg_st[0][5] == (7, 7)

    # Discordant SNP (R1=ALT, R2=REF) -> 0 FPs in both R1/R2 orders!
    snp_d = build_snp_target(60, 60, disc=True)
    for name, rr in [("snp_disc_orig", snp_d), ("snp_disc_r12", _swap_r1_r2(snp_d))]:
        bam = _write_bam(tmp_path / f"{name}.bam", rr, len(ref))
        vcf = tmp_path / f"{name}.vcf"
        chiasm.call_variants(bam, fa, str(vcf), threads=4)
        assert _call_sig(vcf, 19995, 20005) == []


@pytest.mark.parametrize("n_clean_ref", [0, 4, 20])
def test_disagreeing_overlapping_mates_are_conflicting_with_no_fixed_order(tmp_path: Path, n_clean_ref: int) -> None:
    """When both aligned mates disagree (one DEL, one REF), neither R1 nor R2 wins even with 0 or 4 clean REF pairs."""
    rng = random.Random(2026162 + n_clean_ref)
    ref = "".join(rng.choice("ACGT") for _ in range(30_000))
    fa = _write_fa(tmp_path / "r.fa", ref)
    gate_dels = [2000 + i * 900 for i in range(15)]
    gate_snps = [2500 + i * 900 for i in range(15)]
    bg = _bg_reads(ref, gate_dels, gate_snps, rng, 19750, 20250)

    recs = list(bg)
    for i in range(20 + n_clean_ref):
        p1, p2 = 19940, 19942
        s_ref1, c_ref1 = ref[p1 : p1 + 150], [(0, 150)]
        s_ref2, c_ref2 = ref[p2 : p2 + 150], [(0, 150)]
        o1 = 20000 - p1
        s_del1, c_del1 = ref[p1 : p1 + o1] + ref[p1 + o1 + 2 : p1 + 152], [(0, o1), (2, 2), (0, 150 - o1)]
        f1 = 1 | 2 | 64 | (32 if (i % 2 == 0) else 16)
        f2 = 1 | 2 | 128 | (16 if (i % 2 == 0) else 32)
        if i < 20:
            recs.append(_mk(f"disc_{i}", p1, s_del1, c_del1, f1, 60, 35, p2, 152))
            recs.append(_mk(f"disc_{i}", p2, s_ref2, c_ref2, f2, 60, 35, p1, -152))
        else:
            recs.append(_mk(f"ref_{i}", p1, s_ref1, c_ref1, f1, 60, 35, p2, 150))
            recs.append(_mk(f"ref_{i}", p2, s_ref2, c_ref2, f2, 60, 35, p1, -150))

    for name, rr in [("orig", recs), ("r12_swap", _swap_r1_r2(recs)), ("str_swap", _swap_strands(recs))]:
        bam = _write_bam(tmp_path / f"{name}.bam", rr, len(ref))
        vcf = tmp_path / f"{name}.vcf"
        chiasm.call_variants(bam, fa, str(vcf), threads=4)
        assert _call_sig(vcf, 19995, 20005) == [], f"{name} (n_ref={n_clean_ref}): discordant mates should produce 0 FPs"


def test_sv_symmetric_strand_rounding_under_strand_swap(tmp_path: Path) -> None:
    """PR #2 sv_flow.hpp fix: fractional MAPQ weights must be 100% invariant to strand swap."""
    rng = random.Random(2026163)
    ref = "".join(rng.choice("ACGT") for _ in range(40_000))
    fa = _write_fa(tmp_path / "r.fa", ref)
    sv_pos, sv_len = 20_000, 200
    recs: list[pysam.AlignedSegment] = []
    for i in range(400):
        p = rng.randint(0, len(ref) - 2100)
        if sv_pos - 1800 <= p <= sv_pos + 400:
            continue
        recs.append(_mk(f"bg_{i}", p, ref[p : p + 2000], [(0, 2000)], 16 if (i & 1) else 0, 60, 35))
    for i in range(10):
        p = sv_pos - 900
        recs.append(_mk(f"ref_{i}", p, ref[p : p + 2000], [(0, 2000)], 16 if (i & 1) else 0, 60, 35))
    for i, (st, mq) in enumerate([(0, 3), (0, 3), (0, 3), (0, 3), (0, 3), (0, 60),
                                   (16, 3), (16, 3), (16, 3), (16, 3), (16, 3), (16, 60), (16, 60)]):
        p = sv_pos - 900
        o = sv_pos - p
        s = ref[p : p + o] + ref[p + o + sv_len : p + 2000 + sv_len]
        recs.append(_mk(f"sv_{i}", p, s, [(0, o), (2, sv_len), (0, 2000 - o)], st, mq, 35))

    recs_swapped = [_mk(r.query_name, r.reference_start, r.query_sequence, list(r.cigartuples), r.flag ^ 16, r.mapping_quality, 35) for r in recs]
    bam_a = _write_bam(tmp_path / "sv_a.bam", recs, len(ref))
    bam_b = _write_bam(tmp_path / "sv_b.bam", recs_swapped, len(ref))
    v_a = tmp_path / "sv_a.vcf"
    v_b = tmp_path / "sv_b.vcf"
    chiasm.call_variants(bam_a, fa, str(v_a), threads=4)
    chiasm.call_variants(bam_b, fa, str(v_b), threads=4)
    sa = _call_sig(v_a, sv_pos - 50, sv_pos + 50)
    sb = _call_sig(v_b, sv_pos - 50, sv_pos + 50)
    assert len(sa) == 1 and sa == sb


@pytest.mark.parametrize("contig_len", [100_000, 400_000, 1_200_000])
def test_structureless_pure_null_three_sizes_paired_overlapping(tmp_path: Path, contig_len: int) -> None:
    """Structureless paired-end overlapping 40x null at 3 distinct sizes reaching multi-chunk streaming -> 0 FPs."""
    rng = random.Random(2026164 + contig_len)
    ref = "".join(rng.choice("ACGT") for _ in range(contig_len))
    fa = _write_fa(tmp_path / f"null_{contig_len}.fa", ref)
    recs: list[pysam.AlignedSegment] = []
    rlen, frag_len = 150, 200  # 100 bp mate overlap -> exercises STEP 1A/1B/1C paired-end path!
    n_pairs = int(40 * contig_len / (2 * rlen))
    for i in range(n_pairs):
        p1 = rng.randint(0, contig_len - frag_len - 1)
        p2 = p1 + frag_len - rlen
        s1 = list(ref[p1 : p1 + rlen])
        s2 = list(ref[p2 : p2 + rlen])
        if rng.random() < 0.15:
            pe = rng.randint(0, rlen - 1)
            s1[pe] = "ACGT"[("ACGT".index(s1[pe]) + rng.randint(1, 3)) % 4]
        if rng.random() < 0.15:
            pe = rng.randint(0, rlen - 1)
            s2[pe] = "ACGT"[("ACGT".index(s2[pe]) + rng.randint(1, 3)) % 4]
        f1r2 = (i & 1) == 0
        f1 = 1 | 2 | (64 if f1r2 else 128) | 32
        f2 = 1 | 2 | (128 if f1r2 else 64) | 16
        recs.append(_mk(f"np_{i}", p1, "".join(s1), [(0, rlen)], f1, 60, 35, p2, frag_len))
        recs.append(_mk(f"np_{i}", p2, "".join(s2), [(0, rlen)], f2, 60, 35, p1, -frag_len))
    bam = _write_bam(tmp_path / f"null_{contig_len}.bam", recs, contig_len)
    vcf = tmp_path / f"null_{contig_len}.vcf"
    chiasm.call_variants(bam, fa, str(vcf), threads=4)
    n_calls = sum(1 for _ in pysam.VariantFile(str(vcf)))
    assert n_calls == 0, f"Expected 0 calls on {contig_len} bp paired-overlapping null, got {n_calls}"


def test_low_mapq_disagreeing_mate_does_not_veto_high_mapq_mate(tmp_path: Path) -> None:
    """A poorly mapped mate (MAPQ=1 or 5, below STEP1C_MIN_MAPQ) must not veto a MAPQ=60 mate."""
    rng = random.Random(2026165)
    ref = "".join(rng.choice("ACGT") for _ in range(30_000))
    fa = _write_fa(tmp_path / "r.fa", ref)
    gate_dels = [2000 + i * 900 for i in range(15)]
    gate_snps = [2500 + i * 900 for i in range(15)]
    bg = _bg_reads(ref, gate_dels, gate_snps, rng, 19750, 20250)

    for low_mq in (1, 5):
        recs = list(bg)
        for i in range(14):
            p1, p2 = 19940, 19942
            o1 = 20000 - p1
            s_del = ref[p1 : p1 + o1] + ref[p1 + o1 + 2 : p1 + 152]
            c_del = [(0, o1), (2, 2), (0, 150 - o1)]
            f1 = 1 | 2 | 64 | (32 if (i % 2 == 0) else 16)
            f2 = 1 | 2 | 128 | (16 if (i % 2 == 0) else 32)
            if i < 7:
                recs.append(_mk(f"dm_{i}", p1, s_del, c_del, f1, 60, 35, p2, 152))
                recs.append(_mk(f"dm_{i}", p2, ref[p2 : p2 + 150], [(0, 150)], f2, low_mq, 35, p1, -152))
            else:
                recs.append(_mk(f"rm_{i}", p1, ref[p1 : p1 + 150], [(0, 150)], f1, 60, 35, p2, 150))
                recs.append(_mk(f"rm_{i}", p2, ref[p2 : p2 + 150], [(0, 150)], f2, 60, 35, p1, -150))
        sigs = []
        for tag, rr in [("orig", recs), ("r12", _swap_r1_r2(recs))]:
            bam = _write_bam(tmp_path / f"lm_del_{low_mq}_{tag}.bam", rr, len(ref))
            vcf = tmp_path / f"lm_del_{low_mq}_{tag}.vcf"
            chiasm.call_variants(bam, fa, str(vcf), threads=4)
            sg = _call_sig(vcf, 19995, 20005)
            assert len(sg) == 1 and sg[0][4] == 14 and sg[0][5] == (7, 7), f"del mq={low_mq} {tag}: {sg}"
            sigs.append(sg)
        assert sigs[0] == sigs[1]

    alt_b = "ACGT"[("ACGT".index(ref[20000]) + 1) % 4]
    recs = list(bg)
    for i in range(14):
        p1, p2 = 19940, 19942
        s1 = list(ref[p1 : p1 + 150])
        if i < 7:
            s1[20000 - p1] = alt_b
        f1 = 1 | 2 | 64 | (32 if (i % 2 == 0) else 16)
        f2 = 1 | 2 | 128 | (16 if (i % 2 == 0) else 32)
        recs.append(_mk(f"sm_{i}", p1, "".join(s1), [(0, 150)], f1, 60, 35, p2, 150))
        recs.append(_mk(f"sm_{i}", p2, ref[p2 : p2 + 150], [(0, 150)], f2, 1 if i < 7 else 60, 35, p1, -150))
    snp_sigs = []
    for tag, rr in [("orig", recs), ("r12", _swap_r1_r2(recs))]:
        bam = _write_bam(tmp_path / f"lm_snp_{tag}.bam", rr, len(ref))
        vcf = tmp_path / f"lm_snp_{tag}.vcf"
        chiasm.call_variants(bam, fa, str(vcf), threads=4)
        sg = _call_sig(vcf, 19995, 20005)
        assert len(sg) == 1 and sg[0][4] == 14 and sg[0][5] == (7, 7), f"snp {tag}: {sg}"
        snp_sigs.append(sg)
    assert snp_sigs[0] == snp_sigs[1]
