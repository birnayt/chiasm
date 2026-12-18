"""Regression tests for consistent MAPQ probability weighting on indels and SVs.

Verifies that:
- Pure MAPQ=0 indels (DEL, INS) and CIGAR SVs emit 0 calls (matching SNPs).
- Mixed MAPQ=60 REF + MAPQ=0 ALT indels emit 0 calls.
- Symmetric positive controls: true MAPQ=60 indels/SV, a true MAPQ=20 het indel
  with extra MAPQ=0 REF noise, an intermediate MAPQ=6 het indel (w_mq = 0.749),
  paired-end overlapping FR molecules where R1 has MAPQ=0 and R2 has MAPQ=60,
  and balanced 40x overlapping FR equal-MAPQ molecules (20F/20R) all remain
  recalled with strict VCF invariants and order-independent output.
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


def _mk_read(
    qname: str,
    pos: int,
    seq: str,
    cigar: list[tuple[int, int]],
    rev: bool,
    mapq: int,
    extra_flag: int = 0,
    mpos: int = -1,
    tlen: int = 0,
) -> pysam.AlignedSegment:
    a = pysam.AlignedSegment()
    a.query_name = qname
    a.reference_id = 0
    a.reference_start = pos
    a.flag = (16 if rev else 0) | extra_flag
    a.mapping_quality = mapq
    a.cigar = cigar
    a.query_sequence = seq
    a.query_qualities = pysam.qualitystring_to_array("D" * len(seq))
    if mpos >= 0:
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


def test_mapq0_indels_and_svs_rejected_while_true_and_intermediate_mq_preserved(tmp_path: Path) -> None:
    rng = random.Random(2026152)
    L = 70_000
    seq = "".join(rng.choice("ACGT") for _ in range(L))
    fa = _write_fa(tmp_path / "mq0.fa", "chr1", seq)

    recs: list[pysam.AlignedSegment] = []
    # Background 50x paired-end FR coverage over [0, 24_000) with 5 true het 2-bp DELs
    # so Pass-0 detects is_paired=True and the global INDEL E-gate opens cleanly.
    true_dels = [4_000, 8_000, 12_000, 16_000, 20_000]
    rlen = 150
    frag_len = 180
    for i in range(50 * 24_000 // frag_len):
        p = rng.randint(0, 24_000 - frag_len - 10)
        r2_st = p + (frag_len - rlen)
        f1r2 = ((i // 2) % 2 == 0)
        flgL = (64 if f1r2 else 128) | 3 | 32
        flgR = (128 if f1r2 else 64) | 3 | 16
        hap = i % 2
        hit = None
        if hap == 1:
            for dp in true_dels:
                if r2_st + 15 <= dp <= p + rlen - 20:
                    hit = dp
                    break
        if hit is not None:
            cut1 = hit - p + 1
            cut2 = hit - r2_st + 1
            frag_s = seq[p : hit + 1] + seq[hit + 3 : p + frag_len + 2]
            sL, sR = frag_s[:rlen], frag_s[frag_len - rlen : frag_len]
            cL = [(0, cut1), (2, 2), (0, rlen - cut1)]
            cR = [(0, cut2), (2, 2), (0, rlen - cut2)]
            tl = frag_len + 2
        else:
            frag_s = seq[p : p + frag_len]
            sL, sR = frag_s[:rlen], frag_s[frag_len - rlen : frag_len]
            cL = cR = [(0, rlen)]
            tl = frag_len
        recs.append(_mk_read(f"bg_{i}", p, sL, cL, False, 60, extra_flag=flgL, mpos=r2_st, tlen=tl))
        recs.append(_mk_read(f"bg_{i}", r2_st, sR, cR, True, 60, extra_flag=flgR, mpos=p, tlen=-tl))

    # Positive control 1: true MAPQ=20 het 2-bp DEL at 25_000 + extra MAPQ=0 REF noise reads
    pos_true_mq20 = 25_000
    for i in range(40):
        rev = bool(i % 2)
        st = pos_true_mq20 - 75
        if i < 20:
            s = seq[st : pos_true_mq20 + 1] + seq[pos_true_mq20 + 3 : pos_true_mq20 + 77]
            recs.append(_mk_read(f"tmq20_alt_{i}", st, s, [(0, 76), (2, 2), (0, 74)], rev, 20))
        else:
            recs.append(_mk_read(f"tmq20_ref_{i}", st, seq[st : st + 150], [(0, 150)], rev, 20))
    for i in range(20):
        st = pos_true_mq20 - 75
        recs.append(_mk_read(f"tmq20_noise0_{i}", st, seq[st : st + 150], [(0, 150)], bool(i % 2), 0))

    # Positive control 2: intermediate MAPQ=6 het 2-bp DEL at 27_500 (w_mq = 0.749)
    pos_true_mq6 = 27_500
    for i in range(40):
        rev = bool(i % 2)
        st = pos_true_mq6 - 75
        if i < 20:
            s = seq[st : pos_true_mq6 + 1] + seq[pos_true_mq6 + 3 : pos_true_mq6 + 77]
            recs.append(_mk_read(f"tmq6_alt_{i}", st, s, [(0, 76), (2, 2), (0, 74)], rev, 6))
        else:
            recs.append(_mk_read(f"tmq6_ref_{i}", st, seq[st : st + 150], [(0, 150)], rev, 6))

    # Positive control 3: paired-end overlapping FR molecules where R1 has MAPQ=0 and R2 has MAPQ=60
    # (both carrying the 2-bp DEL); verifies R2 fallback when R1 has MAPQ=0 in STEP 1B under reversed tie order.
    pos_tie_mq = 30_000
    for i in range(40):
        is_alt = (i < 20)
        f1r2 = ((i // 2) % 2 == 0)
        st = pos_tie_mq - 75
        r2_st = st + (frag_len - rlen)
        r1_pos, r2_pos = (st, r2_st) if f1r2 else (r2_st, st)
        r1_rev, r2_rev = (not f1r2), f1r2
        r1_flg = 0x1 | 0x2 | 0x40 | (0x20 if f1r2 else 0x0)
        r2_flg = 0x1 | 0x2 | 0x80 | (0x0 if f1r2 else 0x20)
        if is_alt:
            frag_s = seq[st : pos_tie_mq + 1] + seq[pos_tie_mq + 3 : st + frag_len + 2]
            s1 = frag_s[:rlen] if f1r2 else frag_s[frag_len - rlen : frag_len]
            s2 = frag_s[frag_len - rlen : frag_len] if f1r2 else frag_s[:rlen]
            cut1 = pos_tie_mq - r1_pos + 1
            cut2 = pos_tie_mq - r2_pos + 1
            c1 = [(0, cut1), (2, 2), (0, rlen - cut1)]
            c2 = [(0, cut2), (2, 2), (0, rlen - cut2)]
            tl = frag_len + 2
        else:
            frag_s = seq[st : st + frag_len]
            s1 = frag_s[:rlen] if f1r2 else frag_s[frag_len - rlen : frag_len]
            s2 = frag_s[frag_len - rlen : frag_len] if f1r2 else frag_s[:rlen]
            c1 = c2 = [(0, rlen)]
            tl = frag_len
        t1 = tl if f1r2 else -tl
        t2 = -tl if f1r2 else tl
        recs.append(_mk_read(f"tmix_{i}", r1_pos, s1, c1, r1_rev, 0, extra_flag=r1_flg, mpos=r2_pos, tlen=t1))
        recs.append(_mk_read(f"tmix_{i}", r2_pos, s2, c2, r2_rev, 60, extra_flag=r2_flg, mpos=r1_pos, tlen=t2))

    # Positive control 4: true MAPQ=60 100-bp SV DEL at 33_000 (400 bp reads, 30x het)
    true_sv_pos = 33_000
    for i in range(30):
        rev = bool(i % 2)
        st = true_sv_pos - 150
        if i < 15:
            s = seq[st : true_sv_pos + 1] + seq[true_sv_pos + 101 : true_sv_pos + 250]
            recs.append(_mk_read(f"tsv_alt_{i}", st, s, [(0, 151), (2, 100), (0, 149)], rev, 60))
        else:
            recs.append(_mk_read(f"tsv_ref_{i}", st, seq[st : st + 400], [(0, 400)], rev, 60))

    # Positive control 5: balanced 40x overlapping FR equal-MAPQ het 2-bp DEL (20F/20R molecules)
    # Guards against strand-based same-read_id tie-breaking collapsing FR indels onto one strand.
    pos_ov_fr = 37_000
    for i in range(40):
        is_alt = (i % 2 == 0)
        f1r2 = ((i // 2) % 2 == 0)
        st = pos_ov_fr - 75
        r2_st = st + (frag_len - rlen)
        flgL = 0x1 | 0x2 | (0x40 if f1r2 else 0x80) | 0x20
        flgR = 0x1 | 0x2 | (0x80 if f1r2 else 0x40)
        if is_alt:
            frag_s = seq[st : pos_ov_fr + 1] + seq[pos_ov_fr + 3 : st + frag_len + 2]
            sL, sR = frag_s[:rlen], frag_s[frag_len - rlen : frag_len]
            cutL = pos_ov_fr - st + 1
            cutR = pos_ov_fr - r2_st + 1
            cL = [(0, cutL), (2, 2), (0, rlen - cutL)]
            cR = [(0, cutR), (2, 2), (0, rlen - cutR)]
            tl = frag_len + 2
        else:
            frag_s = seq[st : st + frag_len]
            sL, sR = frag_s[:rlen], frag_s[frag_len - rlen : frag_len]
            cL = cR = [(0, rlen)]
            tl = frag_len
        recs.append(_mk_read(f"ovfr_{i}", st, sL, cL, False, 60, extra_flag=flgL, mpos=r2_st, tlen=tl))
        recs.append(_mk_read(f"ovfr_{i}", r2_st, sR, cR, True, 60, extra_flag=flgR, mpos=st, tlen=-tl))

    # Pure MAPQ=0 traps in [40_000, 70_000): 2-bp DEL, 3-bp INS, 100-bp SV DEL
    mq0_del, mq0_ins, mq0_sv = 43_000, 46_000, 50_000
    for i in range(40):
        rev = bool(i % 2)
        st = mq0_del - 75
        s_del = seq[st : mq0_del + 1] + seq[mq0_del + 3 : mq0_del + 77]
        recs.append(_mk_read(f"mq0_del_{i}", st, s_del, [(0, 76), (2, 2), (0, 74)], rev, 0))

        st = mq0_ins - 75
        s_ins = seq[st : mq0_ins + 1] + "GTC" + seq[mq0_ins + 1 : mq0_ins + 75]
        recs.append(_mk_read(f"mq0_ins_{i}", st, s_ins, [(0, 76), (1, 3), (0, 74)], rev, 0))

        st = mq0_sv - 150
        s_sv = seq[st : mq0_sv + 1] + seq[mq0_sv + 101 : mq0_sv + 250]
        recs.append(_mk_read(f"mq0_sv_{i}", st, s_sv, [(0, 151), (2, 100), (0, 149)], rev, 0))

    # Mixed MAPQ=60 REF (30x) + MAPQ=0 ALT (25x) traps at 56_000 (2-bp DEL) and 60_000 (3-bp INS)
    mix_del, mix_ins = 56_000, 60_000
    for p_mix in (mix_del, mix_ins):
        for i in range(30):
            st = p_mix - 75
            recs.append(_mk_read(f"mix_ref_{p_mix}_{i}", st, seq[st : st + 150], [(0, 150)], bool(i % 2), 60))
    for i in range(25):
        rev = bool(i % 2)
        st = mix_del - 75
        s_del = seq[st : mix_del + 1] + seq[mix_del + 3 : mix_del + 77]
        recs.append(_mk_read(f"mix_del_{i}", st, s_del, [(0, 76), (2, 2), (0, 74)], rev, 0))

        st = mix_ins - 75
        s_ins = seq[st : mix_ins + 1] + "ATG" + seq[mix_ins + 1 : mix_ins + 75]
        recs.append(_mk_read(f"mix_ins_{i}", st, s_ins, [(0, 76), (1, 3), (0, 74)], rev, 0))

    bam_fwd = _write_bam(tmp_path / "mq0_fwd.bam", "chr1", L, recs)
    bam_rev = _write_bam(tmp_path / "mq0_rev.bam", "chr1", L, list(reversed(recs)))

    assert chiasm.calibrate_channel(bam_fwd, fa).is_paired is True

    vcf_t4 = tmp_path / "mq0_t4.vcf"
    vcf_t1 = tmp_path / "mq0_t1.vcf"
    vcf_rev = tmp_path / "mq0_rev.vcf"
    assert chiasm.call_variants(bam_fwd, fa, str(vcf_t4), threads=4) == 0
    assert chiasm.call_variants(bam_fwd, fa, str(vcf_t1), threads=1) == 0
    assert chiasm.call_variants(bam_rev, fa, str(vcf_rev), threads=4) == 0

    assert _vcf_body_lines(vcf_t4) == _vcf_body_lines(vcf_t1)
    assert _vcf_body_lines(vcf_t4) == _vcf_body_lines(vcf_rev)

    calls = list(pysam.VariantFile(str(vcf_t4)))
    # 0 emitted calls of any class in the MAPQ=0 trap region [40_000, 70_000)
    mq0_fps = [(r.pos, r.info.get("VCLASS"), r.qual) for r in calls if r.pos >= 40_000]
    assert mq0_fps == [], f"MAPQ=0 reads falsely emitted calls: {mq0_fps}"

    def _has_2bp_het_del(target_pos0: int) -> bool:
        for r in calls:
            if abs(r.pos - (target_pos0 + 1)) <= 5 and r.info.get("VCLASS") == "INDEL":
                if len(r.ref) - len(r.alts[0]) == 2 and tuple(sorted(r.samples[0]["GT"])) == (0, 1):
                    return True
        return False

    for dp in true_dels:
        assert _has_2bp_het_del(dp), f"Lost true MAPQ=60 2-bp het DEL near {dp + 1}"
    assert _has_2bp_het_del(pos_true_mq20), "Lost true MAPQ=20 het DEL with MAPQ=0 REF noise"
    assert _has_2bp_het_del(pos_true_mq6), "Lost true intermediate MAPQ=6 het DEL"
    assert _has_2bp_het_del(pos_tie_mq), "Lost paired-end R1-MAPQ=0/R2-MAPQ=60 het DEL"
    assert _has_2bp_het_del(pos_ov_fr), "Lost balanced overlapping FR equal-MAPQ het DEL"

    for label, target_pos0 in [("tmix", pos_tie_mq), ("ov_fr", pos_ov_fr)]:
        hits = [
            r for r in calls
            if abs(r.pos - (target_pos0 + 1)) <= 5 and r.info.get("VCLASS") == "INDEL"
        ]
        assert len(hits) == 1, f"Expected 1 {label} call near {target_pos0 + 1}, got {hits}"
        s0 = hits[0].samples[0]
        assert s0["DP"] == 40 and tuple(s0["AD"]) == (20, 20), f"{label} wrong counts: DP={s0['DP']} AD={s0['AD']}"
        assert tuple(hits[0].info["SAF"]) == (10, 10), f"{label} broken strand balance: SAF={hits[0].info['SAF']}"

    sv_hits = [
        r for r in calls
        if abs(r.pos - (true_sv_pos + 1)) <= 20
        and r.info.get("VCLASS") == "SV"
        and r.info.get("SVTYPE") == "DEL"
    ]
    assert len(sv_hits) == 1, f"Lost true MAPQ=60 100-bp SV DEL: {sv_hits}"

    for r in calls:
        s = r.samples[0]
        gt = s["GT"]
        assert gt is not None and all(g is not None for g in gt)
        if len(gt) == 2:
            a, b = sorted(gt)
            assert s["PL"][b * (b + 1) // 2 + a] == 0
        else:
            assert s["PL"][gt[0]] == 0
