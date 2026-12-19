"""Regression tests for STEP 1C mate deduplication edge-case hardening (follow-up to #3).

Verifies three edge cases:
1. Left-soft-clipped R1 reads near contig coordinate 0 whose clip-extended start
   (r1_phys_beg = aln_pos - lsc) is negative still deduplicate overlapping R2 via has_r1.
2. Malformed reads carrying both BAM_FREAD1 and BAM_FREAD2 flags (0x40 | 0x80) do not
   deduplicate themselves out of STEP 1C realignment (mixed with 8 normal pairs so STEP 1C
   commits DP=8 on main instead of falling back to STEP 1B).
3. Left-soft-clipped R1 reads whose aligned start lies past rw.core_end + 16 contribute
   once with a spanning R2, whether or not unrelated reads advance active_lo. A late
   R1 can still supply support if the R2 fails an existing eligibility check.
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
    flag: int,
    mapq: int = 60,
    mpos: int = -1,
    tlen: int = 0,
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


@pytest.mark.parametrize(
    ("with_bystanders", "r2_case"),
    [
        pytest.param(True, "spanning", id="with-bystanders"),
        pytest.param(False, "spanning", id="no-bystanders"),
        pytest.param(False, "low-mapq", id="some-r2-below-mapq"),
        pytest.param(False, "duplicate", id="some-r2-duplicate"),
        pytest.param(False, "short", id="some-r2-do-not-span"),
    ],
)
def test_step1c_mate_dedup_hardening_edge_cases(
    tmp_path: Path, with_bystanders: bool, r2_case: str
) -> None:
    rng = random.Random(2026154)
    L = 52_000
    seq = "".join(rng.choice("ACGT") for _ in range(L))
    fa = _write_fa(tmp_path / "harden.fa", "chr1", seq)

    rlen = 150
    frag_len = 180
    recs: list[pysam.AlignedSegment] = []

    # Case 1: Soft-clipped R1 at contig coordinate 0 (30S120M -> r1_phys_beg = -30 < 0).
    # R2 covers [0, 150) cleanly. On main (r1_phys_beg >= 0), R2 is NOT deduplicated (DP=80).
    del_zero_sc_pos = 50
    for i in range(40):
        is_alt = (i % 2 == 0)
        f1r2 = ((i // 2) % 2 == 0)
        r1_flg = 0x1 | 0x2 | 0x40 | (0x20 if f1r2 else 0x10)
        r2_flg = 0x1 | 0x2 | 0x80 | (0x10 if f1r2 else 0x20)
        if is_alt:
            cut = del_zero_sc_pos + 1
            s1 = ("A" * 30) + seq[0:cut] + seq[del_zero_sc_pos + 3 : 122]
            c1 = [(4, 30), (0, cut), (2, 2), (0, 120 - cut)]
            s2 = seq[0:cut] + seq[del_zero_sc_pos + 3 : 152]
            c2 = [(0, cut), (2, 2), (0, 150 - cut)]
            tl = 152
        else:
            s1 = ("A" * 30) + seq[0:120]
            c1 = [(4, 30), (0, 120)]
            s2 = seq[0:150]
            c2 = [(0, 150)]
            tl = 150
        recs.append(_mk_read(f"zsc_{i}", 0, s1, c1, r1_flg, mpos=0, tlen=(tl if f1r2 else -tl)))
        recs.append(_mk_read(f"zsc_{i}", 0, s2, c2, r2_flg, mpos=0, tlen=(-tl if f1r2 else tl)))

    # Case 2: Malformed reads with both BAM_FREAD1 and BAM_FREAD2 set (0x40 | 0x80, mate unmapped).
    # 32 malformed reads + 8 normal overlapping FR pairs = 40 total (20 ALT, 20 REF).
    # On main, the 32 malformed reads skip themselves in STEP 1C, leaving only the 8 normal pairs (DP=8).
    del_both_flags_pos = 10_000
    for i in range(32):
        is_alt = (i % 2 == 0)
        rev = ((i // 2) % 2 == 1)
        flg = 0x1 | 0x8 | 0x40 | 0x80 | (0x10 if rev else 0x0)
        st = del_both_flags_pos - 70
        if is_alt:
            cut = del_both_flags_pos - st + 1
            s = seq[st : del_both_flags_pos + 1] + seq[del_both_flags_pos + 3 : del_both_flags_pos + 3 + (rlen - cut)]
            cig = [(0, cut), (2, 2), (0, rlen - cut)]
        else:
            s = seq[st : st + rlen]
            cig = [(0, rlen)]
        recs.append(_mk_read(f"both_{i}", st, s, cig, flg))
    for i in range(8):
        is_alt = (i % 2 == 0)
        f1r2 = ((i // 2) % 2 == 0)
        st = del_both_flags_pos - 75
        r2_st = st + (frag_len - rlen)
        flgL = 0x1 | 0x2 | (0x40 if f1r2 else 0x80) | 0x20
        flgR = 0x1 | 0x2 | (0x80 if f1r2 else 0x40) | 0x10
        if is_alt:
            frag_s = seq[st : del_both_flags_pos + 1] + seq[del_both_flags_pos + 3 : st + frag_len + 2]
            sL, sR = frag_s[:rlen], frag_s[frag_len - rlen : frag_len]
            cutL, cutR = del_both_flags_pos - st + 1, del_both_flags_pos - r2_st + 1
            cL = [(0, cutL), (2, 2), (0, rlen - cutL)]
            cR = [(0, cutR), (2, 2), (0, rlen - cutR)]
            tl = frag_len + 2
        else:
            frag_s = seq[st : st + frag_len]
            sL, sR = frag_s[:rlen], frag_s[frag_len - rlen : frag_len]
            cL = cR = [(0, rlen)]
            tl = frag_len
        recs.append(_mk_read(f"bnorm_{i}", st, sL, cL, flgL, mpos=r2_st, tlen=tl))
        recs.append(_mk_read(f"bnorm_{i}", r2_st, sR, cR, flgR, mpos=st, tlen=-tl))

    # Case 3: Left-soft-clipped R1 aligned past rw.core_end + 16 (aln_pos = 20_050, 90S60M ->
    # r1_phys_beg = 19_960 <= rw.core_beg - 6). Unclipped bystander reads at 20_035 advance
    # active_lo past rw before R1 arrives, so R1 never enters rw.
    # 32 lscp pairs + 8 normal overlapping FR pairs = 40 total (20 ALT, 20 REF).
    # In some templates only the soft-clipped R1 contributes to Step 1C.
    del_lsc_past_pos = 20_000
    for i in range(32):
        is_alt = (i % 2 == 0)
        f1r2 = ((i // 2) % 2 == 0)
        r1_pos = del_lsc_past_pos + 50
        r2_pos = del_lsc_past_pos - 70
        r1_flg = 0x1 | 0x2 | 0x40 | (0x10 if f1r2 else 0x20)
        r2_flg = 0x1 | 0x2 | 0x80 | (0x20 if f1r2 else 0x10)
        s1 = ("A" * 90) + seq[r1_pos : r1_pos + 60]
        c1 = [(4, 90), (0, 60)]
        if is_alt:
            cut2 = del_lsc_past_pos - r2_pos + 1
            s2 = seq[r2_pos : del_lsc_past_pos + 1] + seq[del_lsc_past_pos + 3 : del_lsc_past_pos + 3 + (rlen - cut2)]
            c2 = [(0, cut2), (2, 2), (0, rlen - cut2)]
            tl = 182
        else:
            s2 = seq[r2_pos : r2_pos + rlen]
            c2 = [(0, rlen)]
            tl = 180
        mapq2 = 60
        if i in (1, 3, 5, 7):
            if r2_case == "low-mapq":
                mapq2 = 1
            elif r2_case == "duplicate":
                r2_flg |= 0x400
            elif r2_case == "short":
                s2 = s2[:50]
                c2 = [(0, len(s2))]
        recs.append(_mk_read(f"lscp_{i}", r1_pos, s1, c1, r1_flg, mpos=r2_pos, tlen=(-tl if f1r2 else tl)))
        recs.append(_mk_read(f"lscp_{i}", r2_pos, s2, c2, r2_flg, mapq=mapq2, mpos=r1_pos, tlen=(tl if f1r2 else -tl)))
    for i in range(8):
        is_alt = (i % 2 == 0)
        f1r2 = ((i // 2) % 2 == 0)
        st = del_lsc_past_pos - 75
        r2_st = st + (frag_len - rlen)
        flgL = 0x1 | 0x2 | (0x40 if f1r2 else 0x80) | 0x20
        flgR = 0x1 | 0x2 | (0x80 if f1r2 else 0x40) | 0x10
        if is_alt:
            frag_s = seq[st : del_lsc_past_pos + 1] + seq[del_lsc_past_pos + 3 : st + frag_len + 2]
            sL, sR = frag_s[:rlen], frag_s[frag_len - rlen : frag_len]
            cutL, cutR = del_lsc_past_pos - st + 1, del_lsc_past_pos - r2_st + 1
            cL = [(0, cutL), (2, 2), (0, rlen - cutL)]
            cR = [(0, cutR), (2, 2), (0, rlen - cutR)]
            tl = frag_len + 2
        else:
            frag_s = seq[st : st + frag_len]
            sL, sR = frag_s[:rlen], frag_s[frag_len - rlen : frag_len]
            cL = cR = [(0, rlen)]
            tl = frag_len
        recs.append(_mk_read(f"lnorm_{i}", st, sL, cL, flgL, mpos=r2_st, tlen=tl))
        recs.append(_mk_read(f"lnorm_{i}", r2_st, sR, cR, flgR, mpos=st, tlen=-tl))
    if with_bystanders:
        for j in range(4):
            bp = del_lsc_past_pos + 35
            recs.append(_mk_read(f"byst_{j}", bp, seq[bp : bp + rlen], [(0, rlen)], 0x1 | 0x8 | 0x40))

    # Background paired-end het 2-bp DEL loci so global INDEL E-gate opens consistently on main and fix.
    for bg_pos in (30_000, 34_000, 38_000, 42_000, 46_000):
        for i in range(40):
            is_alt = (i % 2 == 0)
            f1r2 = ((i // 2) % 2 == 0)
            st = bg_pos - 75
            r2_st = st + (frag_len - rlen)
            flgL = 0x1 | 0x2 | (0x40 if f1r2 else 0x80) | 0x20
            flgR = 0x1 | 0x2 | (0x80 if f1r2 else 0x40)
            if is_alt:
                frag_s = seq[st : bg_pos + 1] + seq[bg_pos + 3 : st + frag_len + 2]
                sL, sR = frag_s[:rlen], frag_s[frag_len - rlen : frag_len]
                cutL, cutR = bg_pos - st + 1, bg_pos - r2_st + 1
                cL = [(0, cutL), (2, 2), (0, rlen - cutL)]
                cR = [(0, cutR), (2, 2), (0, rlen - cutR)]
                tl = frag_len + 2
            else:
                frag_s = seq[st : st + frag_len]
                sL, sR = frag_s[:rlen], frag_s[frag_len - rlen : frag_len]
                cL = cR = [(0, rlen)]
                tl = frag_len
            recs.append(_mk_read(f"bg_{bg_pos}_{i}", st, sL, cL, flgL, mpos=r2_st, tlen=tl))
            recs.append(_mk_read(f"bg_{bg_pos}_{i}", r2_st, sR, cR, flgR | 0x10, mpos=st, tlen=-tl))

    bam_fwd = _write_bam(tmp_path / "harden_fwd.bam", "chr1", L, recs)
    bam_rev = _write_bam(tmp_path / "harden_rev.bam", "chr1", L, list(reversed(recs)))

    assert chiasm.calibrate_channel(bam_fwd, fa).is_paired is True

    vcf_t4 = tmp_path / "harden_t4.vcf"
    vcf_t1 = tmp_path / "harden_t1.vcf"
    vcf_rev = tmp_path / "harden_rev.vcf"
    assert chiasm.call_variants(bam_fwd, fa, str(vcf_t4), threads=4) == 0
    assert chiasm.call_variants(bam_fwd, fa, str(vcf_t1), threads=1) == 0
    assert chiasm.call_variants(bam_rev, fa, str(vcf_rev), threads=4) == 0

    assert _vcf_body_lines(vcf_t4) == _vcf_body_lines(vcf_t1)
    assert _vcf_body_lines(vcf_t4) == _vcf_body_lines(vcf_rev)

    calls = list(pysam.VariantFile(str(vcf_t4)))

    def _one_hit(pos0: int, label: str):
        hits = [r for r in calls if abs(r.pos - (pos0 + 1)) <= 5 and r.info.get("VCLASS") == "INDEL"]
        assert len(hits) == 1, f"Expected 1 {label} call near {pos0 + 1}, got {[(r.pos, r.info.get('VCLASS')) for r in hits]}"
        return hits[0]

    for label, pos0 in [
        ("zero_coord_softclip_r1", del_zero_sc_pos),
        ("both_r1_r2_flags", del_both_flags_pos),
        ("lsc_r1_past_window", del_lsc_past_pos),
    ]:
        rec = _one_hit(pos0, label)
        s = rec.samples[0]
        assert s["DP"] == 40, f"{label}: expected DP=40, got DP={s['DP']} AD={s['AD']}"
        # This fixture checks total support when the other mate fails eligibility.
        if pos0 == del_lsc_past_pos and r2_case != "spanning":
            continue
        assert tuple(s["AD"]) == (20, 20), f"{label}: expected AD=20,20, got {s['AD']}"
        assert tuple(rec.info["SAF"]) == (10, 10), f"{label}: expected SAF=10,10, got {rec.info['SAF']}"
