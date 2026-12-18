"""Regression tests for CHIASM v1.5.1 scale-marginalized read-end Bayes factor:
- Rejects balanced-strand 1-3 bp read-end artifact traps (0 called)
- Preserves true germline het & hom SNPs at amplicon/contig edges (d=0, 1, 3; n=60..2000; including 0 ref reads)
- Preserves uniform-position 100x somatic mosaics
"""
from __future__ import annotations

from pathlib import Path
import random

import pytest

import chiasm

try:
    import pysam
    HAS_PYSAM = True
except ImportError:
    HAS_PYSAM = False


def _write_fa_fai(fa: Path, name: str, seq: str) -> None:
    with fa.open("w", encoding="utf-8") as fh:
        fh.write(f">{name}\n")
        for i in range(0, len(seq), 80):
            fh.write(seq[i : i + 80] + "\n")
    pysam.faidx(str(fa))


@pytest.mark.skipif(not HAS_PYSAM, reason="pysam required")
def test_read_end_trap_rejected_and_uniform_mosaic_preserved(tmp_path: Path) -> None:
    """Balanced-strand read-end trap (14 alt reads at 1-3 bp from read end inside 100x uniform ref)
    is rejected, while a uniform-position 15% somatic mosaic in the same BAM is recalled."""
    rng = random.Random(2026151)
    bases = "ACGT"
    mut = lambda c: bases[(bases.index(c) + 1) % 4]
    ref_seq = "".join(rng.choice(bases) for _ in range(30000))
    ref_fa = tmp_path / "re.fa"
    _write_fa_fai(ref_fa, "chrE", ref_seq)

    trap_pos, mos_pos = 12000, 20000
    trap_alt, mos_alt = mut(ref_seq[trap_pos]), mut(ref_seq[mos_pos])
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrE", "LN": len(ref_seq)}]}
    recs = []

    def add(name: str, st: int, s: list[str], rev: bool) -> None:
        a = pysam.AlignedSegment()
        a.query_name = name; a.query_sequence = "".join(s); a.flag = 16 if rev else 0
        a.reference_id = 0; a.reference_start = st; a.mapping_quality = 60
        a.cigar = [(0, len(s))]; a.query_qualities = pysam.qualitystring_to_array("D" * len(s))
        recs.append(a)

    for i in range(100 * 26000 // 150):
        st = rng.randint(0, 26000 - 150)
        s = list(ref_seq[st : st + 150])
        if st <= mos_pos < st + 150 and (i % 7 == 0):
            s[mos_pos - st] = mos_alt
        add(f"bg_{i}", st, s, bool(i % 2))

    for k in range(14):
        is_rev = k >= 7
        off = 1 + (k % 3)
        st = (trap_pos - off) if is_rev else (trap_pos + off + 1 - 150)
        s = list(ref_seq[st : st + 150])
        s[trap_pos - st] = trap_alt
        add(f"trap_{k}", st, s, is_rev)

    recs.sort(key=lambda x: x.reference_start)
    bam_p = str(tmp_path / "re.bam")
    with pysam.AlignmentFile(bam_p, "wb", header=hdr) as fout:
        for a in recs:
            fout.write(a)
    pysam.index(bam_p)

    out_vcf = str(tmp_path / "re.vcf")
    chiasm.call_variants(bam_p, str(ref_fa), out_vcf, threads=4)
    calls = {r.pos: r for r in pysam.VariantFile(out_vcf)}
    assert (trap_pos + 1) not in calls, f"Balanced-strand read-end trap was falsely called: {calls[trap_pos + 1]}"
    assert (mos_pos + 1) in calls, "Uniform 15% somatic mosaic was lost!"


@pytest.mark.skipif(not HAS_PYSAM, reason="pysam required")
@pytest.mark.parametrize("mode,d_off,n_amp,gt", [
    ("het", 3, 60, [0, 1]),
    ("hom", 3, 2000, [1, 1]),
    ("hom", 1, 500, [1, 1]),
    ("het", 0, 60, [0, 1]),
    ("hom", 0, 60, [1, 1]),
])
def test_amplicon_and_contig_edge_variants_preserved(
    tmp_path: Path, mode: str, d_off: int, n_amp: int, gt: list[int]
) -> None:
    """Scale-marginalized read-end BF must impose zero penalty when ref and alt share edge distance
    (including d=0 first-base SNPs and high-depth hom-alt amplicons with 0 ref reads)."""
    rng = random.Random(2026151)
    bases = "ACGT"
    mut = lambda c: bases[(bases.index(c) + 1) % 4]
    ref_seq = "".join(rng.choice(bases) for _ in range(40000))
    ref_fa = tmp_path / "amp.fa"
    _write_fa_fai(ref_fa, "chrE", ref_seq)
    amp_pos = 28000
    amp_alt = mut(ref_seq[amp_pos])
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrE", "LN": len(ref_seq)}]}
    recs = []

    def add(name: str, st: int, s: list[str], rev: bool) -> None:
        a = pysam.AlignedSegment()
        a.query_name = name; a.query_sequence = "".join(s); a.flag = 16 if rev else 0
        a.reference_id = 0; a.reference_start = st; a.mapping_quality = 60
        a.cigar = [(0, len(s))]; a.query_qualities = pysam.qualitystring_to_array("D" * len(s))
        recs.append(a)

    for i in range(100 * 26000 // 150):
        st = rng.randint(0, 26000 - 150)
        add(f"bg_{i}", st, list(ref_seq[st : st + 150]), bool(i % 2))
    for k in range(n_amp):
        st = amp_pos - d_off
        s = list(ref_seq[st : st + 150])
        if mode == "hom" or k % 2 == 0:
            s[d_off] = amp_alt
        add(f"amp_{k}", st, s, bool((k // 2) % 2))

    recs.sort(key=lambda x: x.reference_start)
    bam_p = str(tmp_path / "amp.bam")
    with pysam.AlignmentFile(bam_p, "wb", header=hdr) as fout:
        for a in recs:
            fout.write(a)
    pysam.index(bam_p)

    out_vcf = str(tmp_path / "amp.vcf")
    chiasm.call_variants(bam_p, str(ref_fa), out_vcf, threads=4)
    calls = {r.pos: r for r in pysam.VariantFile(out_vcf)}
    assert (amp_pos + 1) in calls and sorted(calls[amp_pos + 1].samples[0]["GT"]) == gt, (
        f"{mode} amplicon-edge SNP (d={d_off}, n={n_amp}) lost!"
    )
