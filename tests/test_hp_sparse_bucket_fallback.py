"""Regression test and sensitivity guards for sparse homopolymer RL buckets.

When a homopolymer bucket (L >= 3) has fewer than 6 calibration sites, v1.6.0
copied the short-run kernel (p ~ 1e-6, kappa = 5000) directly from clean L=1..2
sequence, causing 12%-slippage homopolymers at L=10, 16, and 20 to emit PASS
false calls.

Test 1 is the regression test (fails on unmodified v1.6.0).
Tests 2 and 3 are sensitivity and non-shrinking guards (also pass on v1.6.0).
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
    bq: int = 35,
) -> pysam.AlignedSegment:
    a = pysam.AlignedSegment()
    a.query_name = qname
    a.reference_id = 0
    a.reference_start = pos
    a.query_sequence = seq
    a.flag = flag
    a.mapping_quality = 60
    a.cigartuples = cigar
    a.query_qualities = pysam.qualitystring_to_array(chr(bq + 33) * len(seq))
    return a


def _write_bam(path: Path, name: str, clen: int, recs: list[pysam.AlignedSegment]) -> str:
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": name, "LN": clen}]}
    with pysam.AlignmentFile(str(path), "wb", header=hdr) as out:
        for r in sorted(recs, key=lambda x: x.reference_start):
            out.write(r)
    pysam.index(str(path))
    return str(path)


def _add_gate_opening_multiallelic_indel(
    recs: list[pysam.AlignedSegment], seq: str, ma_ind: int = 4000
) -> list[pysam.AlignedSegment]:
    """Plant a high-confidence 1/2 indel so the global Indel E-gate (E_bar >= 1/alpha_0 = 1000) opens."""
    kept = [r for r in recs if not (r.reference_start <= ma_ind < r.reference_start + 150)]
    for i in range(50):
        rev = i % 2 == 1
        st = ma_ind - 75
        if i < 25:
            si = seq[st : ma_ind + 1] + "GT" + seq[ma_ind + 1 : ma_ind + 73]
            kept.append(_mk_read(f"maind_{i}", st, si, [(0, 76), (1, 2), (0, 72)], 16 if rev else 0))
        else:
            sd = seq[st : ma_ind + 1] + seq[ma_ind + 4 : ma_ind + 78]
            kept.append(_mk_read(f"maind_{i}", st, sd, [(0, 76), (2, 3), (0, 74)], 16 if rev else 0))
    return kept


def _call_positions(vcf_path: Path) -> list[int]:
    with pysam.VariantFile(str(vcf_path)) as vf:
        return [r.pos for r in vf]


def _pass_positions(vcf_path: Path) -> list[int]:
    with pysam.VariantFile(str(vcf_path)) as vf:
        return [r.pos for r in vf if "PASS" in r.filter.keys()]


@pytest.mark.parametrize("cov", [25, 40, 60])
def test_sparse_long_homopolymer_slippage_nulls_rejected(tmp_path: Path, cov: int) -> None:
    """Regression test (fails on v1.6.0 at 40x and 60x): reject 12% slippage nulls, keep true L=12 het."""
    rng = random.Random(202606)
    parts = ["".join(rng.choice("ACGT") for _ in range(5000))]
    hp_positions = []
    for hlen in (10, 12, 16, 20):
        hp_positions.append(sum(len(p) for p in parts))
        parts.append("G" + "A" * hlen + "C")
        parts.append("".join(rng.choice("ACGT") for _ in range(2000)))
    seq = "".join(parts)
    fa = _write_fa(tmp_path / f"hp_null_{cov}.fa", "chr1", seq)
    recs: list[pysam.AlignedSegment] = []
    rlen = 150
    for i in range(cov * len(seq) // rlen):
        st = rng.randint(0, len(seq) - rlen - 5)
        rev = i % 2 == 1
        s = seq[st : st + rlen]
        cig = [(0, rlen)]
        for hi, hp_p in enumerate(hp_positions):
            hlen = (10, 12, 16, 20)[hi]
            if st + 10 < hp_p and st + rlen > hp_p + hlen + 10:
                if hi == 1 and ((i // 2) % 2 == 0):
                    cut = hp_p - st + 1
                    s = seq[st : hp_p + 1] + seq[hp_p + 2 : st + rlen + 1]
                    cig = [(0, cut), (2, 1), (0, rlen - cut)]
                elif rng.random() < 0.12:
                    cut = hp_p - st + 1
                    s = seq[st : hp_p + 1] + seq[hp_p + 2 : st + rlen + 1]
                    cig = [(0, cut), (2, 1), (0, rlen - cut)]
                break
        recs.append(_mk_read(f"bg_{i}", st, s, cig, 16 if rev else 0))
    recs = _add_gate_opening_multiallelic_indel(recs, seq)
    bam = _write_bam(tmp_path / f"hp_null_{cov}.bam", "chr1", len(seq), recs)

    vcf_t4 = tmp_path / f"hp_null_{cov}_t4.vcf"
    vcf_t1 = tmp_path / f"hp_null_{cov}_t1.vcf"
    chiasm.call_variants(bam, fa, str(vcf_t4), threads=4)
    chiasm.call_variants(bam, fa, str(vcf_t1), threads=1)
    assert vcf_t4.read_bytes() == vcf_t1.read_bytes()
    assert not Path(str(vcf_t4) + ".chiasm_spool.tmp").exists()

    positions = _call_positions(vcf_t4)
    for null_idx in (0, 2, 3):
        p1 = hp_positions[null_idx] + 1
        assert not any(abs(pos - p1) <= 20 for pos in positions), f"cov={cov}x FP near {p1}: {positions}"
    het_p1 = hp_positions[1] + 1
    assert any(abs(pos - het_p1) <= 20 for pos in positions), f"cov={cov}x missed true het near {het_p1}: {positions}"


@pytest.mark.parametrize("cov", [25, 30, 60])
def test_single_clean_sparse_l12_het_still_called(tmp_path: Path, cov: int) -> None:
    """Sensitivity guard (also passes on v1.6.0): clean single L=12 het stays called at 25x-60x."""
    rng = random.Random(202607)
    seq = "".join(rng.choice("ACGT") for _ in range(5000)) + "G" + "A" * 12 + "C" + "".join(
        rng.choice("ACGT") for _ in range(5000)
    )
    fa = _write_fa(tmp_path / f"one_het_{cov}.fa", "chr1", seq)
    recs: list[pysam.AlignedSegment] = []
    for i in range(cov * len(seq) // 150):
        st = rng.randint(0, len(seq) - 155)
        rev = i % 2 == 1
        s = seq[st : st + 150]
        cig = [(0, 150)]
        if st + 10 < 5000 and st + 150 > 5022 and ((i // 2) % 2 == 0):
            cut = 5000 - st + 1
            s = seq[st : 5001] + seq[5002 : st + 151]
            cig = [(0, cut), (2, 1), (0, 150 - cut)]
        recs.append(_mk_read(f"h_{i}", st, s, cig, 16 if rev else 0))
    # Add a non-HP het indel to open the global Indel E-gate (E_bar >= 1/alpha_0 = 1000).
    for i in range(40):
        rev = i % 2 == 1
        st = 2000 - 75
        if i < 20:
            si = seq[st : 2001] + "GT" + seq[2001:2073]
            recs.append(_mk_read(f"g_{i}", st, si, [(0, 76), (1, 2), (0, 72)], 16 if rev else 0))
        else:
            recs.append(_mk_read(f"g_{i}", st, seq[st : st + 150], [(0, 150)], 16 if rev else 0))
    bam = _write_bam(tmp_path / f"one_het_{cov}.bam", "chr1", len(seq), recs)
    vcf = tmp_path / f"one_het_{cov}.vcf"
    chiasm.call_variants(bam, fa, str(vcf), threads=2)
    positions = _pass_positions(vcf)
    assert any(abs(pos - 5001) <= 20 for pos in positions), f"cov={cov}x missed PASS clean L=12 het: {positions}"


def test_sparse_longer_bucket_preserves_higher_slippage_from_prev_bucket(tmp_path: Path) -> None:
    """Non-shrinking guard (also passes on v1.6.0): sparse L=10 keeps noisy L=9 slippage rate."""
    rng = random.Random(202608)
    parts = ["".join(rng.choice("ACGT") for _ in range(3000))]
    pos9 = []
    for _ in range(10):
        pos9.append(sum(len(p) for p in parts))
        parts.append("G" + "A" * 9 + "C")
        parts.append("".join(rng.choice("ACGT") for _ in range(1000)))
    pos10 = sum(len(p) for p in parts)
    parts.append("G" + "A" * 10 + "C")
    parts.append("".join(rng.choice("ACGT") for _ in range(3000)))
    seq = "".join(parts)
    fa = _write_fa(tmp_path / "noisy.fa", "chr1", seq)
    recs: list[pysam.AlignedSegment] = []
    for i in range(60 * len(seq) // 150):
        st = rng.randint(0, len(seq) - 155)
        rev = i % 2 == 1
        s = seq[st : st + 150]
        cig = [(0, 150)]
        for hp_p, hl in [(p, 9) for p in pos9] + [(pos10, 10)]:
            if st + 10 < hp_p and st + 150 > hp_p + hl + 10 and rng.random() < 0.15:
                cut = hp_p - st + 1
                s = seq[st : hp_p + 1] + seq[hp_p + 2 : st + 151]
                cig = [(0, cut), (2, 1), (0, 150 - cut)]
                break
        recs.append(_mk_read(f"n_{i}", st, s, cig, 16 if rev else 0))
    bam = _write_bam(tmp_path / "noisy.bam", "chr1", len(seq), recs)
    cm = chiasm.calibrate_channel(bam, fa, "")
    e9 = cm.indel_err(0, 9, -1, True, 0)
    e10 = cm.indel_err(0, 10, -1, True, 0)
    assert e9 >= 0.08, f"Expected noisy L=9 rate, got {e9}"
    assert e10 >= 0.90 * e9, f"Sparse L=10 shrank noisy L=9 rate: e9={e9}, e10={e10}"
