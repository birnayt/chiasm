"""Regression tests and sensitivity guards for smooth homopolymer RL shrinkage.

In v1.6.0 (6d2ff6c), Pass-0 copied cm.p_rl[s][hb - 1] and k_em_prev[s] verbatim
into any homopolymer bucket with fewer than 6 sites, and initialized dense/sparse
buckets from modal-0 reads whenever em_w0 >= 20 and em_w1 >= 20. On sparse BAMs,
long homopolymers inherited p ~ 1e-6 and kappa = 5000 from clean short runs,
causing 12% slippage nulls to emit PASS false positives, while buckets with 5 vs 6
sites exhibited a discrete jump and single modal-0 true hets at 60x could
self-poison their own error rate.

Tests 1 (at 40x and 60x), 5, 7, and 8 fail on unmodified v1.6.0 (6d2ff6c);
tests 4 (at L=3, 4, 5), 5, 7, and 8 fail on rev 1 (91ab9cf, fixed DEFAULT_P_RL
floor with hb < 2 switch). Tests 2, 3, and 6 are sensitivity, inheritance, and
modal-0 self-absorption guards.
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


def _periodic_acgt(n: int) -> str:
    motif = "ACGT"
    return (motif * ((n + 3) // 4))[:n]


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
    pass_pos = _pass_positions(vcf_t4)
    assert any(abs(pos - het_p1) <= 20 for pos in pass_pos), f"cov={cov}x missed PASS true het near {het_p1}: {pass_pos}"


@pytest.mark.parametrize("cov", [25, 30, 60])
def test_single_clean_sparse_l12_het_still_called(tmp_path: Path, cov: int) -> None:
    """Sensitivity guard: clean single L=12 het stays PASS at 25x to 60x."""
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
    pass_recs = []
    with pysam.VariantFile(str(vcf)) as vf:
        for r in vf:
            if "PASS" in r.filter.keys() and abs(r.pos - 5001) <= 20:
                pass_recs.append(r)
    assert pass_recs, f"cov={cov}x missed PASS clean L=12 het"
    min_qual = {25: 12.0, 30: 25.0, 60: 80.0}[cov]
    assert pass_recs[0].qual >= min_qual, f"cov={cov}x QUAL eroded to {pass_recs[0].qual} < {min_qual}"


def test_sparse_longer_bucket_preserves_higher_slippage_from_prev_bucket(tmp_path: Path) -> None:
    """Inheritance guard: noisy L=9 propagates into both 1-site (15% slip) and empty L=10 buckets."""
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
    e11_empty = cm.indel_err(0, 11, -1, True, 0)
    assert e9 >= 0.08, f"Expected noisy L=9 rate, got {e9}"
    assert e10 >= 0.90 * e9, f"Sparse 1-site L=10 shrank noisy L=9 rate: e9={e9}, e10={e10}"
    # Empty L=11 partially relaxes toward DEFAULT_P_RL (0.008) as tau decays from 1-site L=10.
    assert e11_empty >= 0.80 * e9, f"Empty L=11 shrank too far from noisy L=9: e9={e9}, e11={e11_empty}"


@pytest.mark.parametrize("hlen", [3, 4, 5])
def test_sparse_short_homopolymer_true_het_sensitivity(tmp_path: Path, hlen: int) -> None:
    """Short sparse buckets (L=3..5) stay below the 0.008 seed default (rev-1 floor) and call 25x het PASS."""
    # Periodic ACGT background keeps L=2..hlen-1 empty and L=hlen at exactly 1 site.
    seq = _periodic_acgt(5000) + "G" + "A" * hlen + "C" + _periodic_acgt(5000)
    hp_p = 5000
    fa = _write_fa(tmp_path / f"short_hp_{hlen}.fa", "chr1", seq)
    recs: list[pysam.AlignedSegment] = []
    rng = random.Random(202610 + hlen)
    for i in range(25 * len(seq) // 150):
        st = rng.randint(0, len(seq) - 155)
        rev = i % 2 == 1
        s = seq[st : st + 150]
        cig = [(0, 150)]
        if st + 10 < hp_p and st + 150 > hp_p + hlen + 10 and ((i // 2) % 2 == 0):
            cut = hp_p - st + 1
            s = seq[st : hp_p + 1] + seq[hp_p + 2 : st + 151]
            cig = [(0, cut), (2, 1), (0, 150 - cut)]
        recs.append(_mk_read(f"s_{i}", st, s, cig, 16 if rev else 0))
    recs = _add_gate_opening_multiallelic_indel(recs, seq)
    bam = _write_bam(tmp_path / f"short_hp_{hlen}.bam", "chr1", len(seq), recs)

    cm = chiasm.calibrate_channel(bam, fa, "")
    e_f = cm.indel_err(0, hlen, -1, True, 0)
    e_r = cm.indel_err(1, hlen, -1, True, 0)
    # Rev 1 (91ab9cf) floored every sparse hb >= 2 at DEFAULT_P_RL[2] = 0.008.
    assert e_f < 0.0079 and e_r < 0.0079, f"Sparse short L={hlen} hit flat floor: f={e_f}, r={e_r}"

    vcf = tmp_path / f"short_hp_{hlen}.vcf"
    chiasm.call_variants(bam, fa, str(vcf), threads=2)
    pass_pos = _pass_positions(vcf)
    assert any(abs(pos - (hp_p + 1)) <= 10 for pos in pass_pos), (
        f"Sparse L={hlen} missed PASS true het near {hp_p + 1}: {pass_pos}"
    )


def test_continuous_shrinkage_across_n5_and_n6_sites(tmp_path: Path) -> None:
    """No discrete jump across N=0..10 (12% slippage per strand at L=10; fails on v1.6.0)."""
    def err_at_n_sites(n_sites: int) -> tuple[float, float]:
        parts = [_periodic_acgt(3000)]
        hp_pos = []
        for _ in range(n_sites):
            hp_pos.append(sum(len(p) for p in parts))
            parts.append("G" + "A" * 10 + "C")
            parts.append(_periodic_acgt(800))
        parts.append(_periodic_acgt(3000))
        seq = "".join(parts)
        fa = _write_fa(tmp_path / f"cont_{n_sites}.fa", "chr1", seq)
        recs: list[pysam.AlignedSegment] = []
        # Deterministic clean background tiling excluding any overlap with planted L=10 sites.
        for i, st in enumerate(range(0, len(seq) - 160, 10)):
            if any(st < p + 22 and st + 150 > p for p in hp_pos):
                continue
            recs.append(_mk_read(f"bg_{i}", st, seq[st : st + 150], [(0, 150)], 16 if (i % 2) else 0))
        # Exact 12% slippage (3/25 per strand) at each planted L=10 site.
        for hi, hp_p in enumerate(hp_pos):
            st = hp_p - 60
            for j in range(50):
                rev = j % 2 == 1
                is_del = j < 6
                if is_del:
                    cut = hp_p - st + 1
                    s = seq[st : hp_p + 1] + seq[hp_p + 2 : st + 151]
                    cig = [(0, cut), (2, 1), (0, 150 - cut)]
                else:
                    s = seq[st : st + 150]
                    cig = [(0, 150)]
                recs.append(_mk_read(f"hp_{hi}_{j}", st, s, cig, 16 if rev else 0))
        bam = _write_bam(tmp_path / f"cont_{n_sites}.bam", "chr1", len(seq), recs)
        cm = chiasm.calibrate_channel(bam, fa, "")
        return cm.indel_err(0, 10, -1, True, 0), cm.indel_err(1, 10, -1, True, 0)

    vals = {n: err_at_n_sites(n) for n in (0, 1, 2, 3, 4, 5, 6, 10)}
    ef = [vals[n][0] for n in (0, 1, 2, 3, 4, 5, 6, 10)]
    er = [vals[n][1] for n in (0, 1, 2, 3, 4, 5, 6, 10)]
    assert ef[0] < ef[1] and all(a <= b + 1e-6 for a, b in zip(ef[1:], ef[2:])), vals
    assert er[0] < er[1] and all(a <= b + 1e-6 for a, b in zip(er[1:], er[2:])), vals
    assert abs(vals[6][0] - vals[5][0]) < 0.002, f"Discontinuity at N=5->6 fwd: {vals[5][0]} -> {vals[6][0]}"
    assert abs(vals[6][1] - vals[5][1]) < 0.002, f"Discontinuity at N=5->6 rev: {vals[5][1]} -> {vals[6][1]}"


def test_sparse_single_modal0_het_not_self_absorbed(tmp_path: Path) -> None:
    """Guard on new wm initializer (passes on v1.6.0): single modal-0 60x het must not self-absorb."""
    seq = _periodic_acgt(5000) + "G" + "A" * 12 + "C" + _periodic_acgt(5000)
    hp_p = 5000
    fa = _write_fa(tmp_path / "modal0_het.fa", "chr1", seq)
    recs: list[pysam.AlignedSegment] = []
    # Clean periodic background excluding the L=12 locus.
    for i, st in enumerate(range(0, len(seq) - 160, 12)):
        if st + 10 < hp_p and st + 150 > hp_p + 24:
            continue
        recs.append(_mk_read(f"bg_{i}", st, seq[st : st + 150], [(0, 150)], 16 if (i % 2) else 0))
    # Plant exactly 12/26 (fwd) and 9/33 (rev) -1A reads at L=12 (modal bin is 0 on both strands, n >= 20).
    st = hp_p - 60
    cut = hp_p - st + 1
    sd = seq[st : hp_p + 1] + seq[hp_p + 2 : st + 151]
    sr = seq[st : st + 150]
    for s_flag, k_alt, n_tot in ((0, 12, 26), (16, 9, 33)):
        for j in range(n_tot):
            is_alt = j < k_alt
            recs.append(
                _mk_read(
                    f"het_{s_flag}_{j}",
                    st,
                    sd if is_alt else sr,
                    [(0, cut), (2, 1), (0, 150 - cut)] if is_alt else [(0, 150)],
                    s_flag,
                )
            )
    recs = _add_gate_opening_multiallelic_indel(recs, seq)
    bam = _write_bam(tmp_path / "modal0_het.bam", "chr1", len(seq), recs)

    cm = chiasm.calibrate_channel(bam, fa, "")
    e12 = cm.indel_err(0, 12, -1, True, 0)
    assert e12 < 0.02, f"Single modal-0 true het self-absorbed into error kernel: e12={e12}"

    vcf = tmp_path / "modal0_het.vcf"
    chiasm.call_variants(bam, fa, str(vcf), threads=2)
    pass_pos = _pass_positions(vcf)
    assert any(abs(pos - (hp_p + 1)) <= 10 for pos in pass_pos), f"Missed modal-0 true het: {pass_pos}"


def test_sparse_hb_lt_2_clean_and_continuous(tmp_path: Path) -> None:
    """No hard regime switch between hb=1 (L=2) and hb=2 (L=3) when both are empty (fails on rev 1)."""
    # Periodic ACGT leaves hb=0 (L=1) dense clean while hb=1 (L=2) and hb=2 (L=3) are both empty.
    seq = _periodic_acgt(10000)
    fa = _write_fa(tmp_path / "sparse_hb1.fa", "chr1", seq)
    recs: list[pysam.AlignedSegment] = []
    for i, st in enumerate(range(0, len(seq) - 160, 10)):
        recs.append(_mk_read(f"r_{i}", st, seq[st : st + 150], [(0, 150)], 16 if (i % 2) else 0))
    bam = _write_bam(tmp_path / "sparse_hb1.bam", "chr1", len(seq), recs)
    cm = chiasm.calibrate_channel(bam, fa, "")
    e2_f, e3_f = cm.indel_err(0, 2, -1, True, 0), cm.indel_err(0, 3, -1, True, 0)
    e2_r, e3_r = cm.indel_err(1, 2, -1, True, 0), cm.indel_err(1, 3, -1, True, 0)
    # Rev 1 (91ab9cf) had `if (hb < 2) return prev;` giving e2 ~ 0.0001 and e3 = 0.008 (gap 0.0079).
    assert abs(e3_f - e2_f) < 0.003 and abs(e3_r - e2_r) < 0.003, (e2_f, e3_f, e2_r, e3_r)
    assert e2_f < e3_f < 0.005 and e2_r < e3_r < 0.005, (e2_f, e3_f, e2_r, e3_r)


def test_clean_dense_prev_bucket_does_not_trap_noisy_next_bucket(tmp_path: Path) -> None:
    """Guard on K_PRIOR_BASE cap: dense clean L=1..5 immediately before 5-site noisy L=6 learns slippage."""
    parts = [_periodic_acgt(3000)]
    for _ in range(25):
        parts.append("G" + "A" * 5 + "C")
        parts.append(_periodic_acgt(400))
    pos6 = []
    for _ in range(5):
        pos6.append(sum(len(p) for p in parts))
        parts.append("G" + "A" * 6 + "C")
        parts.append(_periodic_acgt(400))
    parts.append(_periodic_acgt(3000))
    seq = "".join(parts)
    fa = _write_fa(tmp_path / "trap1b.fa", "chr1", seq)
    recs: list[pysam.AlignedSegment] = []
    for i, st in enumerate(range(0, len(seq) - 160, 10)):
        if any(st + 10 < p and st + 150 > p + 18 for p in pos6):
            continue
        recs.append(_mk_read(f"bg_{i}", st, seq[st : st + 150], [(0, 150)], 16 if (i % 2) else 0))
    for hi, hp_p in enumerate(pos6):
        st = hp_p - 60
        for j in range(50):
            rev = j % 2 == 1
            is_del = j < 6
            if is_del:
                cut = hp_p - st + 1
                s = seq[st : hp_p + 1] + seq[hp_p + 2 : st + 151]
                cig = [(0, cut), (2, 1), (0, 150 - cut)]
            else:
                s = seq[st : st + 150]
                cig = [(0, 150)]
            recs.append(_mk_read(f"h6_{hi}_{j}", st, s, cig, 16 if rev else 0))
    bam = _write_bam(tmp_path / "trap1b.bam", "chr1", len(seq), recs)
    cm = chiasm.calibrate_channel(bam, fa, "")
    e6_f = cm.indel_err(0, 6, -1, True, 0)
    e6_r = cm.indel_err(1, 6, -1, True, 0)
    assert e6_f >= 0.08 and e6_r >= 0.08, f"Noisy L=6 trapped after clean L=1..5: f={e6_f}, r={e6_r}"
