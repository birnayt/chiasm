"""Regression tests for Pass-0 contig-order determinism.

Verifies that Pass-0 channel calibration and per-contig VCF records use a
canonical (length desc, name asc) contig order across both the normal
16-window path and the sparse fallback path (wins.size() < 4, > 8 clusters):
equal-length contigs break ties by name independent of header order, and short
ASCII-prefix scaffolds (e.g. EBV/HLA) sort behind longer primary chromosomes.
"""
from __future__ import annotations

from pathlib import Path
import random

import pytest
import chiasm

pysam = pytest.importorskip("pysam")


def _write_fa(path: Path, contigs: list[tuple[str, str]]) -> str:
    with path.open("w", encoding="utf-8") as fh:
        for name, seq in contigs:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i : i + 80] + "\n")
    pysam.faidx(str(path))
    return str(path)


def _mk_read(
    qname: str,
    tid: int,
    pos: int,
    seq: str,
    cigar: list[tuple[int, int]],
    flag: int,
    bq: int = 35,
    mtid: int = -1,
    mpos: int = -1,
    tlen: int = 0,
) -> pysam.AlignedSegment:
    a = pysam.AlignedSegment()
    a.query_name = qname
    a.reference_id = tid
    a.reference_start = pos
    a.query_sequence = seq
    a.flag = flag
    a.mapping_quality = 60
    a.cigartuples = cigar
    a.query_qualities = pysam.qualitystring_to_array(chr(bq + 33) * len(seq))
    if mtid >= 0:
        a.next_reference_id = mtid
        a.next_reference_start = mpos
        a.template_length = tlen
    return a


def _write_bam(path: Path, sq: list[tuple[str, int]], recs: list[pysam.AlignedSegment]) -> str:
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": n, "LN": ln} for n, ln in sq]}
    recs_sorted = sorted(recs, key=lambda r: (r.reference_id, r.reference_start))
    with pysam.AlignmentFile(str(path), "wb", header=hdr) as out:
        for r in recs_sorted:
            out.write(r)
    pysam.index(str(path))
    return str(path)


def _mut_base(b: str, shift: int = 1) -> str:
    alpha = "ACGT"
    return alpha[(alpha.index(b.upper()) + shift) % 4]


def _make_background_paired(seq: str, rng: random.Random, cov: int = 50, rlen: int = 150) -> list[pysam.AlignedSegment]:
    length = len(seq)
    true_snps = [2000 + i * 1000 for i in range(5)]
    true_dels = [8000 + i * 1000 for i in range(5)]
    recs: list[pysam.AlignedSegment] = []
    n_pairs = int(cov * length / (2 * rlen))
    for i in range(n_pairs):
        ins = int(max(300, min(600, rng.gauss(450, 50))))
        p1 = rng.randint(0, length - ins - 20)
        p2 = p1 + ins - rlen
        hap = i % 2
        f1r2 = (i // 2) % 2 == 0
        for p, flg, mp, tl in [
            (p1, (64 if f1r2 else 128) | 3 | 32, p2, ins),
            (p2, (128 if f1r2 else 64) | 3 | 16, p1, -ins),
        ]:
            hit_del = None
            if hap == 1:
                for dp in true_dels:
                    if p + 15 <= dp <= p + rlen - 20:
                        hit_del = dp
                        break
            if hit_del is not None:
                left_l = hit_del - p + 1
                right_l = rlen - left_l
                s = list(seq[p : p + left_l] + seq[hit_del + 3 : hit_del + 3 + right_l])
                cig = [(0, left_l), (2, 2), (0, right_l)]
            else:
                s = list(seq[p : p + rlen])
                cig = [(0, rlen)]
                if hap == 1:
                    for sp in true_snps:
                        if p <= sp < p + rlen:
                            s[sp - p] = _mut_base(seq[sp])
            recs.append(_mk_read(f"bg_{i}", 0, p, "".join(s), cig, flg, 35, 0, mp, tl))
    return recs


def _clone(recs: list[pysam.AlignedSegment], tid: int, prefix: str) -> list[pysam.AlignedSegment]:
    return [
        _mk_read(
            f"{prefix}_{r.query_name}",
            tid,
            r.reference_start,
            r.query_sequence,
            list(r.cigartuples),
            r.flag,
            35,
            tid if r.next_reference_id >= 0 else -1,
            r.next_reference_start,
            r.template_length,
        )
        for r in recs
    ]


def _channel_signature(bam: str, fa: str) -> tuple:
    cm = chiasm.calibrate_channel(bam, fa, "")
    err_grid = tuple(
        cm.indel_err(s, hl, -1, True, b)
        for s in (0, 1)
        for hl in (1, 4, 8, 12)
        for b in (-1, 0, 1)
    )
    return (tuple(sorted(cm.to_dict().items(), key=lambda kv: kv[0])), err_grid)


def _sorted_vcf_records(path: Path) -> list[str]:
    return sorted(ln for ln in path.read_text(encoding="utf-8").splitlines() if ln and not ln.startswith("#"))


def test_pass0_two_contig_order_invariance(tmp_path: Path) -> None:
    rng = random.Random(202607)
    s_a = "".join(rng.choice("ACGT") for _ in range(30_000))
    s_b = "".join(rng.choice("ACGT") for _ in range(30_000))
    r_a = _make_background_paired(s_a, random.Random(1), cov=50)
    r_b = _make_background_paired(s_b, random.Random(2), cov=50)

    fa_ab = _write_fa(tmp_path / "ab.fa", [("chrA", s_a), ("chrB", s_b)])
    fa_ba = _write_fa(tmp_path / "ba.fa", [("chrB", s_b), ("chrA", s_a)])
    bam_ab = _write_bam(
        tmp_path / "ab.bam",
        [("chrA", len(s_a)), ("chrB", len(s_b))],
        _clone(r_a, 0, "A") + _clone(r_b, 1, "B"),
    )
    bam_ba = _write_bam(
        tmp_path / "ba.bam",
        [("chrB", len(s_b)), ("chrA", len(s_a))],
        _clone(r_b, 0, "B") + _clone(r_a, 1, "A"),
    )

    assert _channel_signature(bam_ab, fa_ab) == _channel_signature(bam_ba, fa_ba)

    v_ab = tmp_path / "ab.vcf"
    v_ab_t1 = tmp_path / "ab_t1.vcf"
    v_ba = tmp_path / "ba.vcf"
    chiasm.call_variants(bam_ab, fa_ab, str(v_ab), threads=4)
    chiasm.call_variants(bam_ab, fa_ab, str(v_ab_t1), threads=1)
    chiasm.call_variants(bam_ba, fa_ba, str(v_ba), threads=4)

    assert v_ab.read_bytes() == v_ab_t1.read_bytes()
    rec_ab = _sorted_vcf_records(v_ab)
    rec_ba = _sorted_vcf_records(v_ba)
    assert len(rec_ab) >= 18
    assert rec_ab == rec_ba


def test_pass0_sparse_fallback_contig_order_invariance(tmp_path: Path) -> None:
    """With 12 separated clusters across 2 contigs (> 8-window cap), header order must not shift Pass-0."""
    rng = random.Random(202619)
    length = 600_000
    s_a = "".join(rng.choice("ACGT") for _ in range(length))
    s_b = "".join(rng.choice("ACGT") for _ in range(length))

    # Place 6 sparse 200 bp clusters strictly outside the 16 interior window coordinates (so wins.size() < 4)
    # and give chrA vs chrB different random base-error rates so selecting different 8 windows shifts Pass-0.
    def make_localized_reads(seq: str, seed: int, loci: list[int], err_rate: float) -> list[pysam.AlignedSegment]:
        lr = random.Random(seed)
        recs: list[pysam.AlignedSegment] = []
        rlen = 150
        for idx, base in enumerate(loci):
            for i in range(40):
                st = base + lr.randint(0, 60)
                s = list(seq[st : st + rlen])
                if err_rate > 0.0:
                    for j in range(rlen):
                        if lr.random() < err_rate:
                            s[j] = _mut_base(s[j], lr.randint(1, 3))
                vp = base + 80
                if (i // 2) % 2 == 0 and st <= vp < st + rlen:
                    s[vp - st] = _mut_base(seq[vp], 1)
                recs.append(_mk_read(f"s{seed}_{idx}_{i}", 0, st, "".join(s), [(0, rlen)], 16 if (i % 2) else 0))
        return recs

    # Clusters sit within the first and last 3% of each 600 kb contig (outside 0.05..0.95 interior grid)
    loci = [2_000, 5_000, 8_000, 582_000, 586_000, 590_000]
    r_a = make_localized_reads(s_a, seed=11, loci=loci, err_rate=0.0)
    r_b = make_localized_reads(s_b, seed=22, loci=loci, err_rate=0.015)

    fa_ab = _write_fa(tmp_path / "sab.fa", [("chrA", s_a), ("chrB", s_b)])
    fa_ba = _write_fa(tmp_path / "sba.fa", [("chrB", s_b), ("chrA", s_a)])
    bam_ab = _write_bam(
        tmp_path / "sab.bam",
        [("chrA", length), ("chrB", length)],
        _clone(r_a, 0, "A") + _clone(r_b, 1, "B"),
    )
    bam_ba = _write_bam(
        tmp_path / "sba.bam",
        [("chrB", length), ("chrA", length)],
        _clone(r_b, 0, "B") + _clone(r_a, 1, "A"),
    )

    assert _channel_signature(bam_ab, fa_ab) == _channel_signature(bam_ba, fa_ba)

    v_ab = tmp_path / "sab.vcf"
    v_ba = tmp_path / "sba.vcf"
    chiasm.call_variants(bam_ab, fa_ab, str(v_ab), threads=2)
    chiasm.call_variants(bam_ba, fa_ba, str(v_ba), threads=2)
    rec_ab = _sorted_vcf_records(v_ab)
    rec_ba = _sorted_vcf_records(v_ba)
    assert len(rec_ab) > 0
    assert rec_ab == rec_ba


def _make_localized_reads(
    seq: str, seed: int, loci: list[int], err_rate: float, n_per_locus: int = 40
) -> list[pysam.AlignedSegment]:
    lr = random.Random(seed)
    recs: list[pysam.AlignedSegment] = []
    rlen = 150
    for idx, base in enumerate(loci):
        for i in range(n_per_locus):
            st = base + lr.randint(0, 60)
            s = list(seq[st : st + rlen])
            if err_rate > 0.0:
                for j in range(rlen):
                    if lr.random() < err_rate:
                        s[j] = _mut_base(s[j], lr.randint(1, 3))
            recs.append(_mk_read(f"l{seed}_{idx}_{i}", 0, st, "".join(s), [(0, rlen)], 16 if (i % 2) else 0))
    return recs


def test_pass0_prioritizes_longer_contigs_over_ascii_prefix_scaffolds(tmp_path: Path) -> None:
    """With 17 long clean contigs + 1 short noisy scaffold (n_cov = 18), (length desc, name asc) excludes the scaffold."""
    rng = random.Random(202631)
    long_len = 30_000
    short_len = 25_000
    rlen = 150
    step = 15

    def tile_clean(seq: str) -> list[pysam.AlignedSegment]:
        return [
            _mk_read(f"t_{p}", 0, p, seq[p : p + rlen], [(0, rlen)], 16 if ((p // step) % 2) else 0)
            for p in range(0, len(seq) - rlen, step)
        ]

    def tile_noisy(seq: str, seed: int, err_rate: float) -> list[pysam.AlignedSegment]:
        lr = random.Random(seed)
        recs: list[pysam.AlignedSegment] = []
        for p in range(0, len(seq) - rlen, step):
            s = list(seq[p : p + rlen])
            for j in range(rlen):
                if lr.random() < err_rate:
                    s[j] = _mut_base(s[j], lr.randint(1, 3))
            recs.append(_mk_read(f"n_{p}", 0, p, "".join(s), [(0, rlen)], 16 if ((p // step) % 2) else 0))
        return recs

    prim_entries: list[tuple[str, str, list[pysam.AlignedSegment]]] = []
    for i in range(1, 18):
        seq = "".join(rng.choice("ACGT") for _ in range(long_len))
        prim_entries.append((f"chr{i:02d}", seq, tile_clean(seq)))

    scaf_seq = "".join(rng.choice("ACGT") for _ in range(short_len))
    scaf_reads = tile_noisy(scaf_seq, seed=99, err_rate=0.04)

    def build_pair(tag: str, entries: list[tuple[str, str, list[pysam.AlignedSegment]]]) -> tuple[str, str]:
        fa = _write_fa(tmp_path / f"{tag}.fa", [(n, s) for n, s, _ in entries])
        sq = [(n, len(s)) for n, s, _ in entries]
        recs: list[pysam.AlignedSegment] = []
        for tid, (n, _, rs) in enumerate(entries):
            recs.extend(_clone(rs, tid, n))
        bam = _write_bam(tmp_path / f"{tag}.bam", sq, recs)
        return bam, fa

    # With n_cov = 18, (k * 18) / 16 for k = 0..15 visits indices [0..7, 9..16] and skips index 17.
    # Pure ASCII name order places EBV_0 ('E'=69) at index 0 (selected) and zz_0 ('z'=122) at index 17 (excluded).
    # Canonical (length desc, name asc) order places both EBV_0 and zz_0 at index 17 (excluded).
    ebv_entry = ("EBV_0", scaf_seq, scaf_reads)
    zz_entry = ("zz_0", scaf_seq, scaf_reads)
    bam_ebv_first, fa_ebv_first = build_pair("ebv_first", [ebv_entry] + prim_entries)
    bam_ebv_last, fa_ebv_last = build_pair("ebv_last", prim_entries + [ebv_entry])
    bam_zz_last, fa_zz_last = build_pair("zz_last", prim_entries + [zz_entry])

    sig_ebv_first = _channel_signature(bam_ebv_first, fa_ebv_first)
    sig_ebv_last = _channel_signature(bam_ebv_last, fa_ebv_last)
    sig_zz_last = _channel_signature(bam_zz_last, fa_zz_last)

    assert sig_ebv_first == sig_ebv_last
    assert sig_ebv_first == sig_zz_last


def test_pass0_sparse_fallback_prioritizes_longer_contigs_over_ascii_prefix_scaffolds(tmp_path: Path) -> None:
    """In the sparse fallback (8-window cap), two long contigs fill all 8 windows ahead of a short ASCII-prefix scaffold."""
    rng = random.Random(202637)
    long_len = 600_000
    short_len = 120_000
    s1 = "".join(rng.choice("ACGT") for _ in range(long_len))
    s2 = "".join(rng.choice("ACGT") for _ in range(long_len))
    s_scaf = "".join(rng.choice("ACGT") for _ in range(short_len))

    # All clusters sit strictly outside the 16 interior grid windows so wins.size() == 0 < 4 triggers the sparse fallback.
    # For n_cov = 3, interior centers are 0.2375/0.4125/0.5875/0.7625 of contig length (+/- 12.5 kb).
    long_loci = [2_000, 30_000, 540_000, 580_000]
    short_loci = [1_000, 110_000]
    r1 = _make_localized_reads(s1, seed=101, loci=long_loci, err_rate=0.0)
    r2 = _make_localized_reads(s2, seed=102, loci=long_loci, err_rate=0.0)
    r_scaf = _make_localized_reads(s_scaf, seed=103, loci=short_loci, err_rate=0.04)

    def build_pair(tag: str, entries: list[tuple[str, str, list[pysam.AlignedSegment]]]) -> tuple[str, str]:
        fa = _write_fa(tmp_path / f"{tag}.fa", [(n, s) for n, s, _ in entries])
        sq = [(n, len(s)) for n, s, _ in entries]
        recs: list[pysam.AlignedSegment] = []
        for tid, (n, _, rs) in enumerate(entries):
            recs.extend(_clone(rs, tid, n))
        bam = _write_bam(tmp_path / f"{tag}.bam", sq, recs)
        return bam, fa

    chr1_entry = ("chr01", s1, r1)
    chr2_entry = ("chr02", s2, r2)
    # Pure ASCII name order places EBV_0 ('E'=69) ahead of chr01/chr02 ('c'=99) and zz_0 ('z'=122) behind them.
    # Canonical (length desc, name asc) order places both short scaffolds behind chr01 and chr02.
    ebv_entry = ("EBV_0", s_scaf, r_scaf)
    zz_entry = ("zz_0", s_scaf, r_scaf)

    bam_ebv_first, fa_ebv_first = build_pair("sp_ebv_first", [ebv_entry, chr1_entry, chr2_entry])
    bam_ebv_last, fa_ebv_last = build_pair("sp_ebv_last", [chr1_entry, chr2_entry, ebv_entry])
    bam_zz_last, fa_zz_last = build_pair("sp_zz_last", [chr1_entry, chr2_entry, zz_entry])

    sig_ebv_first = _channel_signature(bam_ebv_first, fa_ebv_first)
    sig_ebv_last = _channel_signature(bam_ebv_last, fa_ebv_last)
    sig_zz_last = _channel_signature(bam_zz_last, fa_zz_last)

    assert sig_ebv_first == sig_ebv_last
    assert sig_ebv_first == sig_zz_last
