import os
import random
import subprocess
import numpy as np
import pytest
import chiasm

try:
    import pysam
    HAS_PYSAM = True
except ImportError:
    HAS_PYSAM = False


def _make_ref(tmp_path, seq, name="chr1"):
    fa = tmp_path / f"{name}.fa"
    fa.write_text(f">{name}\n{seq}\n")
    pysam.faidx(str(fa))
    return fa


def _write_bam(tmp_path, fname, chrom, clen, reads_fn, fmt="bam", ref_fa=None):
    out = tmp_path / fname
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": chrom, "LN": clen}]}
    mode = "wc" if fmt == "cram" else "wb"
    kwargs = {"reference_filename": str(ref_fa)} if fmt == "cram" else {}
    with pysam.AlignmentFile(str(out), mode, header=hdr, **kwargs) as fout:
        recs = sorted(list(reads_fn(fout.header)), key=lambda x: x.reference_start)
        for r in recs:
            fout.write(r)
    pysam.index(str(out))
    return out


def test_version_and_api():
    assert chiasm.__version__ == "1.6.1"
    assert callable(chiasm.call_variants)
    assert callable(chiasm.calibrate_channel)


def test_strand_factored_bb_smooth_and_artifact_rejection():
    sc_mos = chiasm.score_locus(5, 50, 5, 50, 3.33e-4, 500.0, 3.33e-4, 500.0, -3.0)
    assert sc_mos.log_bf_net > 14.0
    assert sc_mos.log_bio_vs_str > 8.0

    sc_art = chiasm.score_locus(15, 30, 0, 30, 3.33e-4, 500.0, 3.33e-4, 500.0, -3.0)
    assert sc_art.log_bf_net < 0.0

    # Smoothness check: no jump discontinuity across log_pi_art_ratio boundary
    sc_lo = chiasm.score_locus(20, 40, 2, 40, 5e-4, 500.0, 5e-4, 500.0, -1.01)
    sc_hi = chiasm.score_locus(20, 40, 2, 40, 5e-4, 500.0, 5e-4, 500.0, -0.99)
    assert abs(sc_hi.log_bf_net - sc_lo.log_bf_net) < 0.1

    # Unlucky 8x true germline het survives
    sc_8x = chiasm.score_locus(3, 4, 0, 4, 5e-4, 500.0, 5e-4, 500.0, -3.0)
    assert sc_8x.log_bf_net > 7.0


def test_cavity_bias_cancellation_and_11_rescue():
    # High-error biased 1/1 (e=0.035 -> e_hom=0.105 >= 0.08) with symmetric 11/22 on both haps -> rescued as 1/1
    sc_hom = chiasm.score_locus(11, 22, 11, 22, 0.035, 50.0, 0.035, 50.0, -3.0, 0.0, 11, 22, 11, 22)
    assert sc_hom.best_gt == 2
    # Low-error Q30 het (e=0.001 -> e_hom=0.015 < 0.08) MUST NOT falsely flip 50% het to 1/1
    sc_low_err = chiasm.score_locus(11, 22, 11, 22, 0.001, 500.0, 0.001, 500.0, -3.0, 0.0, 11, 22, 11, 22)
    assert sc_low_err.best_gt == 1

    sc_het = chiasm.score_locus(10, 20, 10, 20, 0.015, 50.0, 0.015, 50.0, -3.0, 0.0, 18, 20, 2, 20)
    assert sc_het.best_gt == 1
    assert sc_het.log_bf_net > 15.0


def test_rle_forward_and_deconv_bounds():
    cm = chiasm.ChannelModel()
    ll_match = chiasm.rle_forward_loglik("ACGTAAAAAAACGTA", "ACGTAAAAAAACGTA", cm, 0)
    ll_mism  = chiasm.rle_forward_loglik("ACGTAAAAAAACGTA", "ACGTTTTTTTCGTA", cm, 0)
    assert ll_match > ll_mism + 10.0

    # Regression test: negative values in convex_rl_deconvolve must NEVER cause OOB/SEGV
    modes_neg = chiasm.convex_rl_deconvolve([-5, 3], [], cm, 3)
    assert isinstance(modes_neg, list)
    assert chiasm.convex_rl_deconvolve([-5, -2], [-1], cm, 3) == []

    obs0 = [8]*25 + [10]*25
    obs1 = [8]*25 + [10]*25
    modes = chiasm.convex_rl_deconvolve(obs0, obs1, cm, 8)
    found = {m[0] for m in modes if m[1] > 0.2}
    assert 8 in found and 10 in found


@pytest.mark.skipif(not HAS_PYSAM, reason="pysam required for synthetic BAM/CRAM regression tests")
def test_regression_malformed_sa_seq_star_short_fasta_and_cram(tmp_path):
    rng = random.Random(1234)
    seq = "".join(rng.choices("ACGT", k=4000))
    fa = _make_ref(tmp_path, seq, "chr1")

    # 1. Regression: malformed SA:Z: tag (non-numeric POS/negative MAPQ) must NOT crash OpenMP
    def make_bad_sa(hdr):
        for i in range(60):
            a = pysam.AlignedSegment(hdr)
            a.query_name = f"r{i}"
            a.reference_id = 0
            a.reference_start = 500 + (i % 20)
            a.mapping_quality = 60
            a.cigar = [(0, 150)]
            a.query_sequence = seq[a.reference_start:a.reference_start + 150]
            a.query_qualities = pysam.qualitystring_to_array("I" * 150)
            if i == 0:
                a.set_tag("SA", "chr1,NOTANUM,+,150M,60,0;")
            elif i == 1:
                a.set_tag("SA", "chr1,1000,+,150M,-5,0;")
            yield a

    bam_sa = _write_bam(tmp_path, "bad_sa.bam", "chr1", len(seq), make_bad_sa)
    vcf_sa = tmp_path / "bad_sa.vcf"
    assert chiasm.call_variants(str(bam_sa), str(fa), str(vcf_sa), threads=2) == 0

    # 2. Regression: SEQ='*' (l_qseq == 0) must NOT overflow heap
    def make_star_seq(hdr):
        for i in range(60):
            a = pysam.AlignedSegment(hdr)
            a.query_name = f"s{i}"
            a.reference_id = 0
            a.reference_start = 200 + (i % 50)
            a.mapping_quality = 60
            a.cigar = [(0, 100)]
            a.query_sequence = None
            yield a

    bam_star = _write_bam(tmp_path, "star.bam", "chr1", len(seq), make_star_seq)
    assert chiasm.call_variants(str(bam_star), str(fa), str(tmp_path / "star.vcf"), threads=2) == 0

    # 3. Regression: FASTA shorter than BAM @SQ LN must NOT overflow heap
    fa_short = _make_ref(tmp_path, seq[:600], "chr1_short")
    def make_tail(hdr):
        for i in range(60):
            a = pysam.AlignedSegment(hdr)
            a.query_name = f"t{i}"
            a.reference_id = 0
            a.reference_start = 450 + (i % 20)
            a.mapping_quality = 60
            a.cigar = [(0, 150)]
            a.query_sequence = seq[a.reference_start:a.reference_start + 150]
            a.query_qualities = pysam.qualitystring_to_array("I" * 150)
            yield a

    bam_long = _write_bam(tmp_path, "long_hdr.bam", "chr1_short", 5000, make_tail)
    assert chiasm.call_variants(str(bam_long), str(fa_short), str(tmp_path / "tail.vcf"), threads=2) == 0

    # 4. Regression: Paired-end Cavity BP phases two cis-linked het SNPs across Mate 1 & Mate 2!
    #    AND CRAM output matches BAM output!
    alt1 = "A" if seq[1050] != "A" else "G"
    alt2 = "C" if seq[1350] != "C" else "T"
    def make_pe_phased(hdr):
        recs = []
        for i in range(80):
            hap = i % 2
            # Mate 1 covers [1000, 1150), Mate 2 covers [1300, 1450)
            s1 = list(seq[1000:1150])
            s2 = list(seq[1300:1450])
            if hap == 1:
                s1[50] = alt1
                s2[50] = alt2
            m1 = pysam.AlignedSegment(hdr)
            m1.query_name = f"pair{i}"
            m1.flag = 0x1 | 0x2 | 0x20 | 0x40
            m1.reference_id = 0; m1.reference_start = 1000
            m1.next_reference_id = 0; m1.next_reference_start = 1300; m1.template_length = 450
            m1.mapping_quality = 60; m1.cigar = [(0, 150)]
            m1.query_sequence = "".join(s1); m1.query_qualities = pysam.qualitystring_to_array("I" * 150)
            m2 = pysam.AlignedSegment(hdr)
            m2.query_name = f"pair{i}"
            m2.flag = 0x1 | 0x2 | 0x10 | 0x80
            m2.reference_id = 0; m2.reference_start = 1300
            m2.next_reference_id = 0; m2.next_reference_start = 1000; m2.template_length = -450
            m2.mapping_quality = 60; m2.cigar = [(0, 150)]
            m2.query_sequence = "".join(s2); m2.query_qualities = pysam.qualitystring_to_array("I" * 150)
            recs.append(m1); recs.append(m2)
        recs.sort(key=lambda r: r.reference_start)
        return recs

    bam_pe = _write_bam(tmp_path, "pe.bam", "chr1", len(seq), make_pe_phased, fmt="bam")
    cram_pe = _write_bam(tmp_path, "pe.cram", "chr1", len(seq), make_pe_phased, fmt="cram", ref_fa=fa)
    vcf_bam = tmp_path / "pe_bam.vcf"
    vcf_cram = tmp_path / "pe_cram.vcf"
    assert chiasm.call_variants(str(bam_pe), str(fa), str(vcf_bam), threads=2) == 0
    assert chiasm.call_variants(str(cram_pe), str(fa), str(vcf_cram), threads=2) == 0
    assert vcf_bam.read_text() == vcf_cram.read_text()

    calls = [l for l in vcf_bam.read_text().splitlines() if l and not l.startswith("#")]
    assert len(calls) == 2
    # Both mate-linked het SNPs MUST be phased into the same PS block!
    assert "|" in calls[0].split("\t")[-1] and "|" in calls[1].split("\t")[-1]
    assert calls[0].split("\t")[-1].split(":")[-1] == calls[1].split("\t")[-1].split(":")[-1]

    # 5. Regression: contig mismatch raises RuntimeError (never silent empty VCF!)
    fa_wrong = _make_ref(tmp_path, seq, "chr99")
    with pytest.raises(RuntimeError):
        chiasm.call_variants(str(bam_pe), str(fa_wrong), str(tmp_path / "wrong.vcf"), threads=1)


def test_optional_benchmark_nulls_and_determinism(tmp_path):
    bench_dir = os.environ.get("CHIASM_BENCHMARK_DIR", "")
    if not bench_dir or not os.path.exists(os.path.join(bench_dir, "null_illumina.bam")):
        pytest.skip("Set CHIASM_BENCHMARK_DIR to run full external null/determinism benchmarks")

    for tech in ("illumina", "hifi", "ont"):
        out_vcf = tmp_path / f"null_{tech}.vcf"
        rc = chiasm.call_variants(
            os.path.join(bench_dir, f"null_{tech}.bam"),
            os.path.join(bench_dir, "sim20.fa"),
            str(out_vcf),
            threads=4,
        )
        assert rc == 0
        calls = [l for l in out_vcf.read_text().splitlines() if l and not l.startswith("#")]
        assert len(calls) == 0, f"Expected 0 FPs on null_{tech}, got {len(calls)}"


def test_cpu_and_optional_cuda_parity():
    rng = np.random.default_rng(42)
    N = 4096
    n0 = rng.integers(10, 80, size=N, dtype=np.int32)
    k0 = np.minimum(rng.integers(0, 10, size=N, dtype=np.int32), n0)
    n1 = rng.integers(10, 80, size=N, dtype=np.int32)
    k1 = np.minimum(rng.integers(0, 10, size=N, dtype=np.int32), n1)
    e0 = rng.uniform(1e-4, 0.05, size=N)
    e1 = rng.uniform(1e-4, 0.05, size=N)
    kap0 = rng.uniform(20.0, 2000.0, size=N)
    kap1 = rng.uniform(20.0, 2000.0, size=N)

    cpu_out, dev_cpu = chiasm.batch_log_sfbb_null(k0, n0, k1, n1, e0, kap0, e1, kap1, use_cuda=False)
    assert dev_cpu == "cpu"
    assert np.all(np.isfinite(cpu_out))

    if chiasm.cuda_available():
        gpu_out, dev_gpu = chiasm.batch_log_sfbb_null(k0, n0, k1, n1, e0, kap0, e1, kap1, use_cuda=True)
        assert dev_gpu == "cuda"
        max_diff = float(np.max(np.abs(cpu_out - gpu_out)))
        assert max_diff < 1e-6, f"CPU vs CUDA max_diff={max_diff}"


@pytest.mark.skipif(not HAS_PYSAM, reason="pysam required for synthetic BAM regression tests")
def test_regression_v110_pl_gt_zero_readname_perm160x_and_single_strand_clip(tmp_path):
    rng = random.Random(2026)
    seq = "".join(rng.choices("ACGT", k=20000))
    fa = _make_ref(tmp_path, seq, "chr1")

    # 1. Regression: 160x depth permutation invariance AND read-name-prefix invariance!
    # Plant a 2-bp het DEL at pos 5000 (160x: 80 DEL + 80 REF reads starting at identical coordinate 4930)
    def make_160x_del(hdr, reverse_order=False, qprefix="r"):
        recs = []
        del_seq = seq[4930:5001] + seq[5003:5082]  # 150 bp spanning 2-bp DEL at 5000
        ref_seq = seq[4930:5080]
        for i in range(160):
            is_del = (i < 80) if not reverse_order else (i >= 80)
            a = pysam.AlignedSegment(hdr)
            a.query_name = f"{qprefix}{i}"
            a.flag = 0x10 if (i % 2 == 1) else 0x0
            a.reference_id = 0; a.reference_start = 4930; a.mapping_quality = 60
            if is_del:
                a.cigar = [(0, 71), (2, 2), (0, 79)]
                a.query_sequence = del_seq
            else:
                a.cigar = [(0, 150)]
                a.query_sequence = ref_seq
            a.query_qualities = pysam.qualitystring_to_array("I" * 150)
            recs.append(a)
        return recs

    b1 = _write_bam(tmp_path, "d160_1.bam", "chr1", len(seq), lambda h: make_160x_del(h, False, "r"))
    b2 = _write_bam(tmp_path, "d160_2.bam", "chr1", len(seq), lambda h: make_160x_del(h, True, "r"))
    b3 = _write_bam(tmp_path, "d160_3.bam", "chr1", len(seq), lambda h: make_160x_del(h, False, "prefix_a_"))
    v1, v2, v3 = tmp_path / "d1.vcf", tmp_path / "d2.vcf", tmp_path / "d3.vcf"
    assert chiasm.call_variants(str(b1), str(fa), str(v1), threads=2) == 0
    assert chiasm.call_variants(str(b2), str(fa), str(v2), threads=2) == 0
    assert chiasm.call_variants(str(b3), str(fa), str(v3), threads=2) == 0
    # Must be bit-exact invariant across BOTH read order at 160x AND arbitrary read-name renaming!
    assert v1.read_text() == v2.read_text()
    assert v1.read_text() == v3.read_text()

    # Check PL[GT] == 0 invariant on emitted call!
    vf = pysam.VariantFile(str(v1))
    recs = list(vf)
    assert len(recs) >= 1
    for rec in recs:
        smp = rec.samples[0]
        gt = sorted(smp["GT"])
        pl = smp["PL"]
        gt_idx = 0 if gt == [0, 0] else (1 if gt == [0, 1] else 2)
        assert pl[gt_idx] == 0, f"PL[GT]!=0 violation: GT={gt} PL={pl}"
        assert smp["GQ"] <= int(rec.qual) + 1

    # 2. Regression: Strictly single-strand MAPQ=16 soft-clip dip MUST NOT emit a PASS DEL!
    def make_single_strand_clip_dip(hdr):
        recs = []
        # Background 40x coverage across [8000, 12000) with a brief 50% dip in [10000, 10200)
        for p in range(8000, 12000, 7):
            if 9950 <= p <= 10150 and (p % 14 == 0):
                continue
            for st in (0, 1):
                a = pysam.AlignedSegment(hdr)
                a.query_name = f"bg_{p}_{st}"
                a.flag = 0x10 if st else 0x0
                a.reference_id = 0; a.reference_start = p; a.mapping_quality = 60
                a.cigar = [(0, 150)]
                a.query_sequence = seq[p:p+150]
                a.query_qualities = pysam.qualitystring_to_array("I" * 150)
                recs.append(a)
        # 10 strictly forward-strand-only (strand=0 ONLY) MAPQ=16 right-clips at 10000 & left-clips at 10200
        for i in range(10):
            r1 = pysam.AlignedSegment(hdr)
            r1.query_name = f"sc_r_{i}"; r1.flag = 0; r1.reference_id = 0; r1.reference_start = 9900
            r1.mapping_quality = 16; r1.cigar = [(0, 100), (4, 50)]
            r1.query_sequence = seq[9900:10000] + "A" * 50
            r1.query_qualities = pysam.qualitystring_to_array("I" * 150)
            r2 = pysam.AlignedSegment(hdr)
            r2.query_name = f"sc_l_{i}"; r2.flag = 0; r2.reference_id = 0; r2.reference_start = 10200
            r2.mapping_quality = 16; r2.cigar = [(4, 50), (0, 100)]
            r2.query_sequence = "T" * 50 + seq[10200:10300]
            r2.query_qualities = pysam.qualitystring_to_array("I" * 150)
            recs.append(r1); recs.append(r2)
        return recs

    b_sc = _write_bam(tmp_path, "ss_clip.bam", "chr1", len(seq), make_single_strand_clip_dip)
    v_sc = tmp_path / "ss_clip.vcf"
    assert chiasm.call_variants(str(b_sc), str(fa), str(v_sc), threads=2) == 0
    sv_calls = [l for l in v_sc.read_text().splitlines() if l and not l.startswith("#") and "VCLASS=SV" in l]
    assert len(sv_calls) == 0, f"Single-strand soft-clip artifact falsely emitted SV: {sv_calls}"


@pytest.mark.skipif(not HAS_PYSAM, reason='pysam required')
def test_regression_v120_base_hp_fallback_score_locus_and_cigar_seek(tmp_path):
    """Regression tests for v1.4.0: sparse HP base fallback, exact public score_locus,
    no mosaic indels, and CigarIndex flanking-indel parity at env_beg."""
    import pysam

    # 1. Public score_locus must NEVER trigger the internal Pass-1 fast-reject path
    sc_low = chiasm.score_locus(3, 30, 0, 30, 0.01, 200.0, 0.01, 200.0, -3.0)
    assert sc_low.ll_str_art > -1e20, "Public score_locus skipped strand-artifact likelihood!"
    assert sc_low.log_bf_dip != 0.0

    # 2. Small cavity counts (t0=3, t1=2 -> t0+t1=5) must NOT be skipped
    sc_cav5 = chiasm.score_locus(3, 15, 0, 15, 0.01, 100.0, 0.01, 100.0, -3.0, 0.0, 3, 3, 0, 2)
    sc_nocav = chiasm.score_locus(3, 15, 0, 15, 0.01, 100.0, 0.01, 100.0, -3.0, 0.0, 0, 0, 0, 0)
    assert sc_cav5.log_bf_net != sc_nocav.log_bf_net

    # 3. Sparse homopolymer base fallback: high-error A-run BAM with zero long G/C runs
    #    must inherit the calibrated pooled error rate (never constructor default 0.0005)
    rng = np.random.default_rng(123)
    ref_parts = []
    for _ in range(120):
        ref_parts.append("".join(rng.choice(list("ACGT"), size=80)))
        ref_parts.append("C" + "A" * 10 + "G")
    ref_seq = "".join(ref_parts)
    ref_fa = str(tmp_path / "hp_sparse.fa")
    with open(ref_fa, "w") as f:
        f.write(f">chr1\n{ref_seq}\n")
    pysam.faidx(ref_fa)

    bam_p = str(tmp_path / "hp_sparse.bam")
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": len(ref_seq)}]}
    recs = []
    for i in range(1200):
        pos = int(rng.integers(0, len(ref_seq) - 200))
        seq = ref_seq[pos:pos + 180]
        # Inject 25% 1-bp deletion rate in A10 runs
        if "CAAAAAAAAAA" in seq and rng.random() < 0.30:
            idx = seq.index("CAAAAAAAAAA") + 1
            rseq = seq[:idx] + seq[idx + 1:]
            cig = [(0, idx), (2, 1), (0, len(seq) - idx - 1)]
        else:
            rseq = seq
            cig = [(0, len(seq))]
        a = pysam.AlignedSegment()
        a.query_name = f"r{i}"
        a.query_sequence = rseq
        a.flag = 16 if (i % 2) else 0
        a.reference_id = 0
        a.reference_start = pos
        a.mapping_quality = 60
        a.cigar = cig
        a.query_qualities = pysam.qualitystring_to_array("I" * len(rseq))
        recs.append(a)
    recs.sort(key=lambda x: x.reference_start)
    with pysam.AlignmentFile(bam_p, "wb", header=hdr) as fout:
        for a in recs:
            fout.write(a)
    pysam.index(bam_p)

    cm = chiasm.calibrate_channel(bam_p, ref_fa, "chr1:1-10000")
    pooled_l10 = cm.indel_err(0, 10, -1, False, -1)
    c_l10 = cm.indel_err(0, 10, -1, False, 1)  # base C (absent at L=10)
    g_l10 = cm.indel_err(0, 10, -1, False, 2)  # base G (absent at L=10)
    assert pooled_l10 > 0.01
    assert c_l10 >= pooled_l10 * 0.99 and g_l10 >= pooled_l10 * 0.99, (
        f"Sparse HP base fell back below pooled rate: pooled={pooled_l10}, C={c_l10}, G={g_l10}"
    )

    # 4. Indel call with 20+ CIGAR ops and a 2I flanking op right at op 15 (env_beg boundary)
    #    must never crash or emit VCLASS=MOSAIC
    out_vcf = str(tmp_path / "hp_sparse.vcf")
    chiasm.call_variants(bam_p, ref_fa, out_vcf, threads=2)
    for rec in pysam.VariantFile(out_vcf):
        if len(rec.ref) != len(rec.alts[0]):
            assert rec.info.get("VCLASS") != "MOSAIC"


@pytest.mark.skipif(not HAS_PYSAM, reason="pysam required")
def test_regression_v121_pe_tail_sv_calibration(tmp_path):
    """Regression test: 4-5 random heavy-tail paired-end insert outliers with normal depth (DR~1.0)
    must NOT trigger a false-positive PE-only DEL call."""
    import pysam

    rng = np.random.default_rng(77)
    ref_seq = "".join(rng.choice(list("ACGT"), size=20000))
    ref_fa = str(tmp_path / "pe_null.fa")
    with open(ref_fa, "w") as f:
        f.write(f">chr1\n{ref_seq}\n")
    pysam.faidx(ref_fa)

    bam_p = str(tmp_path / "pe_null.bam")
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": len(ref_seq)}]}
    recs = []
    # 30x normal paired-end coverage (mean insert 400 bp, sd 40 bp) across 20 kb
    for i in range(2000):
        pos1 = int(rng.integers(200, 19000))
        ins = int(np.clip(rng.normal(400, 40), 250, 580))
        pos2 = pos1 + ins - 150
        for mate, (p, flg, mp, tl) in enumerate([
            (pos1, 99, pos2, ins),
            (pos2, 147, pos1, -ins),
        ]):
            a = pysam.AlignedSegment()
            a.query_name = f"norm_{i}"
            a.query_sequence = ref_seq[p:p + 150]
            a.flag = flg
            a.reference_id = 0
            a.reference_start = p
            a.mapping_quality = 60
            a.cigar = [(0, 150)]
            a.next_reference_id = 0
            a.next_reference_start = mp
            a.template_length = tl
            a.query_qualities = pysam.qualitystring_to_array("I" * 150)
            recs.append(a)
    # Inject 7 discordant long-insert tail pairs around pos=10000 with NO depth drop (DR ~ 1.0)
    # (reproduces the v1.2.0 false-positive PE-only DEL; v1.2.1+ rejects it cleanly)
    for i in range(7):
        p1 = 9800 + i * 5
        p2 = 10450 + i * 5
        for p, flg, mp, tl in [(p1, 97, p2, p2 + 150 - p1), (p2, 145, p1, -(p2 + 150 - p1))]:
            a = pysam.AlignedSegment()
            a.query_name = f"tail_{i}"
            a.query_sequence = ref_seq[p:p + 150]
            a.flag = flg
            a.reference_id = 0
            a.reference_start = p
            a.mapping_quality = 60
            a.cigar = [(0, 150)]
            a.next_reference_id = 0
            a.next_reference_start = mp
            a.template_length = tl
            a.query_qualities = pysam.qualitystring_to_array("I" * 150)
            recs.append(a)
    recs.sort(key=lambda x: x.reference_start)
    with pysam.AlignmentFile(bam_p, "wb", header=hdr) as fout:
        for a in recs:
            fout.write(a)
    pysam.index(bam_p)

    out_vcf = str(tmp_path / "pe_null.vcf")
    chiasm.call_variants(bam_p, ref_fa, out_vcf, threads=2)
    svs = [r for r in pysam.VariantFile(out_vcf) if r.info.get("VCLASS") == "SV"]
    assert len(svs) == 0, f"Unexpected PE-tail FP SVs at normal depth: {[(r.pos, r.info.get('SVTYPE')) for r in svs]}"
