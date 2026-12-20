import pathlib
import random
import pysam
import pytest
import chiasm


def _build_multi_contig_bam(tmp_path: pathlib.Path, tag: str, specs, err_rate: float = 0.0, seed: int = 101):
    """Build an indexed multi-contig BAM + FASTA for auto-ploidy EM verification.
    specs: list of (name, length, cov, is_diploid, n_vars, n_paralogs)
    """
    rng = random.Random(seed)
    bases = "ACGT"
    fa_p = tmp_path / f"{tag}.fa"
    bam_p = tmp_path / f"{tag}.bam"
    seqs = {}
    with open(fa_p, "w") as fh:
        for name, clen, *_ in specs:
            s = "".join(rng.choice(bases) for _ in range(clen))
            seqs[name] = s
            fh.write(f">{name}\n{s}\n")
    pysam.faidx(str(fa_p))

    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"},
           "SQ": [{"SN": name, "LN": clen} for name, clen, *_ in specs]}
    unsorted = tmp_path / f"{tag}_uns.bam"
    with pysam.AlignmentFile(unsorted, "wb", header=hdr) as out:
        rid = 0
        for tid, (name, clen, cov, is_dip, n_vars, n_par) in enumerate(specs):
            ref = seqs[name]
            step = max(200, (clen - 4000) // max(1, n_vars))
            var_pos = [2000 + i * step for i in range(n_vars) if 2000 + i * step < clen - 200]
            par_pos = [1500 + i * 2500 for i in range(n_par) if 1500 + i * 2500 < clen - 200]
            rlen = 150
            n_reads = max(1, int(clen * cov / rlen))
            for i in range(n_reads):
                pos = rng.randint(0, clen - rlen)
                hap = i & 1
                arr = list(ref[pos:pos + rlen])
                for vp in var_pos:
                    if pos <= vp < pos + rlen and (not is_dip or hap == 0):
                        arr[vp - pos] = bases[(bases.index(ref[vp]) + 1) % 4]
                for pp in par_pos:
                    if pos <= pp < pos + rlen and hap == 0:
                        arr[pp - pos] = bases[(bases.index(ref[pp]) + 2) % 4]
                if err_rate > 0.0:
                    for j in range(rlen):
                        if rng.random() < err_rate:
                            arr[j] = bases[(bases.index(arr[j]) + rng.randint(1, 3)) % 4]
                a = pysam.AlignedSegment()
                a.query_name = f"{tag}_{tid}_{rid}"; rid += 1
                a.query_sequence = "".join(arr)
                a.flag = 16 if ((i >> 1) & 1) else 0
                a.reference_id = tid
                a.reference_start = pos
                a.mapping_quality = 60
                a.cigartuples = [(0, rlen)]
                a.query_qualities = pysam.qualitystring_to_array("I" * rlen)
                out.write(a)
    pysam.sort("-o", str(bam_p), str(unsorted))
    pysam.index(str(bam_p))
    return str(bam_p), str(fa_p)


@pytest.mark.parametrize(
    "label,cov4,is_dip4,n_vars4,n_par4,err_rate,expected_ploidy",
    [
        ("lowcov_6x_diploid", 6, True, 40, 0, 0.0, 2),
        ("noisy_20x_10pct_diploid", 20, True, 40, 0, 0.10, 2),
        ("noisy_20x_10pct_haploid", 20, False, 40, 0, 0.10, 1),
        ("noisy_6x_10pct_0var_haploid", 6, False, 0, 0, 0.10, 1),
        ("haploid_with_2_paralogs", 20, False, 30, 2, 0.0, 1),
    ],
)
def test_4base_beta_binomial_em_auto_ploidy_regimes(
    tmp_path, label, cov4, is_dip4, n_vars4, n_par4, err_rate, expected_ploidy
):
    # 3 diploid autosomes at 40x + 4th test contig at rel_depth < 0.72
    clen = 40000
    specs = [
        ("chr1", clen, 40, True, 40, 0),
        ("chr2", clen, 40, True, 40, 0),
        ("chr3", clen, 40, True, 40, 0),
        ("chrT", clen, cov4, is_dip4, n_vars4, n_par4),
    ]
    bam, fa = _build_multi_contig_bam(tmp_path, label, specs, err_rate=err_rate, seed=77)
    out_vcf = str(tmp_path / f"{label}.vcf")
    chiasm.call_variants(bam, fa, out_vcf, threads=2, verbose=False)
    # Confirm zero leftover spool files from bounded-RAM two-pass streaming
    assert not pathlib.Path(out_vcf + ".chiasm_spool.tmp").exists()
    # Check emitted GT arity on chrT (when variants exist) or verify directly on chrT
    cm = chiasm.calibrate_channel(bam, fa, "")
    assert cm.ploidy_for("chr1") == 2
    assert cm.ploidy_for("chrT") == expected_ploidy, (
        f"{label}: expected ploidy {expected_ploidy}, got {cm.ploidy_for('chrT')}"
    )


def test_depth_gradient_null_and_read_order_shuffle_invariance(tmp_path):
    """Standing null & invariance contract:
    (1) Rising depth (10x -> 120x across contig) with 0 planted variants emits 0 false calls.
    (2) Shuffling same-coordinate read order produces a bit-exact identical VCF."""
    rng = random.Random(2026)
    bases = "ACGT"
    clen = 30000
    ref = "".join(rng.choice(bases) for _ in range(clen))
    fa_p = tmp_path / "grad.fa"
    fa_p.write_text(f">chrG\n{ref}\n")
    pysam.faidx(str(fa_p))
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrG", "LN": clen}]}

    def make_reads(add_snp: bool):
        recs = []
        rlen = 150
        for block, cov in [(0, 10), (1, 30), (2, 70), (3, 120)]:
            b0 = block * 7500
            n_r = int(7500 * cov / rlen)
            for i in range(n_r):
                pos = rng.randint(b0, min(clen - rlen, b0 + 7500 - rlen))
                arr = list(ref[pos:pos + rlen])
                if add_snp and pos <= 16000 < pos + rlen and (i & 1) == 0:
                    arr[16000 - pos] = bases[(bases.index(ref[16000]) + 1) % 4]
                for j in range(rlen):
                    if rng.random() < 0.002:
                        arr[j] = bases[(bases.index(arr[j]) + rng.randint(1, 3)) % 4]
                recs.append((pos, (i >> 1) & 1, "".join(arr)))
        return recs

    def write_bam(path, recs):
        uns = tmp_path / (path.stem + "_u.bam")
        with pysam.AlignmentFile(uns, "wb", header=hdr) as out:
            for idx, (pos, st, seq) in enumerate(recs):
                a = pysam.AlignedSegment()
                a.query_name = f"r_{idx}"
                a.query_sequence = seq
                a.flag = 16 if st else 0
                a.reference_id = 0
                a.reference_start = pos
                a.mapping_quality = 60
                a.cigartuples = [(0, len(seq))]
                a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
                out.write(a)
        pysam.sort("-o", str(path), str(uns))
        pysam.index(str(path))

    # 1. Depth-gradient null (10x -> 120x): 0 false calls!
    null_bam = tmp_path / "grad_null.bam"
    write_bam(null_bam, make_reads(add_snp=False))
    null_vcf = str(tmp_path / "grad_null.vcf")
    chiasm.call_variants(str(null_bam), str(fa_p), null_vcf, threads=2, verbose=False)
    null_calls = [l for l in pathlib.Path(null_vcf).read_text().splitlines() if not l.startswith("#")]
    assert len(null_calls) == 0, f"Depth-gradient null leaked {len(null_calls)} FPs!"

    # 2. Same-coordinate read-order shuffle invariance (bit-exact VCF!)
    pos_recs = make_reads(add_snp=True)
    b1 = tmp_path / "ord1.bam"
    b2 = tmp_path / "ord2.bam"
    write_bam(b1, pos_recs)
    shuf = list(pos_recs)
    rng.shuffle(shuf)
    write_bam(b2, shuf)
    v1 = str(tmp_path / "ord1.vcf")
    v2 = str(tmp_path / "ord2.vcf")
    chiasm.call_variants(str(b1), str(fa_p), v1, threads=1, verbose=False)
    chiasm.call_variants(str(b2), str(fa_p), v2, threads=4, verbose=False)
    b1_lines = [l for l in pathlib.Path(v1).read_text().splitlines() if not l.startswith("#")]
    b2_lines = [l for l in pathlib.Path(v2).read_text().splitlines() if not l.startswith("#")]
    assert len(b1_lines) >= 1, "Expected planted SNP in shuffle-invariance fixture"
    assert b1_lines == b2_lines
    assert not pathlib.Path(v1 + ".chiasm_spool.tmp").exists()


def test_open_gate_repeat_slippage_and_near_snp_homopolymer(tmp_path):
    """Open-gate repeat-slippage & near-SNP null test:
    Plants 19 true SNPs (incl. CAC->CCC at 12000) AND 18 true non-repeat 2-bp insertions in [1500, 10000)
    so BOTH global SNP and Indel E-gates genuinely open (Indel: open=1), then verifies:
      (1) >=15 true SNPs (incl. CAC->CCC at 12001) and >=12 true non-repeat indels are recalled;
      (2) 0 false indels are emitted anywhere in [11500, 40000) covering the CAC->CCC SNP and 20 8-bp poly-A tracts
          with 8% deletion slippage across a 20x->100x depth gradient."""
    rng = random.Random(202616)
    bases = "ACGT"
    clen = 40000
    ref_list = [rng.choice(bases) for _ in range(clen)]
    # Plant 18 clean non-repeat sites for true 2-bp insertions in [1500, 10000) (avoiding local homopolymers)
    true_ins = [1600 + i * 450 for i in range(18)]
    for p in true_ins:
        for k, b in enumerate("ACGTACGTAC"):
            ref_list[p - 4 + k] = b
    # Plant 20 clean 8-bp poly-A tracts in [21000, 37000) with zero true indels (slippage only)
    hp_sites = [21000 + i * 800 for i in range(20)]
    for p in hp_sites:
        ref_list[p - 1] = "C"
        for j in range(8):
            ref_list[p + j] = "A"
        ref_list[p + 8] = "G"
    ref_list[11999:12002] = list("CAC")
    ref = "".join(ref_list)
    fa_p = tmp_path / "open_null.fa"
    fa_p.write_text(f">chrR\n{ref}\n")
    pysam.faidx(str(fa_p))
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrR", "LN": clen}]}
    true_snps = [2000 + i * 500 for i in range(18)] + [12000]
    uns = tmp_path / "open_null_u.bam"
    rlen = 150
    rid = 0
    with pysam.AlignmentFile(uns, "wb", header=hdr) as out:
        for blk, cov in [(0, 40), (1, 40), (2, 70), (3, 100)]:
            b0 = blk * 10000
            n_r = int(10000 * cov / rlen)
            for i in range(n_r):
                pos = rng.randint(b0, min(clen - rlen - 2, b0 + 10000 - rlen))
                arr = list(ref[pos:pos + rlen])
                hap = i & 1
                st = (i >> 1) & 1
                for sp in true_snps:
                    if pos <= sp < pos + rlen and hap == 0:
                        arr[sp - pos] = "C" if sp == 12000 else bases[(bases.index(ref[sp]) + 1) % 4]
                cigar = [(0, rlen)]
                seq_s = "".join(arr)
                # Plant true 2-bp insertions on hap 0 in [1500, 10000) to genuinely open global Indel gate
                planted_ind = False
                for ip in true_ins:
                    if pos + 20 <= ip <= pos + rlen - 25 and hap == 0:
                        cut = ip - pos
                        seq_s = seq_s[:cut] + "GT" + seq_s[cut:]
                        cigar = [(0, cut), (1, 2), (0, rlen - cut)]
                        planted_ind = True
                        break
                if not planted_ind:
                    for hp in hp_sites:
                        if pos + 20 <= hp <= pos + rlen - 30 and rng.random() < 0.08:
                            cut = hp - pos
                            seq_s = seq_s[:cut] + seq_s[cut + 1:]
                            cigar = [(0, cut), (2, 1), (0, rlen - cut - 1)]
                            break
                a = pysam.AlignedSegment()
                a.query_name = f"or_{rid}"; rid += 1
                a.query_sequence = seq_s
                a.flag = 16 if st else 0
                a.reference_id = 0
                a.reference_start = pos
                a.mapping_quality = 60
                a.cigartuples = cigar
                a.query_qualities = pysam.qualitystring_to_array("I" * len(seq_s))
                out.write(a)
    bam_p = tmp_path / "open_null.bam"
    pysam.sort("-o", str(bam_p), str(uns))
    pysam.index(str(bam_p))
    out_vcf = str(tmp_path / "open_null.vcf")
    assert chiasm.call_variants(str(bam_p), str(fa_p), out_vcf, threads=2, verbose=False) == 0
    recs = list(pysam.VariantFile(out_vcf))
    snp_calls = [r for r in recs if r.info.get("VCLASS") == "SNP"]
    ind_calls = [r for r in recs if r.info.get("VCLASS") == "INDEL"]
    true_ind_calls = [r for r in ind_calls if r.pos < 11000]
    false_ind_calls = [r for r in ind_calls if r.pos >= 11000]
    assert len(snp_calls) >= 15, f"Expected open SNP gate with >=15 true SNPs, got {len(snp_calls)}"
    assert any(r.pos == 12001 and r.alts[0] == "C" for r in snp_calls), "Missed true CAC->CCC SNP at 12001"
    assert len(true_ind_calls) >= 12, f"Expected open Indel gate with >=12 planted true indels, got {len(true_ind_calls)}"
    assert len(false_ind_calls) == 0, f"Open-gate repeat-slippage/near-SNP null leaked {len(false_ind_calls)} false indels!"
