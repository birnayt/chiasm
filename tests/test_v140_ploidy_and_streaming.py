"""Ploidy, streaming alignment, and regression tests for CHIASM v1.4.0:
- Auto per-contig ploidy & male chrX Mendelian transmission (0 false Mendelian violations)
- Pure Bayesian de novo calling tolerating 1 sequencing-error read in a 100x parent
- RNA-seq spliced N-CIGAR guard (0 false DEL SVs)
- Exome / targeted-panel stratified Pass-0 calibration
- Native aligner ONT 4%-error MAPQ & streaming k-way merge
"""
from __future__ import annotations

import gzip
from pathlib import Path
import random

import numpy as np
import pytest

import chiasm

try:
    import pysam
    HAS_PYSAM = True
except ImportError:
    HAS_PYSAM = False


def _write_fa(path: Path, records: list[tuple[str, str]]) -> None:
    with path.open("w", encoding="utf-8") as fh:
        for name, seq in records:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i : i + 80] + "\n")


def _write_fai(ref_path: Path) -> None:
    seqs = {}
    cur = None
    with ref_path.open("r", encoding="utf-8") as fh:
        offset = 0
        for line in fh:
            if line.startswith(">"):
                cur = line[1:].strip().split()[0]
                seqs[cur] = [0, offset + len(line), 0, 0]
            else:
                s = line.strip()
                if seqs[cur][2] == 0:
                    seqs[cur][2] = len(s)
                    seqs[cur][3] = len(line)
                seqs[cur][0] += len(s)
            offset += len(line)
    with Path(str(ref_path) + ".fai").open("w", encoding="utf-8") as out:
        for name, (length, off, lb, lw) in seqs.items():
            out.write(f"{name}\t{length}\t{off}\t{lb}\t{lw}\n")


def _sim_fq(seqs_by_chr: list[tuple[str, str, int]], seed: int, fq_out: Path, sub_err: float = 0.0) -> None:
    rng = random.Random(seed)
    bases = "ACGT"
    comp = str.maketrans("ACGT", "TGCA")
    rlen = 3000
    rid = 0
    with gzip.open(fq_out, "wt", encoding="utf-8") as fh:
        for h1, h2, cov in seqs_by_chr:
            n_reads = max(12, int(cov * len(h1) / rlen))
            for i in range(n_reads):
                h = h1 if (i % 2 == 0) else h2
                st = rng.randint(0, max(0, len(h) - rlen))
                s = list(h[st : st + rlen])
                if sub_err > 0.0:
                    step = max(5, int(round(1.0 / sub_err)))
                    for j in range(rng.randint(0, step - 1), len(s), step):
                        s[j] = bases[(bases.index(s[j]) + 1) % 4]
                seq_s = "".join(s)
                if rng.random() < 0.5:
                    seq_s = seq_s.translate(comp)[::-1]
                fh.write(f"@r_{seed}_{rid}\n{seq_s}\n+\n{'I' * len(seq_s)}\n")
                rid += 1


def test_male_chrX_auto_ploidy_and_mendelian_trio(tmp_path: Path) -> None:
    """Male proband with 3 diploid autosomes (40x) and hemizygous chrX (20x) inheriting maternal chrX
    variants must auto-infer ploidy=1 on chrX and emit MATERNAL with 0 MENDELIAN_VIOLATIONs."""
    rng = random.Random(2026)
    bases = "ACGT"
    mut = lambda c: bases[(bases.index(c) + 1) % 4]

    c1 = "".join(rng.choice(bases) for _ in range(30000))
    c2 = "".join(rng.choice(bases) for _ in range(30000))
    c3 = "".join(rng.choice(bases) for _ in range(30000))
    cx = "".join(rng.choice(bases) for _ in range(30000))
    ref_fa = tmp_path / "genome.fa"
    _write_fa(ref_fa, [("chr1", c1), ("chr2", c2), ("chr3", c3), ("chrX", cx)])
    _write_fai(ref_fa)

    # Mother is 0/1 on chrX at 8 positions; Father is 0 on chrX; Male child inherits maternal alt (1)!
    mat_x1, mat_x2 = list(cx), list(cx)
    x_positions = list(range(3000, 27000, 3000))
    for p in x_positions:
        mat_x1[p] = mut(cx[p])
    child_x = "".join(mat_x1)

    p_fq, m_fq, f_fq = tmp_path / "p.fq.gz", tmp_path / "m.fq.gz", tmp_path / "f.fq.gz"
    _sim_fq([(c1, c1, 40), (c2, c2, 40), (c3, c3, 40), (child_x, child_x, 20)], 11, p_fq)
    _sim_fq([(c1, c1, 40), (c2, c2, 40), (c3, c3, 40), ("".join(mat_x1), "".join(mat_x2), 40)], 12, m_fq)
    _sim_fq([(c1, c1, 40), (c2, c2, 40), (c3, c3, 40), (cx, cx, 20)], 13, f_fq)

    jobs = [
        (str(p_fq), str(tmp_path / "p.bam"), "PROBAND", 0, False),
        (str(m_fq), str(tmp_path / "m.bam"), "MATERNAL", 0, False),
        (str(f_fq), str(tmp_path / "f.bam"), "PATERNAL", 0, False),
    ]
    chiasm.align_batch_to_bam(str(ref_fa), jobs, threads=4)

    cm_p = chiasm.calibrate_channel(str(tmp_path / "p.bam"), str(ref_fa))
    assert cm_p.ploidy_for("chr1") == 2
    assert cm_p.ploidy_for("chrX") == 1, f"Expected hemizygous chrX ploidy=1, got {cm_p.ploidy_for('chrX')}"
    cm_m = chiasm.calibrate_channel(str(tmp_path / "m.bam"), str(ref_fa))
    assert cm_m.ploidy_for("chrX") == 2

    trio_vcf = tmp_path / "male_x_trio.vcf.gz"
    res = chiasm.call_trio_joint(
        ref_path=str(ref_fa),
        proband_bam=str(tmp_path / "p.bam"),
        maternal_bam=str(tmp_path / "m.bam"),
        paternal_bam=str(tmp_path / "f.bam"),
        out_vcf=str(trio_vcf),
        threads=4,
    )
    assert res.n_mendelian_violation == 0, f"Unexpected chrX Mendelian violations: {res.n_mendelian_violation}"
    assert res.n_maternal >= 6, f"Expected >= 6 maternal chrX calls, got {res.n_maternal}"


@pytest.mark.skipif(not HAS_PYSAM, reason="pysam required")
def test_rnaseq_splice_guard_and_ont_aligner_mapq(tmp_path: Path) -> None:
    """RNA-seq reads with 5,000 bp N splice junctions must NOT generate false DEL SVs, and
    4%-substitution-error ONT reads aligned via align_to_bam must retain high MAPQ (>= 50)."""
    rng = random.Random(99)
    bases = "ACGT"
    ref_seq = "".join(rng.choice(bases) for _ in range(30000))
    ref_fa = tmp_path / "rna.fa"
    _write_fa(ref_fa, [("chrR", ref_seq)])
    _write_fai(ref_fa)

    # 1. RNA-seq paired-end BAM with 5000N spliced alignments -> must emit 0 false DEL SVs!
    bam_rna = str(tmp_path / "rna.bam")
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrR", "LN": len(ref_seq)}]}
    recs = []
    for i in range(40):
        p1 = 5000 + (i % 10)
        p2 = 10200 + (i % 10)
        a1 = pysam.AlignedSegment()
        a1.query_name = f"sp_{i}"; a1.query_sequence = ref_seq[p1:p1+75] + ref_seq[p1+5075:p1+5150]
        a1.flag = 99; a1.reference_id = 0; a1.reference_start = p1; a1.mapping_quality = 60
        a1.cigar = [(0, 75), (3, 5000), (0, 75)] # 75M 5000N 75M splice!
        a1.next_reference_id = 0; a1.next_reference_start = p2; a1.template_length = 5350
        a1.query_qualities = pysam.qualitystring_to_array("I" * 150)
        recs.append(a1)
        a2 = pysam.AlignedSegment()
        a2.query_name = f"sp_{i}"; a2.query_sequence = ref_seq[p2:p2+150]
        a2.flag = 147; a2.reference_id = 0; a2.reference_start = p2; a2.mapping_quality = 60
        a2.cigar = [(0, 150)]
        a2.next_reference_id = 0; a2.next_reference_start = p1; a2.template_length = -5350
        a2.query_qualities = pysam.qualitystring_to_array("I" * 150)
        recs.append(a2)
    recs.sort(key=lambda x: x.reference_start)
    with pysam.AlignmentFile(bam_rna, "wb", header=hdr) as fout:
        for a in recs:
            fout.write(a)
    pysam.index(bam_rna)

    out_vcf = str(tmp_path / "rna.vcf")
    chiasm.call_variants(bam_rna, str(ref_fa), out_vcf, threads=2)
    svs = [r for r in pysam.VariantFile(out_vcf) if r.info.get("VCLASS") == "SV"]
    assert len(svs) == 0, f"Spliced RNA-seq reads triggered false DEL SVs: {svs}"

    # 2. 4%-substitution-error ONT reads through native align_to_bam keep mean MAPQ >= 50!
    ont_fq = tmp_path / "ont4.fq.gz"
    _sim_fq([(ref_seq, ref_seq, 10)], 44, ont_fq, sub_err=0.04)
    ont_bam = str(tmp_path / "ont4.bam")
    st = chiasm.align_to_bam(str(ref_fa), str(ont_fq), ont_bam, sample_name="ONT", threads=4)
    assert st.n_mapped == st.n_queries and st.n_queries > 0
    mqs = [r.mapping_quality for r in pysam.AlignmentFile(ont_bam, "rb") if not r.is_unmapped]
    assert np.mean(mqs) >= 50.0, f"ONT 4%-error MAPQ attenuated too low: mean={np.mean(mqs):.1f}"


@pytest.mark.skipif(not HAS_PYSAM, reason="pysam required")
def test_bayesian_denovo_tolerates_single_parental_error_read(tmp_path: Path) -> None:
    """Pure Bayesian de novo calling must still call DE_NOVO when a 100x parent has 1 random
    sequencing-error read carrying the alt base (no hard ad_alt == 0 veto)."""
    rng = random.Random(55)
    bases = "ACGT"
    ref_seq = "".join(rng.choice(bases) for _ in range(30000))
    ref_fa = tmp_path / "dn.fa"
    _write_fa(ref_fa, [("chrD", ref_seq)])
    _write_fai(ref_fa)

    dn_pos = 15000
    alt_b = bases[(bases.index(ref_seq[dn_pos]) + 1) % 4]
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrD", "LN": len(ref_seq)}]}

    def make_bam(path: str, alt_reads: int, ref_reads: int) -> None:
        recs = []
        tot = alt_reads + ref_reads
        for i in range(tot):
            st = max(0, dn_pos - 1000 - (i % 500))
            seq = list(ref_seq[st : st + 2500])
            if i < alt_reads:
                seq[dn_pos - st] = alt_b
            a = pysam.AlignedSegment()
            a.query_name = f"rd_{i}"; a.query_sequence = "".join(seq)
            a.flag = 16 if (i % 2) else 0
            a.reference_id = 0; a.reference_start = st; a.mapping_quality = 60
            a.cigar = [(0, len(seq))]
            a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
            recs.append(a)
        recs.sort(key=lambda x: x.reference_start)
        with pysam.AlignmentFile(path, "wb", header=hdr) as fout:
            for a in recs:
                fout.write(a)
        pysam.index(path)

    p_bam = str(tmp_path / "prob.bam")
    m_bam = str(tmp_path / "mat.bam")
    f_bam = str(tmp_path / "pat.bam")
    make_bam(p_bam, 25, 25) # 50x 0/1 het child
    make_bam(m_bam, 1, 99)  # 100x 0/0 mother with 1 sequencing-error read!
    make_bam(f_bam, 0, 100) # 100x 0/0 father

    out_vcf = tmp_path / "dn_err1.vcf.gz"
    res = chiasm.call_trio_joint(
        ref_path=str(ref_fa),
        proband_bam=p_bam,
        maternal_bam=m_bam,
        paternal_bam=f_bam,
        out_vcf=str(out_vcf),
        threads=2,
    )
    assert res.n_denovo == 1, f"Expected 1 Bayesian DE_NOVO despite 1/100 parental error read, got {res.n_denovo} (MV={res.n_mendelian_violation})"


@pytest.mark.skipif(not HAS_PYSAM, reason="pysam required")
def test_half_covered_diploid_contig_stays_diploid_and_chrY_trio(tmp_path: Path) -> None:
    """(1) A half-covered diploid contig with equal covered-base depth stays ploidy=2 (0/1 hets preserved).
    (2) Full Father+Mother+Son trio on chrY (0 maternal reads) emits PATERNAL, 2-element haploid PL, GQ>0."""
    rng = random.Random(777)
    bases = "ACGT"
    mut = lambda c: bases[(bases.index(c) + 1) % 4]
    c1 = "".join(rng.choice(bases) for _ in range(30000))
    c2 = "".join(rng.choice(bases) for _ in range(30000))
    c3 = "".join(rng.choice(bases) for _ in range(30000))
    c4 = "".join(rng.choice(bases) for _ in range(30000))
    cy = "".join(rng.choice(bases) for _ in range(30000))
    ref_fa = tmp_path / "g.fa"
    _write_fa(ref_fa, [("chr1", c1), ("chr2", c2), ("chr3", c3), ("chr4", c4), ("chrY", cy)])
    _write_fai(ref_fa)

    c4_alt = list(c4)
    for p in range(2500, 13000, 2000):
        c4_alt[p] = mut(c4[p])
    cy_pat = list(cy)
    for p in range(3000, 25000, 4500):
        cy_pat[p] = mut(cy[p])
    cy_pat_s = "".join(cy_pat)

    p_fq, m_fq, f_fq = tmp_path / "p.fq.gz", tmp_path / "m.fq.gz", tmp_path / "f.fq.gz"
    _sim_fq([(c1, c1, 40), (c2, c2, 40), (c3, c3, 40), (c4[:15000], "".join(c4_alt)[:15000], 40), (cy_pat_s, cy_pat_s, 20)], 71, p_fq)
    _sim_fq([(c1, c1, 40), (c2, c2, 40), (c3, c3, 40), (c4, c4, 40)], 72, m_fq)
    _sim_fq([(c1, c1, 40), (c2, c2, 40), (c3, c3, 40), (c4, c4, 40), (cy_pat_s, cy_pat_s, 20)], 73, f_fq)

    jobs = [
        (str(p_fq), str(tmp_path / "p.bam"), "PROBAND", 0, False),
        (str(m_fq), str(tmp_path / "m.bam"), "MATERNAL", 0, False),
        (str(f_fq), str(tmp_path / "f.bam"), "PATERNAL", 0, False),
    ]
    chiasm.align_batch_to_bam(str(ref_fa), jobs, threads=4)
    cm_p = chiasm.calibrate_channel(str(tmp_path / "p.bam"), str(ref_fa))
    assert cm_p.ploidy_for("chr4") == 2, f"Half-covered diploid chr4 miscalled ploidy={cm_p.ploidy_for('chr4')}"
    assert cm_p.ploidy_for("chrY") == 1, f"Male chrY expected ploidy=1, got {cm_p.ploidy_for('chrY')}"
    cm_m = chiasm.calibrate_channel(str(tmp_path / "m.bam"), str(ref_fa))
    assert cm_m.ploidy_for("chrY") == 0, f"Mother 0-read chrY expected ploidy=0, got {cm_m.ploidy_for('chrY')}"

    out_vcf = tmp_path / "y_trio.vcf.gz"
    chiasm.call_trio_joint(
        ref_path=str(ref_fa),
        proband_bam=str(tmp_path / "p.bam"),
        maternal_bam=str(tmp_path / "m.bam"),
        paternal_bam=str(tmp_path / "f.bam"),
        out_vcf=str(out_vcf),
        threads=4,
    )
    y_recs = [r for r in pysam.VariantFile(str(out_vcf)) if r.chrom == "chrY"]
    assert len(y_recs) >= 4
    for r in y_recs:
        assert r.info["INHERITANCE"] == "PATERNAL", f"chrY misclassified as {r.info['INHERITANCE']}"
        assert r.samples["PROBAND"]["GT"] == (1,)
        assert len(r.samples["PROBAND"]["PL"]) == 2 and r.samples["PROBAND"]["GQ"] > 0
        assert r.samples["PATERNAL"]["GT"] == (1,) and len(r.samples["PATERNAL"]["PL"]) == 2


@pytest.mark.skipif(not HAS_PYSAM, reason="pysam required")
def test_overlapping_fr_mates_preserve_strand_balance(tmp_path: Path) -> None:
    """Overlapping FR paired-end reads (180 bp fragments, 150 bp reads) must deduplicate
    overlapping bases symmetrically across strands (50/50 SAF, never collapsing to SAF=(k,0))."""
    rng = random.Random(101)
    bases = "ACGT"
    ref_seq = "".join(rng.choice(bases) for _ in range(10000))
    ref_fa = tmp_path / "fr.fa"
    _write_fa(ref_fa, [("chrF", ref_seq)])
    _write_fai(ref_fa)
    snp_pos = 5000
    alt_b = bases[(bases.index(ref_seq[snp_pos]) + 1) % 4]

    bam_fr = str(tmp_path / "fr.bam")
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrF", "LN": len(ref_seq)}]}
    recs = []
    for i in range(40):
        st = snp_pos - 60 - (i % 20)
        frag = list(ref_seq[st : st + 180])
        if i % 2 == 0:
            frag[snp_pos - st] = alt_b
        f1r2 = (i // 2) % 2 == 0
        aL = pysam.AlignedSegment()
        aL.query_name = f"fr_{i}"; aL.query_sequence = "".join(frag[:150])
        aL.flag = (64 if f1r2 else 128) | 3 | 32
        aL.reference_id = 0; aL.reference_start = st; aL.mapping_quality = 60
        aL.cigar = [(0, 150)]; aL.next_reference_id = 0; aL.next_reference_start = st + 30; aL.template_length = 180
        aL.query_qualities = pysam.qualitystring_to_array("I" * 150)
        aR = pysam.AlignedSegment()
        aR.query_name = f"fr_{i}"; aR.query_sequence = "".join(frag[30:180])
        aR.flag = (128 if f1r2 else 64) | 3 | 16
        aR.reference_id = 0; aR.reference_start = st + 30; aR.mapping_quality = 60
        aR.cigar = [(0, 150)]; aR.next_reference_id = 0; aR.next_reference_start = st; aR.template_length = -180
        aR.query_qualities = pysam.qualitystring_to_array("I" * 150)
        recs.extend([aL, aR])
    recs.sort(key=lambda x: x.reference_start)
    with pysam.AlignmentFile(bam_fr, "wb", header=hdr) as fout:
        for a in recs:
            fout.write(a)
    pysam.index(bam_fr)

    out_vcf = str(tmp_path / "fr.vcf")
    chiasm.call_variants(bam_fr, str(ref_fa), out_vcf, threads=2)
    hits = [r for r in pysam.VariantFile(out_vcf) if r.pos == snp_pos + 1]
    assert len(hits) == 1
    s0, s1 = hits[0].info["SAF"]
    assert s0 >= 6 and s1 >= 6, f"Overlapping FR mates collapsed strand balance: SAF=({s0}, {s1})"


@pytest.mark.skipif(not HAS_PYSAM, reason="pysam required")
def test_12mb_contig_alignment_exact_coords(tmp_path: Path) -> None:
    """Aligning a 12 Mb assembly contig with a 300 bp deletion must produce a single full-contig
    alignment at POS=0 with exact coordinates (never split/corrupted window coordinates)."""
    rng = random.Random(314)
    # Fast deterministic 12 Mb sequence via numpy
    arr = np.random.default_rng(314).integers(0, 4, size=12_000_000, dtype=np.uint8)
    lut = np.frombuffer(b"ACGT", dtype=np.uint8)
    ref_s = lut[arr].tobytes().decode("ascii")
    qry_s = ref_s[:6_000_000] + ref_s[6_000_300:]
    ref_fa = tmp_path / "r12.fa"
    qry_fa = tmp_path / "q12.fa"
    with ref_fa.open("w") as fh: fh.write(">chr12m\n" + ref_s + "\n")
    with qry_fa.open("w") as fh: fh.write(">ctg12m\n" + qry_s + "\n")
    out_bam = str(tmp_path / "q12.bam")
    st = chiasm.align_to_bam(str(ref_fa), str(qry_fa), out_bam, sample_name="ASM", is_assembly=True, threads=4)
    assert st.n_mapped == 1 and st.n_supplementary == 0
    recs = list(pysam.AlignmentFile(out_bam, "rb"))
    assert len(recs) == 1 and recs[0].reference_start == 0 and recs[0].reference_end == 12_000_000


@pytest.mark.skipif(not HAS_PYSAM, reason="pysam required")
def test_proband_only_haploid_contig_gt_and_pl_consistent(tmp_path: Path) -> None:
    """In proband-only call_trio_joint (no parent BAMs), hemizygous ploidy=1 contigs must emit
    haploid GT=('1',) with 2-element PL (PL[GT]==0) and no PS/INHERITANCE, while diploid contigs
    keep 2-allele GT and 3-element PL."""
    rng = random.Random(888)
    bases = "ACGT"
    mut = lambda c: bases[(bases.index(c) + 1) % 4]
    c1 = "".join(rng.choice(bases) for _ in range(30000))
    c2 = "".join(rng.choice(bases) for _ in range(30000))
    c3 = "".join(rng.choice(bases) for _ in range(30000))
    c4 = "".join(rng.choice(bases) for _ in range(30000))
    cy = "".join(rng.choice(bases) for _ in range(30000))
    ref_fa = tmp_path / "po_hap.fa"
    _write_fa(ref_fa, [("chr1", c1), ("chr2", c2), ("chr3", c3), ("chr4", c4), ("chrY", cy)])
    _write_fai(ref_fa)

    c4_alt = list(c4)
    for p in range(3000, 27000, 3000):
        c4_alt[p] = mut(c4[p])
    cy_alt = list(cy)
    for p in range(3000, 25000, 4500):
        cy_alt[p] = mut(cy[p])
    c4_alt_s = "".join(c4_alt)
    cy_alt_s = "".join(cy_alt)

    p_fq = tmp_path / "p.fq.gz"
    _sim_fq([(c1, c1, 40), (c2, c2, 40), (c3, c3, 40), (c4, c4_alt_s, 40), (cy_alt_s, cy_alt_s, 20)], 81, p_fq)
    hap1_fa = tmp_path / "hap1.fa"
    _write_fa(hap1_fa, [("ctg_c4", c4_alt_s), ("ctg_cy", cy_alt_s)])

    chiasm.align_batch_to_bam(
        str(ref_fa),
        [
            (str(p_fq), str(tmp_path / "p.bam"), "PROBAND", 0, False),
            (str(hap1_fa), str(tmp_path / "h1.bam"), "PROBAND", 1, True),
        ],
        threads=4,
    )
    cm_p = chiasm.calibrate_channel(str(tmp_path / "p.bam"), str(ref_fa))
    assert cm_p.ploidy_for("chr4") == 2
    assert cm_p.ploidy_for("chrY") == 1

    for tag, h1_bam in (("reads_only", ""), ("with_asm", str(tmp_path / "h1.bam"))):
        out_vcf = tmp_path / f"po_{tag}.vcf.gz"
        chiasm.call_trio_joint(
            ref_path=str(ref_fa),
            hap1_bam=h1_bam,
            proband_bam=str(tmp_path / "p.bam"),
            out_vcf=str(out_vcf),
            threads=4,
        )
        recs = list(pysam.VariantFile(str(out_vcf)))
        y_recs = [r for r in recs if r.chrom == "chrY"]
        c4_recs = [r for r in recs if r.chrom == "chr4"]
        assert len(y_recs) >= 4, f"{tag}: expected >= 4 chrY calls, got {len(y_recs)}"
        assert len(c4_recs) >= 6, f"{tag}: expected >= 6 diploid chr4 calls, got {len(c4_recs)}"
        with gzip.open(out_vcf, "rt", encoding="utf-8") as fh:
            y_gt_strs = [
                line.rstrip("\n").split("\t")[9].split(":")[0]
                for line in fh
                if not line.startswith("#") and line.startswith("chrY\t")
            ]
        assert y_gt_strs and all(gt == "1" for gt in y_gt_strs), f"{tag}: unexpected raw chrY GTs {y_gt_strs}"
        for r in y_recs:
            s = r.samples["PROBAND"]
            assert s["GT"] == (1,), f"{tag}: haploid chrY emitted non-haploid GT={s['GT']}"
            assert len(s["PL"]) == 2 and s["PL"][s["GT"][0]] == 0 and s["GQ"] > 0
            assert "PS" not in r.format, f"{tag}: haploid chrY must not emit PS"
            assert "INHERITANCE" not in r.info
        for r in c4_recs:
            s = r.samples["PROBAND"]
            assert len(s["GT"]) == 2 and len(s["PL"]) == 3
            assert "INHERITANCE" not in r.info
