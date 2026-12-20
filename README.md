# CHIASM

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](https://github.com/openevidence/chiasm/blob/main/paper/CHIASM.pdf)

**v1.6.1** · Unified, zero-tuning SNP, indel, mosaic, structural variant, and Mendelian trio calling across Illumina, PacBio HiFi, and Oxford Nanopore reads — with zero sequencing-platform flags.

https://github.com/user-attachments/assets/c9483b35-04da-4ba7-bdba-04c5ec875510

CHIASM replaces multi-tool pipelines (`bcftools`, `FreeBayes`, `GATK`, `Clair3`, `Sniffles2`, `cuteSV`) with one native C++20/OpenMP streaming engine for BAM and CRAM. It learns error physics, per-contig ploidy, and genotype dispersion directly from alignments, then emits read-phased SNPs, indels (1–49 bp), subclonal mosaics, and structural variants (DEL, INS, INV, DUP ≥ 50 bp) in VCF v4.3.

## Known issues (1.6.1)

- **Open-gate balanced-strand read-end traps (SNPs on short reads and indels on both short and long reads):** On files without real variants, CHIASM's global E-value gates stay closed and call 0 of 10 balanced-strand read-end traps. Once real heterozygous variants open the global SNP or indel gate (50 of 50 recalled), balanced-strand read-end artifacts pass as `PASS` calls: 20 of 20 terminal-2 bp SNP traps on Illumina (0 of 20 on HiFi; 0 of 20 forward-strand traps), and 19 of 20 4 bp-from-end 3-bp deletion traps on both Illumina and HiFi (fix in progress for v1.6.2).
- **Sparse long-homopolymer slippage nulls:** On small or targeted regions where Pass-0 calibration observes fewer than 6 sites in a long homopolymer bucket (L >= 10 bp), v1.6.0 inherits shorter-run slippage parameters verbatim and can emit false-positive indels under high (12%–20%) unidirectional slippage: 1 of 3 (12%), 2 of 3 (18%), and 3 of 3 (20%) on isolated L = 10, 16, 20 synthetic 60× nulls, and 4 of 15 (12%, 100×) and 5 of 15 (15%, 60×) at 5 sites per length, vs. 0 across all five in v1.5.2 (fix in progress for 1.7.0; see PR #7 for the original report).
- **Reverse-complement asymmetry (mirrored reference + BAM):** Under mirrored reverse-complement reference and BAM inputs (*HG002* chr20:10–11 Mb, measured on v1.6.0), HiFi differs on 13 of 1,485 SNPs (99.12% exact), 40 of 430 indels (90.70%), and 1 of 5 SVs; Illumina differs on 8 of 1,456 SNPs (99.45%), 32 of 425 indels (92.47%), and 1 of 1 SV (v1.6.1 reduces Illumina SNP differences from 8 to 7).

## What's new in v1.6.1

- **Evidence-based overlapping-mate deduplication across SNPs and indels (fixes PR #2):** Overlapping paired-end mates of the same fragment are now deduplicated strictly by evidence (alignment status, mapping quality, then local base quality) in both the SNP pileup (STEP 1A) and indel calling (STEP 1B/1C) rather than preferring read 1 over read 2. Equal-evidence tied mates conserve exact molecule counts across strands, and disagreeing aligned mates are omitted as conflicting observations with no fixed mate order (0 / 3,381 differing records on 2 Mb real Illumina under `R1 <-> R2` swap; fixes the 14-pair `R1 MAPQ=1 / R2 MAPQ=60` dropout for both SNPs and indels).
- **Strand-symmetric count rounding:** Breakpoint and indel strand support counts in `sv_flow.hpp` and `caller.hpp` now round forward and reverse strands symmetrically instead of rounding strand 0 first and assigning the remainder to strand 1 (verified invariant under full strand swap; 0 F1/GT changes across all 7 GIAB SV benchmarks).

## What's new in v1.6.0

- **Full 3.1 Gb human WGS with bounded-RAM streaming:** out-of-order indexed binary candidate spooling, single-sweep micro-assembly, and depth-relative collapsed-satellite bounds (`> 8 × max(75, median_depth)`) scale to full 3.1 Gb human genomes in 14–21 minutes on CPU (5.9–16.3 GB peak RSS, zero GPU), with 100% male chrX/chrY haploid auto-ploidy on HiFi and ONT R10.4.1.
- **Unified homopolymer, STR, and near-SNP indel physics:** adds substitution-merge RLE Pair-HMM transitions, symmetric local SNP competition, right-censored clipped boundaries, 7-state Bayesian model-averaged homopolymer scoring with observed-mean phased likelihoods, 3-run flanking context Empirical-Bayes shrinkage, and empirical STR calibration.
- **Large ONT and HiFi indel gains across every split:** lifts ONT R10.4.1 SUP dev indel F1 from 0.7730 to 0.8303 (+5.73 pp, 4.2 s vs 77.3 s for Clair3), ONT R9.4.1 indel F1 by +4.54 to +9.09 pp across dev and sealed held-out splits (dev precision 0.5712 → 0.8234), and PacBio HiFi indel F1 by +0.61 to +3.05 pp (sealed chr22 0.9425 → 0.9730, HG003 0.9811 → 0.9872).
- **Low-depth 4-base Beta-Binomial EM auto-ploidy:** replaces the v1.5.2 fixed depth/VAF guard (`dp >= 12`, `0.30..0.70`, `>= 4` hets) with an exact joint 4-base Beta-Binomial mixture EM, resolving 6× diploid and 10%-error haploid/diploid contigs while staying immune to isolated collapsed paralogs.
- **Portable non-OpenMP builds:** guards all OpenMP headers and fallbacks so both the CLI and Python extension build cleanly with zero warnings with `-fopenmp` (and without `-fopenmp` when passing `-Wno-unknown-pragmas`).

Full release history: [CHANGELOG.md](CHANGELOG.md).

<details><summary>Earlier v1.5.x highlights</summary>

### What's new in v1.5.2

- Continuous MAPQ weighting (`1 - 10^(-MAPQ/10)`) for STEP 1B indels and SV clusters with R1-first paired-end tie-breaking (#2).
- Symmetric `BAM_FREAD2` mate deduplication and edge-case hardening in STEP 1C realignment (#3, #4, #5).

### What's new in v1.5.1

- **Scale-marginalized read-end Bayes factor:** integrates out locus read-position scale analytically, cutting balanced-strand 1–3 bp read-end traps to 0/10 on both Illumina and HiFi (0/20 total traps per platform) while preserving amplicon and edge variants.
- **Proband-only haploid `call_trio_joint` fix (#1):** emits haploid `GT` (`1`/`0`) without `PS` on hemizygous contigs in proband-only mode.

</details>

## Install

Prebuilt wheels (Linux `manylinux_2_28` x86_64/aarch64, macOS arm64/x86_64) statically link `htslib` 1.21, so no compiler is needed.

```bash
pip install chiasm
chiasm call -b sample.bam -f reference.fa -o calls.vcf -t 16
```

## Quick start

```python
import chiasm

# Single-sample calling (BAM or CRAM)
summary = chiasm.call_variants("sample.bam", "reference.fa", "calls.vcf", threads=16)

# Bounded-RAM streaming alignment (FASTQ / FASTA / uBAM -> sorted, indexed BAM)
st = chiasm.align_to_bam("reference.fa", "reads.fq.gz", "sample.bam", sample_name="PROBAND", threads=16)

# Ploidy-aware Mendelian trio joint calling
trio = chiasm.call_trio_joint(
    ref_path="reference.fa",
    proband_bam="proband.bam",
    maternal_bam="mother.bam",
    paternal_bam="father.bam",
    out_vcf="trio.vcf.gz",
    threads=16,
)
```

## How it works

![CHIASM architecture, linear streaming scaling, and optional CUDA batch kernel](figures/fig3_architecture_and_scaling.png)

1. **Self-calibration.** From sampled interior windows, CHIASM fits base-quality recalibration, strand-specific overdispersion, homopolymer and STR indel error distributions (with 3-run flanking context shrinkage), genotype dispersions, paired-end geometry, and 4-base Beta-Binomial EM per-contig ploidy.
2. **One evidence pass.** A single streaming pass collects pileups, 1–49 bp indels, split reads, discordant pairs, soft clips, and depth. Single-sweep de Bruijn micro-assembly proposes candidates, and a run-length Pair-HMM realigns covering reads against competing SNP and indel haplotypes.
3. **Phasing.** Belief propagation on a read–locus graph phases variants, and genotypes are scored with exact observed-mean conditional haplotype-split likelihoods plus a Jeffreys prior for mosaics.
4. **Calling.** Out-of-order indexed binary spooling keeps RAM strictly bounded while Bayes factors pass a genome-wide E-value gate (α₀ = 10⁻³), reference-stratified Empirical-Bayes local FDR, and strict VCF v4.3 output.

Two extras ship in the same engine: a bounded-RAM minimizer aligner (`chiasm.align_to_bam`) and a 36-state Mendelian trio caller (`chiasm.call_trio_joint`) that labels each variant PATERNAL, MATERNAL, BOTH, DE_NOVO, MENDELIAN_VIOLATION, or UNTRANSMITTED.

## Benchmarks

### Full 3.1 Gb Human WGS (HG002, GRCh38 — Measured on v1.6.0)

One identical CPU-only command (`chiasm call -b in.bam -f GRCh38.fa -o out.vcf -t 32`, zero platform or sex flags, zero GPU) scored genome-wide with `rtg vcfeval` against GIAB v4.2.1 (3.37M SNPs, 525K indels) and `truvari bench` against GIAB T2T-Q100 v0.9 SVs, with a 100% VCF v4.3 audit across all 15,802,479 emitted records.

| Full 3.1 Gb HG002 WGS | Wall time | Peak RSS | SNP F1 | Indel F1 | SV F1 | SV GT conc. | Male chrX / chrY auto-ploidy | 100% VCF v4.3 viols |
|---|---:|---:|---:|---:|---:|---:|---|---:|
| WGS PacBio HiFi Revio (48× BAM) | 14.4 min | 9.12 GB | 0.9972 | 0.9748 | 0.7856 | 0.8822 | chrX 100% hap / chrY 100% hap | 0 |
| WGS ONT R10.4.1 SUP (CRAM) | 21.4 min | 16.31 GB | 0.9937 | 0.7846 | 0.7928 | 0.8744 | chrX 100% hap / chrY 100% hap | 0 |
| WGS Illumina (60× BAM) | 15.8 min | 5.91 GB | 0.9926 | 0.9441 | 0.0734 | 0.8051 | chrX dip* / chrY 100% hap | 0 |

*On short-read 150 bp Illumina WGS, a few misaligned X/Y-paralogous sites on male chrX cross the heterozygosity guard, so chrX defaults conservatively to diploid while chrY is called 100% haploid. On full WGS, the `hp13+` and `str6+` Empirical-Bayes indel strata saturate at the `0.25` prior cap on HiFi and Illumina (`str6+` on ONT R10.4.1). Total records checked in the 100% VCF v4.3 audit: 5,406,404 (HiFi), 5,390,030 (ONT R10.4.1), and 5,006,045 (Illumina).*

### 10 Mb GIAB Benchmark Suite (Dev & Sealed Held-Out Splits)

![CHIASM v1.4.0 reference benchmark plate across Illumina, PacBio HiFi, and Oxford Nanopore (see table below for latest v1.6.1 metrics)](figures/fig1_giab_unified_benchmark.png)

*Plate rendered on v1.4.0; the table below reports the current v1.6.1 numbers (median of 3 runs at 16 CPU threads for all CHIASM timings; comparators: `bcftools` 1.25 with platform presets, `FreeBayes` v1.0.2, `Clair3` 1.0.10, `GATK` 4.6 HaplotypeCaller, `Sniffles2` 2.8.1, `cuteSV` 2.1.4).*

| Split & Platform | Caller | SNP F1 | Indel F1 | SV F1 | SV GT conc. | Time (s) |
|---|---|---:|---:|---:|---:|---:|
| Dev HG002 chr20 Illumina (61×) | **CHIASM v1.6.1** | **0.9956** | 0.9756 | 0.1928 | 0.8750 | **6.2** |
| | `bcftools` / `GATK4` / `FreeBayes` | 0.9956 / 0.9953 / 0.9809 | 0.9600 / 0.9794 / 0.9285 | — | — | 78.5 / 148.6 / 129.2 |
| Dev HG002 chr20 PacBio HiFi (50×) | **CHIASM v1.6.1** | **0.9990** | 0.9787 | **0.8730** | **0.8545** | **3.1** |
| | `bcftools` / `Clair3` / `Sniffles2` / `cuteSV` | 0.9982 / 0.9990 | 0.9305 / 0.9949 | 0.8254 / 0.8167 | 0.8269 / 0.7959 | 56.9 / 53.9 / 5.7 / 1.4 |
| Dev HG002 chr20 ONT R10.4.1 SUP | **CHIASM v1.6.1** | **0.9977** | 0.8303 | **0.8661** | **0.8909** | **3.7** |
| | `Clair3` / `Sniffles2` | 0.9959 | 0.9277 | 0.8548 | 0.8571 | 77.3 / 6.2 |
| Dev HG002 chr20 ONT UL R9.4.1 (44×) | **CHIASM v1.6.1** | **0.9595** | **0.4392** | **0.8125** | **0.8654** | **12.6** |
| | `bcftools` / `Sniffles2` / `cuteSV` | 0.8840 | —‡ | 0.7833 / 0.7805 | 0.8298 / 0.8542 | 52.1 / 22.8 / 5.0 |
| Held-out HG002 chr22 Illumina (59×) | **CHIASM v1.6.1** | 0.9880 | **0.9627** | 0.2137 | 0.8571 | **6.7** |
| | `bcftools` / `FreeBayes` | 0.9886 / 0.9689 | 0.9521 / 0.9053 | — | — | 79.6 / 128.4 |
| Held-out HG002 chr22 PacBio HiFi (43×) | **CHIASM v1.6.1** | **0.9981** | **0.9730** | 0.6806 | **0.9077** | **4.3** |
| | `bcftools` / `Sniffles2` / `cuteSV` | 0.9977 | 0.9199 | 0.7059 / 0.6784 | 0.8788 / 0.8276 | 53.5 / 5.1 / 1.2 |
| Held-out HG002 chr22 ONT UL R9.4.1 (43×) | **CHIASM v1.6.1** | **0.9633** | **0.3977** | **0.7000** | **0.9365** | **14.2** |
| | `bcftools` / `Sniffles2` / `cuteSV` | 0.8825 | —‡ | 0.6897 / 0.5904 | 0.8667 / 0.8163 | 55.0 / 24.4 / 4.8 |
| Held-out HG003 chr20 Illumina (53×) | **CHIASM v1.6.1** | 0.9952 | **0.9732** | — | — | **5.9** |
| | `bcftools` / `FreeBayes` | 0.9953 / 0.9803 | 0.9679 / 0.9156 | — | — | 69.8 / 117.3 |
| Held-out HG003 chr20 PacBio HiFi (48×) | **CHIASM v1.6.1** | **0.9987** | **0.9872** | — | — | **3.7** |
| | `bcftools` | 0.9962 | 0.9464 | — | — | 57.2 |
| Held-out HG003 chr20 ONT UL R9.4.1 (83×) | **CHIASM v1.6.1** | **0.9730** | **0.4776** | — | — | **22.1** |
| | `bcftools` | 0.9157 | —‡ | — | — | 81.2 |

‡ `bcftools -X ont` disables indel calling by default. HG002 chr22 and HG003 chr20 were sealed at v1.0.0 and re-evaluated at each release. On ONT R10.4.1 SUP, CHIASM beats Clair3 on SNP F1 (0.9977 vs 0.9959) and Sniffles2 on SV F1 (0.8661 vs 0.8548) while running 21× faster than Clair3 (3.7 s vs 77.3 s).

### Nulls, stress tests, and VCF contracts

![CHIASM v1.4.0 4-arm paradigm ablation, v1.5.1 active traps, stress tests, and GQ calibration](figures/fig2_paradigm_ablation_and_adversarial.png)

*Ablation, stress, and GQ panels rendered on v1.4.0; Panel B reflects closed-gate `adversarial_suite_v2` (0/10 balanced-strand read-end traps only with global gates closed; see open-gate counts below and in Known issues).*

- **Variant-free & depth-gradient nulls:** 0 / 0 / 0 false positives on Illumina, HiFi, and ONT pure nulls; 0 false positives on a 10×→120× rising-depth null; 0 false homopolymer indels on an open-gate (both SNP and Indel gates open) 8%-slippage homopolymer + near-SNP (`CAC → CCC`) depth-gradient null.
- **100× mosaics and artifact traps:** 0/10 forward-only strand-bias traps on both closed-gate (`adversarial_suite_v2`) and open-gate (0/20 on 50-het open-gate Illumina) fixtures; balanced-strand read-end traps are 0/10 on closed-gate files without real variants (Illumina and HiFi), and once 50 real heterozygous variants open the global gate, 20/20 terminal-2 bp SNP traps on Illumina (0/20 on HiFi) and 19/20 4 bp-from-end 3-bp deletion traps on both Illumina and HiFi.
- **Synthetic stress:** 40× small-variant F1 0.9889 (Illumina), 1.0000 (HiFi), 0.9751 (ONT, up from 0.9518 in v1.5.2); 10× small-variant F1 0.8941 (Illumina), 0.9266 (HiFi), 0.8026 (ONT).
- **Element 30× short-read SVs:** 9/10 called SVs match GIAB pbsv truth (precision 0.900, up from 7/10 at 0.700 in v1.5.2).
- **VCF v4.3 audit across all 15,802,479 WGS records and 173,278 10 Mb GIAB records:** 0 `PL[GT] != 0`, 0 `GQ > floor(QUAL)`, 0 format or bounds violations.
- **Role-swap & multi-size structureless nulls:** 0 / 3,381 differing records on 2 Mb real Illumina under `R1 <-> R2` swap (down from 1,447 in v1.6.0), 0 flipped calls under SNP/indel/SV strand swaps, and 0 / 0 / 0 false calls on paired-overlapping constant-40× structureless pure nulls at 100 kb, 400 kb, and 1.2 Mb.
- **Determinism:** bit-exact (0 differing VCF records) across 1, 3, 4, and 16 threads and OpenMP vs non-OpenMP builds; 0 flipped calls under read-order permutations (3 / 3,381 lines shift QUAL ≤ 0.32 on same-position ties in 2 Mb real Illumina, down from 4 in v1.6.0).

<details><summary>Fixed internal constants</summary>

CHIASM exposes zero dataset-specific tuning knobs or sequencing-platform presets (`is_assembly=True` in `align_to_bam` switches contig-chaining parameters for assemblies vs reads). Error rates, per-contig ploidy, genotype dispersions, homopolymer/STR shift tables, and discordant-pair tail nulls are fitted from the input. Fixed structural constants in `src/chiasm_core/`:

| Component | Fixed constants | Role |
|---|---|---|
| Global E-value gates & read-end BF (`stats.hpp`, `caller.hpp`) | α₀ = 10⁻³; germline QUAL ≥ 13 (lfdr ≤ 0.05); mosaic QUAL ≥ 25 and `ln(N) + ln(1/alpha_0)`; 7 reference-observable indel strata (`nonrep, hp3-5, hp6-8, hp9-12, hp13+, str3-5, str6+`, gated by global indel gate, `pi_cap = 0.25`); scale-marginalized read-end BF (`beta ~ Gamma(0.5, b₀ = 0.1)`, 128-pt Newton-peak quadrature) | Genome-wide FWER, stratified local-FDR, and scale-invariant read-end artifact rejection |
| Calibration & auto-ploidy (`channel.hpp`) | ≤ 16 interior 25 kb windows (5M aligned-base centromere cap); 14 homopolymer buckets (1..12, 13–15, 16+); 3-run flanking context EB shrinkage (`L = 1..5`, prior weights 200/300 reads); 3 STR copy buckets; κ in [2, 5000] (DM) / [8, 5000] (BB); 4-base Beta-Binomial EM ploidy (`CONTIG_BAR = ln(1000)`, site cap `CONTIG_BAR / 2.5`) | Unsupervised error, context, and ploidy calibration |
| Realignment, DBG & streaming (`rle_align.hpp`, `caller.hpp`) | DBG k = 21/31; Pair-HMM gap-extend 0.45, band [10, 128], flank 16 bp; collapsed centromeric satellite guard (`> 8 × max(75, median_depth)`); DM activation ≥ 6 reads; soft Beta-Binomial quadrature with exact analytical tails; out-of-order indexed binary spooler | Micro-assembly, RLE-Forward DP, and bounded-RAM WGS streaming |
| Phasing and SVs (`cavity_phase.hpp`, `sv_flow.hpp`) | BP tol 1e-3, damping 0.5, ≤ 15 sweeps, phase-vote floor abs(h) ≥ 0.15; SV floor 50 bp; split-read cap 50 Mb; support ≥ 3; `log_bf_tot >= 6.5`; multiallelic GQ ≥ 6 | Convergence and SV thresholds |
| Trio calling & alignment (`trio_joint.hpp`, `native_align.hpp`) | De novo prior 1.2 × 10⁻⁸; assembly error floor 10⁻³; SV merge 250 bp / 70%; 64 Mb alignment batches; minimizer k = 19, w = 10; CSI index above 512 Mb | Mendelian prior and bounded-RAM alignment |

</details>

## Limitations

- **ONT long-homopolymer indels:** R10.4.1 SUP indel F1 (0.8303 on 10 Mb, 0.7846 on 3.1 Gb WGS) and R9.4.1 (0.40–0.48) still trail neural callers (`Clair3` 0.9277 on R10.4.1) in ≥10 bp homopolymers where pore signal variance dominates sequence-only alignment features.
- **Illumina long homopolymers & short-read chrX ploidy:** Illumina indel F1 trades 0.03–0.25 pp against v1.5.2 with `-r` (concentrated in ≥13 bp homopolymers; whole-file HG003 without `-r`: 0.9800 → 0.9728) in exchange for +0.61 to +9.09 pp HiFi/ONT indel gains, and short-read X/Y paralogs keep male chrX conservatively diploid on 150 bp Illumina WGS.
- **Extreme-depth islands inside normal-depth genomes:** Regions exceeding `8 × max(75, median_depth)` reads (such as high-copy `chrM` inside a 30–60× WGS BAM) skip local micro-assembly and indel realignment; uniformly deep samples (>75×) scale the bound with `8 × median_depth`.
- **Short-read SVs:** F1 on T2T-Q100 is 0.19–0.21 (10 Mb) / 0.07 (full WGS), limited by repeat-rich insertions longer than 150 bp reads.
- **SV scope:** split-read SVs are intra-chromosomal only (≤ 50 Mb).
- **Utilities:** `convex_rl_deconvolve` and the optional CUDA `batch_log_sfbb_null` kernel are standalone, not part of the main calling loop.

`paper/CHIASM.pdf` reflects an earlier manuscript build; the numbers above are newer.

## Citation

```bibtex
@software{tarashansky2026chiasm,
  author  = {Tarashansky, Alexander},
  title   = {CHIASM: Unified Zero-Tuning Variant and Structural Variant Calling},
  version = {1.6.1},
  year    = {2026},
  url     = {https://github.com/openevidence/chiasm}
}
```

See also [`CITATION.cff`](CITATION.cff).

## License

MIT License — Copyright (c) 2026 Alexander Tarashansky, OpenEvidence. See [`LICENSE`](LICENSE).
