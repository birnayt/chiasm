# CHIASM

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](https://github.com/openevidence/chiasm/blob/main/paper/CHIASM.pdf)

**v1.5.2** · Unified, zero-tuning SNP, indel, mosaic, structural variant, and Mendelian trio calling across Illumina, PacBio HiFi, and Oxford Nanopore reads — with zero sequencing-platform flags.

https://github.com/user-attachments/assets/c9483b35-04da-4ba7-bdba-04c5ec875510

CHIASM replaces multi-tool pipelines (`bcftools`, `FreeBayes`, `Sniffles2`, `cuteSV`) with one native C++20/OpenMP streaming engine for BAM and CRAM. It learns error physics, per-contig ploidy, and genotype dispersion from the alignments, then emits read-phased SNPs, indels (1–49 bp), subclonal mosaics, and structural variants (DEL, INS, INV, DUP ≥ 50 bp) in VCF v4.3.

## What's new in v1.5.1

- **Scale-marginalized read-end Bayes factor:** integrates out the locus read-position scale analytically, cutting balanced-strand 1–3 bp read-end traps to 0/10 on both Illumina and HiFi (0/20 total traps per platform).
- **Amplicon and edge preservation:** imposes zero penalty on homozygous or edge-aligned variants where alt and reference reads share read-end proximity (d = 0..3, up to 2000× depth).
- **ONT SNP gains, zero regressions:** lifts ONT SNP F1 on every GIAB split (chr22 0.9618 → 0.9634, dev 0.9596 → 0.9602, HG003 0.9720 → 0.9721) and chr22 Illumina SNP (0.9879 → 0.9880), with zero regressions across all 9 GIAB or 10×/40× stress sets.
- **Proband-only haploid `call_trio_joint` fix (#1):** hemizygous `ploidy = 1` contigs emit haploid `GT` (`1`/`0`) without `PS` in proband-only mode, and haploid reference SVs (`GT = 0`) are excluded from SV suppression in duo/trio mode.

Full release history: [CHANGELOG.md](CHANGELOG.md).

<details><summary>Earlier v1.5.0 highlights</summary>

### What's new in v1.5.0

- **Sharper realignment:** a semi-global run-length Pair-HMM and homopolymer Dirichlet-Multinomial scoring raise ONT indel F1 on every split (dev chr20 0.3845 → 0.3933).
- **Exact phased likelihood:** removes double-counting and fixes the held-out chr22 HiFi mid-range GQ inversion.
- **Better insertions:** medoid insertion consensus lifts held-out chr22 ONT SV F1 from 0.6742 to 0.6961, passing Sniffles2 (0.6897).
- **Runtime note (vs v1.4.0):** Timed back-to-back on an idle 32-core host (`-t 16`), v1.5.0/v1.5.1 run 10–30% slower than v1.4.0 (e.g., HG003 83× ONT 18.5 s → 22.2 s cold page cache; 18.2 s → 21.9 s warm; the 24.88 s table value is an earlier single-run measurement).
- **Trade-off:** marginal 1-bp homopolymer recall on HiFi dips slightly (dev indel F1 0.9725 → 0.9680).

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

1. **Self-calibration.** From sampled interior windows, CHIASM fits base-quality recalibration, strand-specific overdispersion, homopolymer indel error, genotype dispersions, paired-end geometry, and per-contig ploidy (auto-detecting hemizygous chrX/chrY with no contig-name rules).
2. **One evidence pass.** A single streaming pass collects pileups, 1–49 bp indels, split reads, discordant pairs, soft clips, and depth. Local de Bruijn micro-assembly proposes candidates, and a run-length Pair-HMM realigns every read against them.
3. **Phasing.** Belief propagation on a read–locus graph phases variants, and genotypes are scored with an exact conditional haplotype-split likelihood plus a Jeffreys prior for mosaics.
4. **Calling.** Bayes factors pass a genome-wide E-value gate (α₀ = 10⁻³), then Empirical-Bayes local FDR, then strict VCF v4.3 output.

Two extras ship in the same engine: a bounded-RAM minimizer aligner (`chiasm.align_to_bam`) and a 36-state Mendelian trio caller (`chiasm.call_trio_joint`) that labels each variant PATERNAL, MATERNAL, BOTH, DE_NOVO, MENDELIAN_VIOLATION, or UNTRANSMITTED.

## Benchmarks

![CHIASM v1.4.0 reference benchmark plate across Illumina, PacBio HiFi, and Oxford Nanopore (see table below for latest v1.5.1 metrics)](figures/fig1_giab_unified_benchmark.png)

*Plate rendered on v1.4.0; the table below has the current v1.5.1 numbers (v1.5.0 wall-clock timings on cold cache).*

Every run is one identical command (`chiasm call -b in.bam -f ref.fa -r <region> -o out.vcf -t 16`) on 10 Mbp GIAB slices of GRCh38. Small variants are scored with `rtg vcfeval` against GIAB v4.2.1; SVs with `truvari bench` against GIAB T2T-Q100 v0.9. Comparators: `bcftools` 1.25 (with its `-X pacbio-ccs` / `-X ont` presets), `FreeBayes` v1.0.2, `Sniffles2` 2.8.1, `cuteSV` 2.1.4.

| Split | Platform | Caller | SNP F1 | Indel F1 | SV F1 | SV GT conc. | Time (s) |
|---|---|---|---:|---:|---:|---:|---:|
| **Dev HG002 chr20** | Illumina (61×) | **CHIASM** | **0.9956** | **0.9763** | 0.1928 | 0.8750 | **12.00** |
| | | `bcftools` / `FreeBayes` | **0.9956** / 0.9809 | 0.9600 / 0.9285 | — | — | 78.5 / 129.2 |
|  | PacBio HiFi (50×) | **CHIASM** | **0.9990** | **0.9680** | **0.8730** | **0.8545** | **6.49** |
| | | `bcftools` / `Sniffles2` / `cuteSV` | 0.9982 | 0.9305 | 0.8254 / 0.8167 | 0.8269 / 0.7959 | 56.9 / 5.7 / 1.4 |
|  | ONT UL R9.4.1 (44×) | **CHIASM** | **0.9602** | **0.3933** | **0.8062** | **0.8654** | **20.53** |
| | | `bcftools` / `Sniffles2` / `cuteSV` | 0.8840 | —‡ | 0.7833 / 0.7805 | 0.8298 / 0.8542 | 52.1 / 22.8 / 5.0 |
| **Held-out HG002 chr22** | Illumina (59×) | **CHIASM** | 0.9880 | **0.9637** | 0.2137 | 0.8571 | **6.81** |
| | | `bcftools` / `FreeBayes` | **0.9886** / 0.9689 | 0.9521 / 0.9053 | — | — | 79.6 / 128.4 |
|  | PacBio HiFi (43×) | **CHIASM** | **0.9982** | **0.9425** | 0.6701 | **0.9077** | **4.64** |
| | | `bcftools` / `Sniffles2` / `cuteSV` | 0.9977 | 0.9199 | **0.7059** / 0.6784 | 0.8788 / 0.8276 | 53.5 / 5.1 / 1.2 |
|  | ONT UL R9.4.1 (43×) | **CHIASM** | **0.9634** | **0.3466** | **0.6961** | **0.9365** | **15.12** |
| | | `bcftools` / `Sniffles2` / `cuteSV` | 0.8825 | —‡ | 0.6897 / 0.5904 | 0.8667 / 0.8163 | 55.0 / 24.4 / 4.8 |
| **Held-out HG003 chr20** | Illumina (53×) | **CHIASM** | 0.9951 | **0.9757** | — | — | **6.38** |
| | | `bcftools` / `FreeBayes` | **0.9953** / 0.9803 | 0.9679 / 0.9156 | — | — | 69.8 / 117.3 |
|  | PacBio HiFi (48×) | **CHIASM** | **0.9987** | **0.9811** | — | — | **4.30** |
| | | `bcftools` | 0.9962 | 0.9464 | — | — | 57.2 |
|  | ONT UL R9.4.1 (83×) | **CHIASM** | **0.9721** | **0.3867** | — | — | **24.88** |
| | | `bcftools` | 0.9157 | —‡ | — | — | 81.2 |

‡ `bcftools -X ont` disables indel calling by default. Times are single-run, cold-cache wall-clock seconds (CHIASM, `Sniffles2`, and `cuteSV` at 16 threads; `bcftools` and `FreeBayes` single-threaded). HG002 chr22 and HG003 chr20 were sealed at v1.0.0 and re-evaluated at each release.

- **Speed vs single-threaded `bcftools`:** 6.5–11.7× faster on Illumina, 8.8–13.3× on HiFi, and 2.5–3.6× on ONT.
- **Warm-cache dev chr20 (peak RSS):** Illumina 5.61 s (900 MB), HiFi 3.47 s (793 MB), ONT 12.35 s (2.97 GB).
- **GQ calibration (held-out chr22 SNPs, GQ bins 0–20 to 80–100):** HiFi 71.4% → 86.0% → 100.0% → 99.9% → 99.9%; ONT 79.7% → 94.0% → 99.5% → 100.0% → 99.8%; Illumina 68.4% → 82.7% → 94.3% → 96.9% → 99.3%.

### Nulls, stress tests, and VCF contracts

![CHIASM v1.4.0 4-arm paradigm ablation, v1.5.1 active traps, stress tests, and GQ calibration](figures/fig2_paradigm_ablation_and_adversarial.png)

*Ablation, stress, and GQ panels rendered on v1.4.0; Panel B artifact-trap footnote updated for v1.5.1 on `adversarial_suite_v2`.*

- **Variant-free nulls:** 0 / 0 / 0 false positives on Illumina, HiFi, and ONT.
- **100× mosaics and artifact traps (`adversarial_suite_v2`, 20 verified active traps with 13–28 Q35 alt reads each):** 0/10 forward-only strand-bias and 0/10 balanced-strand read-end (1–3 bp from read ends) false positives on both Illumina and HiFi (0/20 total per platform); mosaics: 5/5 recalled at 15% on both platforms, 4/5 phased HiFi at 5%.
- **40× synthetic stress:** small-variant F1 0.9889 (Illumina), 1.0000 (HiFi), 0.9518 (ONT); 0 false SVs on all three 10× platforms.
- **Element 30× short-read SVs:** 7/10 recalled at precision 0.700.
- **VCF v4.3 audit of all 157,427 GIAB records:** 0 `PL[GT] != 0`, 0 `GQ > floor(QUAL)`, 0 format or bounds violations.
- **Determinism:** bit-exact across 1, 4, and 16 threads, read-order permutations, and read names.

<details><summary>Fixed internal constants</summary>

CHIASM exposes zero dataset-specific tuning knobs or sequencing-platform presets (`is_assembly=True` in `align_to_bam` switches contig-chaining parameters for assemblies vs reads). Error rates, per-contig ploidy, genotype dispersions (`k_het_emp`, `k_hom_emp`), and discordant-pair tail nulls are fitted from the input. Fixed structural constants in `src/chiasm_core/`:

| Component | Fixed constants | Role |
|---|---|---|
| Global E-value gates & read-end BF (`stats.hpp`, `caller.hpp`) | α₀ = 10⁻³; germline QUAL ≥ 13 (lfdr ≤ 0.05); mosaic QUAL ≥ 25 and `ln(N) + ln(1/alpha_0)`; scale-marginalized read-end BF (`k ≥ 4`, `m ≥ 1`, `d + 0.5`, alt distance capped at `3 × R/m`, `beta ~ Gamma(0.5, b₀ = 0.1)`, 128-pt Newton-peak quadrature) | Genome-wide FWER, local-FDR, and scale-invariant read-end artifact rejection |
| Calibration (`channel.hpp`) | ≤ 16 interior 25 kb windows; 8 homopolymer buckets (1..10+); κ in [8, 5000]; `k_het` in [18, 250]; `k_hom` in [12, 150]; ploidy: 8 × 4 kb depth ratio < 0.72 plus a 4 × 8 kb het guard (dp ≥ 12, VAF 0.30–0.70 het / ≥ 0.85 hom, ≥ 4 hets and ≥ 25% of variant sites) | Sampling, regularization, hemizygous detection |
| Realignment and DBG (`rle_align.hpp`, `caller.hpp`) | DBG k = 21/31 (min k-mer count 2, min slice 25 bp, slice cap 380 bp, clip pads 55/+20/+12 bp, NW scores +2/−4/−6/−1, ≤ 3 indels per path); Pair-HMM gap-extend 0.45; band [10, 128]; window flank 16 bp; `CigarIndex` stride 16; homopolymer realignment gate 2.0 (vs 4.5); DM activation at ≥ 6 reads; DM strand-artifact κ = 3.5; `p_rl_base` prior 20 reads; medoid k = 7/9 (cap 64 reads) | Micro-assembly, RLE-Forward DP, consensus |
| Phasing and SVs (`cavity_phase.hpp`, `sv_flow.hpp`) | BP tol 1e-3, damping 0.5, ≤ 15 sweeps, phase-vote floor abs(h) ≥ 0.15; SV floor 50 bp; split-read cap 50 Mb; support ≥ 3; `log_bf_tot >= 6.5`; multiallelic GQ ≥ 6 | Convergence and SV thresholds |
| Trio calling (`trio_joint.hpp`) | De novo prior 1.2 × 10⁻⁸ (default); assembly error floor 10⁻³; SV merge 250 bp / 70% | Mendelian prior and SV deduplication |
| Streaming alignment (`native_align.hpp`) | 64 Mb batches; ≤ 64 merge fan-in; 1M minimizer thinning cap; minimizer k = 19, w = 10; CSI index above 512 Mb | Bounded-RAM external sort and seeding |

</details>

## Limitations

- **Whole-genome scale:** candidate summaries are held in memory until VCF output; full 3.1 Gb 30–50× WGS benchmarks against GATK HaplotypeCaller, DeepVariant, Clair3, and Manta (including ONT R10.4.1) are ongoing.
- **Short-read SVs:** F1 on T2T-Q100 is 0.19–0.21, limited by repeat-rich insertions longer than 150 bp reads.
- **Legacy ONT indels:** R9.4.1 indel F1 is 34–38% (`bcftools`: 0%), below deep-learning callers on R10.4.1.
- **SV scope:** split-read SVs are intra-chromosomal only (≤ 50 Mb).
- **Utilities:** `convex_rl_deconvolve` and the optional CUDA `batch_log_sfbb_null` kernel are standalone, not part of the main calling loop.

`paper/CHIASM.pdf` reflects an earlier manuscript build; the numbers above are newer.

## Citation

```bibtex
@software{tarashansky2026chiasm,
  author  = {Tarashansky, Alexander},
  title   = {CHIASM: Unified Zero-Tuning Variant and Structural Variant Calling},
  version = {1.5.1},
  year    = {2026},
  url     = {https://github.com/openevidence/chiasm}
}
```

See also [`CITATION.cff`](CITATION.cff).

## License

MIT License — Copyright (c) 2026 Alexander Tarashansky, OpenEvidence. See [`LICENSE`](LICENSE).
