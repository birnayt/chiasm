# Changelog

All notable changes to CHIASM. Numbers come from the README and release notes of each version.

## v1.5.2 — 2026-12-18

- Weighted STEP 1B indels and SV clusters by continuous `1 - 10^(-MAPQ/10)` probability with `is_read2` R1-first paired-end tie-breaking (#2, @birnayt).
- Deduplicated overlapping paired-end `BAM_FREAD2` mates in STEP 1C indel realignment matching STEP 1A (#3, @birnayt).
- Hardened STEP 1C mate deduplication edge cases (malformed `R1|R2` flags, contig start `pos == 0`, left-soft-clipped R1 alignment start; #4, @birnayt).

## v1.5.1 — 2026-12-17

- **Scale-marginalized two-sample read-end artifact Bayes factor (`stats.hpp`, `caller.hpp`):** Replaced the Gaussian z-score read-end penalty with an exact two-sample Bayes factor integrating out the unknown locus read-position scale analytically (`d + 0.5 ~ Exp(beta * lambda)` for alt reads vs `Exp(lambda)` for reference reads under a scale-invariant `1/lambda` prior, `beta ~ Gamma(0.5, b0 = 0.1)`, evaluated via 128-point zero-allocation Newton-peak quadrature).
  - Eliminates all balanced-strand read-end artifact false positives on the verified 20-active-trap 100× suite (`adversarial_suite_v2`: `10/10 → 0/10` Illumina, `7/10 → 0/10` HiFi; `0/10` strand-bias on both; `0/20` total per platform).
  - Exact zero penalty when `m_ref = 0` (hom-alt variants) or when reference and alternate reads share read-end proximity (preserving `d = 0, 1, 3` amplicon and contig-edge het/hom SNPs at depths up to `2000×`).
  - Zero regressions across all 9 GIAB datasets (`24/24` SNP/indel/SV F1 cells non-regressing; ONT SNP F1 rises on all three splits: `dev` `0.9596 → 0.9602`, `chr22` `0.9618 → 0.9634`, `HG003` `0.9720 → 0.9721`; `chr22` Illumina SNP `0.9879 → 0.9880`), `10×`/`40×` stress suites (`10×` Illumina `0.8876`), `0/0/0` pure nulls, and identical 100× mosaic recall.
- **Proband-only haploid `call_trio_joint` fix (`#1`, `trio_joint.hpp`):** Emits haploid `GT` (`1`/`0`) without `PS` on `ploidy = 1` contigs in proband-only mode, and excludes haploid reference SVs (`GT = 0`) from SV suppression in duo/trio mode.
- Updated `figures/fig2_paradigm_ablation_and_adversarial.{png,pdf}` Panel B footnote to match `adversarial_suite_v2`.

## v1.5.0 — 2026-12-17

### Gains

- **ONT R9.4.1, all three splits:** dev chr20 SNP 0.9589 → 0.9596, indel 0.3845 → 0.3933 (+0.88 pp), SV 0.8000 → 0.8062 (+0.62 pp), GT 0.8600 → 0.8654. Held-out chr22 SNP 0.9549 → 0.9618 (+0.69 pp), indel 0.3393 → 0.3466 (+0.73 pp), SV 0.6742 → 0.6961 (+2.19 pp, passing Sniffles2 at 0.6897). Held-out HG003 SNP 0.9714 → 0.9720, indel 0.3808 → 0.3867 (+0.59 pp).
- **Held-out chr22 HiFi SV:** 0.6632 → 0.6701 (+0.69 pp), GT 0.9062 → 0.9077.
- **Illumina indels:** 30× HG002 chr20 0.9540 → 0.9569 (+0.29 pp; 16–49 bp indel false negatives 16 → 9), SNP 0.9932 → 0.9933; 61× dev indel 0.9753 → 0.9763 (+0.10 pp).
- **Held-out chr22 SNP GQ calibration** (bins 0–20 to 80–100): the HiFi mid-range inversion is resolved (v1.4.0: 100.0% → 100.0% → 92.5% → 96.2% → 99.9%; v1.5.0: 71.4% → 86.0% → 100.0% → 99.9% → 99.9%). ONT 80.6% → 94.3% → 99.6% → 99.9% → 99.8%; Illumina 65.0% → 82.7% → 94.3% → 96.9% → 99.3%.
- **Runtime (corrected):** Back-to-back timing on an idle 32-core host (`-t 16`) shows v1.5.0 is 10–30% slower than v1.4.0 (HG003 83× ONT 18.5 s → 22.2 s page-cache evicted; 18.2 s → 21.9 s warm). An earlier line claiming 48.70 s → 24.88 s compared against a loaded/cold-volume v1.4.0 run and has been removed.
- **Stress:** 40× ONT small-variant F1 0.9086 → 0.9518 (+4.32 pp); 10× Illumina 0.8810 → 0.8876 (+0.66 pp).

### Method changes

- Semi-global run-length Pair-HMM with adaptive band [10, 128], exact 1-bp run-length split/merge transitions, and 7-state Dirichlet-Multinomial homopolymer scoring.
- Exact conditional haplotype-split likelihood in phasing (no marginal double-counting), with an integrated Jeffreys Beta(0.5, 0.5) mosaic marginal and adaptive quadrature at deep coverage.
- Deterministic k-mer Jaccard medoid insertion consensus and oriented reverse-strand split-read insertion extraction.

### Fixes

- Realigned read-support sets are synchronized into phasing.
- Split-read SV guard raised from 300 kb to 50 Mb.
- Per-contig ploidy now reaches SV scoring and haploid PL output.
- Mother–son chrX and father–son chrY duo genotype posteriors skip the absent parent's prior (duo inheritance labels unchanged).
- Base-level alignment-score MAPQ on long segmental duplications; trio multiallelic PL arguments.

### Trade-offs

- Removing marginal double-counting (and switching to raw posterior soft counts) reduced marginal 1-bp homopolymer recall on HiFi (dev indel 0.9725 → 0.9680, chr22 0.9527 → 0.9425, HG003 0.9837 → 0.9811) and slightly on Illumina (chr22 0.9664 → 0.9637, HG003 0.9760 → 0.9757).
- Held-out chr22 ONT SV GT concordance 0.9500 → 0.9365; 40× Illumina stress F1 0.9944 → 0.9889; 10× HiFi stress 0.9205 → 0.9174.
- On the 40× Illumina stress set, 3 partial-length short-read INS calls count as false positives under a strict ≥ 0.5 reciprocal-size rule (0 false SVs when matched by position); 40× HiFi has 3 and ONT 2, as in v1.4.0.

### Tried and not adopted

- Full-spectrum 4-component Beta-Binomial EM in calibration: ONT indel F1 rose to 0.4227, but long-homopolymer dispersion collapsed on HiFi and Illumina, so `k_het_emp` / `k_hom_emp` stay clamped at 250/150 on clean dev data.
- Truncated-normal paired-end SV ascertainment: Illumina SV GT reached 1.0000 and ONT 0.9020, but dev Illumina SV F1 fell 0.1928 → 0.1519 and Element 30× precision 0.700 → 0.636.
- 150 bp net-indel VNTR merging: dev HiFi SV F1 fell 0.8730 → 0.8413.

23/23 tests pass; ASan and UBSan clean.

## v1.4.0 — 2026-12-17

- Replaced the remaining thresholded phasing, MAPQ, read-end, multiallelic, mosaic, and paired-end ladders with exact phased likelihoods and sample-fitted dispersions.
- **Indel F1:** dev chr20 Illumina 0.9700 → 0.9753, HiFi 0.9637 → 0.9725, ONT 0.3786 → 0.3845; chr22 HiFi 0.9258 → 0.9527 (+2.69 pp), ONT 0.3311 → 0.3393; HG003 Illumina 0.9714 → 0.9760, HiFi 0.9650 → 0.9837 (+1.87 pp), ONT 0.3743 → 0.3808. 30× Illumina 0.9426 → 0.9540.
- **SVs:** Element 30× precision held at 0.700 (7/10); dev Illumina 0.1905 → 0.1928; dev ONT 0.8000; chr22 ONT 0.6596 → 0.6742.
- **Scale:** streaming alignment of 240 Mb of reads now peaks at 295 MB instead of 970 MB (flat in depth, ≤ 64 open files), ONT 4%-error MAPQ 33 → 60, and exact 12 Mb contig alignment.
- Covered-base auto-ploidy (0 false Mendelian violations on male chrX/chrY), RNA-seq splice guard (0 false DEL SVs), strand-balanced overlapping-mate dedup, and Bayesian de novo calling tolerant of parental error reads.
- **Trade-offs vs v1.3.0:** chr22 Illumina indel 0.9666 → 0.9664 and SV 0.2154 → 0.2137; chr22 HiFi SV 0.6736 → 0.6632; chr22 ONT SNP 0.9592 → 0.9549; 10× Illumina stress 0.8836 → 0.8810; 40× stress 1.0000 → 0.9944 (Illumina) and 0.9292 → 0.9086 (ONT); 100× Illumina 10% mosaic recall 4/5 → 2/5; 10 Mbp wall time rose (7.28–8.07 s Illumina, 4.80–5.65 s HiFi, 15.19–48.70 s ONT).

## v1.3.0 — 2026-12-16

- Built-in C++20/OpenMP minimizer-chaining alignment (`align_to_bam`, `align_batch_to_bam`), with no external `minimap2` or `samtools`.
- Unified 36-state trio, 12-state duo, and proband-only Mendelian joint calling (`call_trio_joint`) with BGZF-compressed, tabix-indexed phased family VCFs.
- Bit-exact (0 diffs) across all 167,802 single-sample records vs v1.2.1. 12/12 tests pass.

## v1.2.1 — 2026-12-16

- Statically linked `htslib` 1.21 in 16 prebuilt Linux and macOS wheels.
- Discordant paired-end SV null calibration: Element 30× SV precision 0.250 → 0.700 (keeping 7/7 true positives); GIAB Illumina SV precision 0.267 → 0.533 (chr20) and 0.181 → 0.519 (chr22).

## v1.2.0 — 2026-12-16

- 5.5–6.1× faster ONT and 1.6–1.8× faster HiFi via lgamma lookup, early rejection, flat indel aggregation, zero-malloc banded Pair-HMM, and CIGAR checkpointing.
- Base-stratified homopolymer dispersion, continuous BQ + MAPQ likelihoods, compound multi-indel realignment, and class-stratified E-gates. ONT indel precision 0.390 → 0.562.

## v1.1.0 — 2026-12-16

- First release: one switch-free SNP, indel, and SV calling equation across Illumina, PacBio HiFi, and ONT (C++20/OpenMP + `htslib`), with 0/161,045 VCF/PL/GQ violations.
