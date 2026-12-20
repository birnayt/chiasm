# Changelog

## v1.6.1 (2026-12-20)

Surgical correctness patch fixing overlapping paired-end mate deduplication (PR #2 `a8c7daa` + STEP 1A pileup `BAM_FREAD2` skip) and asymmetric strand rounding:

- **Evidence-based overlapping-mate deduplication across SNPs and indels (`src/chiasm_core/caller.hpp`):** Replaced the `BAM_FREAD2` overlap discard in STEP 1A, the `is_read2`-before-`mapq` tie-break ladder in STEP 1B, and the R1-over-R2 skip in STEP 1C with symmetric per-molecule evidence selection (aligned unclipped status -> mapping quality -> local base quality). Tied equal-evidence FR mates conserve exact molecule counts (`s0 + s1 == u0 + u1 + t`, zero phantom `+1` reads); disagreeing aligned mates (including indel-vs-REF and deletion-vs-base conflicts) are omitted as conflicting observations with no fixed mate order. Reduces `R1 <-> R2` flag-swap differences on 2 Mb real GIAB Illumina data from `1,447 / 3,381` records to **`0 / 3,381`**, fixes the `R1 MAPQ=1 / R2 MAPQ=60` dropped-call bug for both SNPs and indels (`QUAL 111.1` / `89.1`, `DP 14`, `AD 7,7` identical in both orders), and lifts sealed `HG003` Illumina SNP (`0.9951 -> 0.9952`) and whole-file indel (`0.9726 -> 0.9728`) alongside a 2-record shift on `dev_chr20` Illumina indel (`0.9760 -> 0.9756`, `-0.04 pp`) where unbiased overlapping-mate scoring shifts two loci (`chr20:19858123 T>TA` and `chr20:11980974 G>GTT`).
- **Strand-symmetric support rounding (`src/chiasm_core/sv_flow.hpp`, `src/chiasm_core/caller.hpp`):** Forward and reverse MAPQ-weighted support counts round symmetrically instead of rounding strand 0 first and assigning `tot - s0` to strand 1, with odd unstranded PE SV counts balanced against the smaller breakpoint strand (verified bit-identical under full strand swap; 0 SV F1/GT changes across all 7 GIAB SV benchmarks).
- **Version header & wheel CI consistency (`src/chiasm_core/chiasm_version.hpp`, `.github/workflows/publish.yml`):** Unified `##source=CHIASM-v1.6.1`, `##source=CHIASM-TrioJoint-v1.6.1`, and `@PG VN:1.6.1` under one `CHIASM_VERSION` constant and updated wheel smoke tests to compare `chiasm.__version__` against `importlib.metadata.version('chiasm')`.
- **Regression & null-class tests (`tests/test_v161_mate_and_strand_symmetry.py`):** Added 9 tests (`53/53` passing under `pytest -W error`) covering SNP & indel mismatched MAPQ/BQ in both orders, equal-evidence tied-FR molecule conservation sweeps, `0`/`4`/`20`-REF disagreeing mates, `R1 <-> R2` and strand-swap invariance, strand-swapped fractional-MAPQ SVs, VCF `##source` header, and 3-size paired-overlapping constant-40× structureless pure nulls (`100 kb`, `400 kb`, `1.2 Mb` -> `0/0/0`).
- **Open constant-sensitivity ledger (`KEPT_CLIFFS.md`):** 3 open items remain (`SITE_CAP = CONTIG_BAR / 2.5` in `channel.hpp`, `STEP1C_FLANK = 16` in `caller.hpp`, and `STEP1C_CORE_PAD = 6` in `caller.hpp`).

## v1.6.0 — 2026-12-20

### Full 3.1 Gb WGS & Bounded-RAM Streaming
- **Out-of-order indexed binary candidate spooling (`caller.hpp`):** replaced in-memory whole-genome candidate buffering with a single OpenMP parallel region that spools completed chunks immediately to an indexed temporary file (recording `chunk_offsets[ci]`), reading back in deterministic genomic order during Pass 2 while holding only 8-byte `log_bf_net` scalars in RAM.
- **Single-sweep micro-assembly & depth-relative collapsed-satellite bounds (`caller.hpp`, `channel.hpp`):** converted STEP 1B-ASM from per-clip random alignment seeks to a single linear sweep, added read-order-invariant `> 8 × max(75, median_depth)` collapsed centromeric satellite pileup bounds and a 5M aligned-base Pass-0 window cap, and added explicit output VCF write-error checking (`ofs.flush()`).
- **Full 3.1 Gb HG002 GRCh38 WGS benchmarks (32 CPU threads, zero GPU, zero platform or sex flags, 100% VCF v4.3 audit across all 15,802,479 emitted records):**
  - PacBio HiFi Revio 48×: 14.4 min, 9.12 GB peak RSS, SNP F1 0.9972, Indel F1 0.9748, SV F1 0.7856 (GT 0.8822), 100% male chrX/chrY haploid auto-ploidy, 0/5,406,404 VCF v4.3 violations.
  - ONT R10.4.1 SUP (CRAM): 21.4 min, 16.31 GB peak RSS, SNP F1 0.9937, Indel F1 0.7846, SV F1 0.7928 (GT 0.8744), 100% male chrX/chrY haploid auto-ploidy, 0/5,390,030 VCF v4.3 violations.
  - Illumina 60×: 15.8 min, 5.91 GB peak RSS, SNP F1 0.9926, Indel F1 0.9441, SV F1 0.0734 (GT 0.8051), chrY 100% haploid (chrX conservatively diploid due to short-read X/Y paralogs), 0/5,006,045 VCF v4.3 violations.

### Indel, Homopolymer, STR & Auto-Ploidy Physics
- **RLE Pair-HMM & local SNP competition (`rle_align.hpp`, `caller.hpp`):** added middle/edge substitution-merge and edge split transitions, exact right-censored survival probabilities `emit_rl_ge` at semi-global clipped boundaries, and symmetric local SNP competitors (`h_snp` / `h_alt1_snp`) eliminating near-SNP homopolymer deletion artifacts (`CAC -> CCC`).
- **7-state Bayesian model-averaged homopolymer & soft Pair-HMM scoring (`stats.hpp`, `channel.hpp`):** expanded Pass-0 to 14 homopolymer buckets with paired-strand Dirichlet-Multinomial shifted-genotype EM (robust modal-0 bucket initialization, Watson-Crick complement pooling), 3-run flanking context `(L, B, R)` Empirical-Bayes shrinkage (`L = 1..5`), empirical STR (`unit = 2..4`) error/dispersion calibration, reference-observable 7-stratum Empirical-Bayes indel gating (`pi_cap = 0.25`), exact observed-haplotype-mean `ph_pbar` normalization in `soft_delta_ph` (`E_0[BF] = 1` under arbitrary haplotype depth skew), and exact analytical tails in `log_soft_betabinom`.
- **10 Mb GIAB results:** ONT R10.4.1 SUP dev Indel F1 0.7730 → 0.8303 (+5.73 pp, SNP 0.9977 beating Clair3 0.9959, SV 0.8661 / GT 0.8909 beating Sniffles2 0.8548 / 0.8571, 4.2 s vs 77.3 s); ONT R9.4.1 Indel F1 dev 0.3938 → 0.4392 (+4.54 pp, precision 0.5712 → 0.8234), sealed chr22 0.3466 → 0.3977 (+5.11 pp), sealed HG003 0.3867 → 0.4776 (+9.09 pp); PacBio HiFi Indel F1 dev 0.9680 → 0.9787 (+1.07 pp), sealed chr22 0.9425 → 0.9730 (+3.05 pp, SV 0.6701 → 0.6806), sealed HG003 0.9811 → 0.9872 (+0.61 pp); Element 30× short-read SV precision 7/10 (0.700) → 9/10 (0.900); 40× ONT stress 0.9518 → 0.9751; 10× stress 0.8941 (Ill), 0.9266 (HiFi), 0.8026 (ONT).
- **Trade-offs vs v1.5.2:** Illumina indel F1 trades 0.03–0.25 pp across splits with `-r` (dev 0.9763 → 0.9760, chr22 0.9637 → 0.9627, HG003 0.9757 → 0.9732; whole-file HG003 without `-r` 0.9800 → 0.9726, concentrated in ≥13 bp homopolymers), dev ONT R9.4.1 SNP F1 0.9602 → 0.9595, and 10 Mb like-for-like 16-thread wall time rises +5% to +24% (+0.5 to +2.3 s) while median peak RSS drops on 3/4 dev platforms (Illumina, ONT R9, ONT R10; HiFi +4 MB).
- **Unbiased 4-base Beta-Binomial EM auto-ploidy (`channel.hpp`):** replaced fixed depth/VAF thresholds (`dp >= 12`, `0.30..0.70`, `>= 4` hets) with a joint 4-base Beta-Binomial EM resolving 6× diploid and 10%-error noisy haploid/diploid regimes while staying immune to isolated collapsed paralogs. Constant-cliff ledger: 0 prior v1.5.2 cliffs remain (1/1 resolved); 3 open constant-sensitivity items are tracked for v1.7.0 (`SITE_CAP = CONTIG_BAR / 2.5`, Empirical-Bayes stratum prior cap `0.25` binding on WGS `hp13+`/`str6+`, and the 16-window Pass-0 calibration count).
- **Portable non-OpenMP builds & packaging:** include-guarded `#ifdef _OPENMP` fallbacks across `caller.hpp`, `native_align.hpp`, and `trio_joint.hpp` (`0` warnings on both `main.cpp` and `bindings.cpp` with or without `-fopenmp`), dynamic `importlib.metadata` `__version__`, and expanded regression test suite (44 tests including low-depth/noisy EM auto-ploidy, depth-gradient null, open-gate repeat-slippage null with both SNP and Indel gates open, and read-order shuffle invariance).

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
