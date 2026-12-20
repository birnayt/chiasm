"""CHIASM: Unified zero-tuning variant, structural variant, native lift, and joint trio calling."""
from __future__ import annotations

from typing import Sequence, Tuple

from ._core import (
    AlignStats,
    AlleleScore,
    ChannelModel,
    TrioJointSummary,
    calibrate_channel,
    convex_rl_deconvolve,
    log_betabinom,
    log_sfbb_null,
    native_align,
    native_align_batch,
    rle_forward_loglik,
    run_call,
    run_trio_joint,
    score_locus,
)
from .cuda_backend import batch_log_sfbb_null, cuda_available

try:
    from importlib.metadata import version as _pkg_version
    __version__ = _pkg_version("chiasm")
except Exception:
    __version__ = "1.6.1"

__all__ = [
    "__version__",
    "AlignStats",
    "AlleleScore",
    "ChannelModel",
    "TrioJointSummary",
    "align_to_bam",
    "align_batch_to_bam",
    "call_variants",
    "call_trio_joint",
    "calibrate_channel",
    "convex_rl_deconvolve",
    "log_betabinom",
    "log_sfbb_null",
    "rle_forward_loglik",
    "score_locus",
    "batch_log_sfbb_null",
    "cuda_available",
]


def align_to_bam(
    ref_path: str,
    query_path: str,
    out_bam: str,
    *,
    sample_name: str = "SAMPLE",
    hp_tag: int = 0,
    is_assembly: bool = False,
    threads: int = 8,
) -> AlignStats:
    """Lift unaligned FASTQ/FASTA/uBAM reads or assembled haplotypes directly to sorted indexed BAM."""
    return native_align(
        ref_fasta=str(ref_path),
        query_path=str(query_path),
        out_bam=str(out_bam),
        sample_name=str(sample_name),
        hp_tag=int(hp_tag),
        is_assembly=bool(is_assembly),
        threads=int(threads),
    )


def align_batch_to_bam(
    ref_path: str,
    jobs: Sequence[Tuple[str, str, str, int, bool]],
    *,
    threads: int = 8,
) -> list[AlignStats]:
    """Lift multiple FASTQ/FASTA/uBAM inputs to sorted indexed BAMs sharing one reference index."""
    return native_align_batch(
        ref_fasta=str(ref_path),
        jobs=[(str(q), str(b), str(s), int(hp), bool(is_asm)) for q, b, s, hp, is_asm in jobs],
        threads=int(threads),
    )


def call_variants(
    bam_path: str,
    ref_path: str,
    out_vcf: str,
    *,
    region: str = "",
    sample_name: str = "SAMPLE",
    threads: int = 4,
    paradigm: str = "unified",
    verbose: bool = False,
) -> int:
    """Call SNPs, indels, mosaic variants, and structural variants (DEL, INS, INV, DUP) into VCF v4.3."""
    return run_call(
        bam_path=str(bam_path),
        ref_path=str(ref_path),
        out_vcf=str(out_vcf),
        region=str(region),
        sample_name=str(sample_name),
        threads=int(threads),
        paradigm=str(paradigm),
        verbose=bool(verbose),
    )


def call_trio_joint(
    ref_path: str,
    proband_bam: str,
    out_vcf: str,
    *,
    hap1_bam: str = "",
    hap2_bam: str = "",
    maternal_bam: str = "",
    paternal_bam: str = "",
    region: str = "",
    proband_name: str = "PROBAND",
    maternal_name: str = "MATERNAL",
    paternal_name: str = "PATERNAL",
    assembly_is_trio_binned: bool = False,
    threads: int = 8,
    verbose: bool = False,
) -> TrioJointSummary:
    """Joint assembly + read-backed unified multi-sample phased variant calling into one VCF."""
    return run_trio_joint(
        ref_path=str(ref_path),
        hap1_bam=str(hap1_bam),
        hap2_bam=str(hap2_bam),
        proband_bam=str(proband_bam),
        maternal_bam=str(maternal_bam),
        paternal_bam=str(paternal_bam),
        out_vcf=str(out_vcf),
        region=str(region),
        proband_name=str(proband_name),
        maternal_name=str(maternal_name),
        paternal_name=str(paternal_name),
        assembly_is_trio_binned=bool(assembly_is_trio_binned),
        threads=int(threads),
        verbose=bool(verbose),
    )
