# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
"""
Quality control validation for TCRsift.

Provides validation checks for TCR sequences including:
- Start/stop codon validation
- Frame validation
- Repeated k-mer detection
- CDR3 length bounds
- Chain length bounds
- Read/UMI count thresholds
"""

from __future__ import annotations

import logging
import re
from collections import Counter
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)


# Default QC parameters
DEFAULT_MIN_CDR3_LENGTH = 5
DEFAULT_MAX_CDR3_LENGTH = 40
DEFAULT_MIN_CHAIN_LENGTH = 80  # Minimum amino acids for a chain
DEFAULT_MAX_CHAIN_LENGTH = 450
DEFAULT_MIN_READS = 10
DEFAULT_MIN_UMIS = 1
DEFAULT_KMER_SIZE = 10
DEFAULT_MIN_KMER_REPEAT = 2


@dataclass
class QCResult:
    """Result of a QC check."""

    passed: bool
    check_name: str
    message: str
    details: dict = field(default_factory=dict)


@dataclass
class QCReport:
    """Complete QC report for a dataset."""

    results: list[QCResult] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    errors: list[str] = field(default_factory=list)

    @property
    def passed(self) -> bool:
        """Check if all QC checks passed."""
        return all(r.passed for r in self.results) and len(self.errors) == 0

    @property
    def num_passed(self) -> int:
        """Number of passed checks."""
        return sum(1 for r in self.results if r.passed)

    @property
    def num_failed(self) -> int:
        """Number of failed checks."""
        return sum(1 for r in self.results if not r.passed)

    def add_result(self, result: QCResult):
        """Add a QC result."""
        self.results.append(result)
        if not result.passed:
            self.errors.append(result.message)

    def add_warning(self, message: str):
        """Add a warning message."""
        self.warnings.append(message)

    def summary(self) -> str:
        """Generate summary string."""
        lines = [
            f"QC Report: {'PASSED' if self.passed else 'FAILED'}",
            f"  Checks passed: {self.num_passed}/{len(self.results)}",
        ]
        if self.warnings:
            lines.append(f"  Warnings: {len(self.warnings)}")
        if self.errors:
            lines.append(f"  Errors: {len(self.errors)}")
            for err in self.errors[:5]:
                lines.append(f"    - {err}")
            if len(self.errors) > 5:
                lines.append(f"    ... and {len(self.errors) - 5} more")
        return "\n".join(lines)


def find_repeated_kmers(
    sequence: str,
    k: int = DEFAULT_KMER_SIZE,
    min_repeat: int = DEFAULT_MIN_KMER_REPEAT,
) -> list[tuple[str, int]]:
    """
    Find k-mers that appear multiple times in a sequence.

    Parameters
    ----------
    sequence : str
        Amino acid or nucleotide sequence
    k : int
        K-mer size
    min_repeat : int
        Minimum number of occurrences to report

    Returns
    -------
    list[tuple[str, int]]
        List of (kmer, count) tuples for repeated k-mers
    """
    if len(sequence) < k:
        return []

    kmer_counts: Counter = Counter()
    for i in range(len(sequence) - k + 1):
        kmer = sequence[i : i + k]
        kmer_counts[kmer] += 1

    return [(kmer, count) for kmer, count in kmer_counts.most_common() if count >= min_repeat]


def check_start_codon(dna_sequence: str) -> bool:
    """Check if DNA sequence starts with ATG."""
    return dna_sequence.upper().startswith("ATG") if dna_sequence else False


def check_stop_codon(dna_sequence: str) -> bool:
    """Check if DNA sequence ends with a stop codon."""
    if not dna_sequence or len(dna_sequence) < 3:
        return False
    stop_codons = {"TAA", "TAG", "TGA"}
    return dna_sequence.upper()[-3:] in stop_codons


def check_reading_frame(dna_sequence: str) -> bool:
    """Check if DNA sequence length is a multiple of 3."""
    return len(dna_sequence) % 3 == 0 if dna_sequence else False


def check_cdr3_length(
    cdr3: str,
    min_length: int = DEFAULT_MIN_CDR3_LENGTH,
    max_length: int = DEFAULT_MAX_CDR3_LENGTH,
) -> bool:
    """Check if CDR3 length is within acceptable bounds."""
    if not cdr3:
        return False
    return min_length <= len(cdr3) <= max_length


def check_chain_length(
    chain_sequence: str,
    min_length: int = DEFAULT_MIN_CHAIN_LENGTH,
    max_length: int = DEFAULT_MAX_CHAIN_LENGTH,
) -> bool:
    """Check if chain length is within acceptable bounds."""
    if not chain_sequence:
        return False
    return min_length <= len(chain_sequence) <= max_length


def validate_sequence(
    sequence: str,
    cdr3: str | None = None,
    is_dna: bool = False,
    check_codons: bool = True,
    min_cdr3_length: int = DEFAULT_MIN_CDR3_LENGTH,
    max_cdr3_length: int = DEFAULT_MAX_CDR3_LENGTH,
    min_chain_length: int = DEFAULT_MIN_CHAIN_LENGTH,
    max_chain_length: int = DEFAULT_MAX_CHAIN_LENGTH,
    kmer_size: int = DEFAULT_KMER_SIZE,
    min_kmer_repeat: int = DEFAULT_MIN_KMER_REPEAT,
) -> QCReport:
    """
    Validate a single TCR sequence.

    Parameters
    ----------
    sequence : str
        The sequence to validate (DNA or amino acid)
    cdr3 : str, optional
        CDR3 sequence to check for presence and length
    is_dna : bool
        Whether sequence is DNA (vs amino acid)
    check_codons : bool
        Whether to check start/stop codons (only for DNA)
    min_cdr3_length, max_cdr3_length : int
        CDR3 length bounds
    min_chain_length, max_chain_length : int
        Chain length bounds
    kmer_size : int
        K-mer size for repeat detection
    min_kmer_repeat : int
        Minimum k-mer occurrences to flag

    Returns
    -------
    QCReport
        QC report with all check results
    """
    report = QCReport()

    if not sequence:
        report.add_result(QCResult(False, "sequence_present", "Sequence is empty or None"))
        return report

    # Length check (for amino acids, or DNA/3 for nucleotides)
    effective_length = len(sequence) // 3 if is_dna else len(sequence)
    length_ok = check_chain_length(
        sequence if not is_dna else "X" * effective_length, min_chain_length, max_chain_length
    )
    report.add_result(
        QCResult(
            length_ok,
            "chain_length",
            f"Chain length {effective_length}aa {'OK' if length_ok else f'out of bounds [{min_chain_length}, {max_chain_length}]'}",
            {"length": effective_length},
        )
    )

    # DNA-specific checks
    if is_dna:
        # Reading frame
        frame_ok = check_reading_frame(sequence)
        report.add_result(
            QCResult(
                frame_ok,
                "reading_frame",
                f"Reading frame {'OK' if frame_ok else 'NOT a multiple of 3'}",
                {"length": len(sequence), "remainder": len(sequence) % 3},
            )
        )

        if check_codons:
            # Start codon
            start_ok = check_start_codon(sequence)
            report.add_result(
                QCResult(
                    start_ok,
                    "start_codon",
                    f"Start codon {'ATG found' if start_ok else 'NOT found'}",
                    {"first_codon": sequence[:3] if len(sequence) >= 3 else ""},
                )
            )

            # Stop codon
            stop_ok = check_stop_codon(sequence)
            report.add_result(
                QCResult(
                    stop_ok,
                    "stop_codon",
                    f"Stop codon {'found' if stop_ok else 'NOT found'}",
                    {"last_codon": sequence[-3:] if len(sequence) >= 3 else ""},
                )
            )

    # CDR3 checks
    if cdr3:
        # CDR3 length
        cdr3_length_ok = check_cdr3_length(cdr3, min_cdr3_length, max_cdr3_length)
        report.add_result(
            QCResult(
                cdr3_length_ok,
                "cdr3_length",
                f"CDR3 length {len(cdr3)}aa {'OK' if cdr3_length_ok else f'out of bounds [{min_cdr3_length}, {max_cdr3_length}]'}",
                {"cdr3_length": len(cdr3)},
            )
        )

        # CDR3 presence in sequence
        check_seq = sequence if not is_dna else None  # Can't check AA in DNA directly
        if check_seq:
            cdr3_present = cdr3 in check_seq
            cdr3_count = check_seq.count(cdr3)
            report.add_result(
                QCResult(
                    cdr3_present and cdr3_count == 1,
                    "cdr3_present",
                    f"CDR3 {'present once' if cdr3_present and cdr3_count == 1 else 'missing or duplicated'} in sequence",
                    {"present": cdr3_present, "count": cdr3_count},
                )
            )

    # K-mer repeat check (only for amino acid sequences, or translate DNA first)
    check_seq_for_kmers = sequence if not is_dna else None
    if check_seq_for_kmers and len(check_seq_for_kmers) >= kmer_size:
        repeated_kmers = find_repeated_kmers(check_seq_for_kmers, kmer_size, min_kmer_repeat)
        kmer_ok = len(repeated_kmers) == 0
        report.add_result(
            QCResult(
                kmer_ok,
                "repeated_kmers",
                f"{'No' if kmer_ok else len(repeated_kmers)} repeated {kmer_size}-mers found",
                {"repeated_kmers": repeated_kmers[:5]},  # Only store first 5
            )
        )
        if not kmer_ok:
            for kmer, count in repeated_kmers[:3]:
                report.add_warning(f"Repeated k-mer (n={count}): {kmer}")

    return report


def validate_clonotypes(
    clonotypes: pd.DataFrame,
    min_reads: int = DEFAULT_MIN_READS,
    min_umis: int = DEFAULT_MIN_UMIS,
    min_cdr3_length: int = DEFAULT_MIN_CDR3_LENGTH,
    max_cdr3_length: int = DEFAULT_MAX_CDR3_LENGTH,
    min_chain_length: int = DEFAULT_MIN_CHAIN_LENGTH,
    max_chain_length: int = DEFAULT_MAX_CHAIN_LENGTH,
    check_full_sequences: bool = False,
) -> tuple[pd.DataFrame, QCReport]:
    """
    Validate a clonotype DataFrame and add QC columns.

    Parameters
    ----------
    clonotypes : pd.DataFrame
        DataFrame with clonotype information
    min_reads : int
        Minimum read count threshold
    min_umis : int
        Minimum UMI count threshold
    min_cdr3_length, max_cdr3_length : int
        CDR3 length bounds
    min_chain_length, max_chain_length : int
        Chain length bounds (for full sequences)
    check_full_sequences : bool
        Whether to validate full assembled sequences

    Returns
    -------
    tuple[pd.DataFrame, QCReport]
        DataFrame with QC columns added, and overall QC report
    """
    df = clonotypes.copy()
    report = QCReport()

    n_rows = len(df)
    logger.info(f"Validating {n_rows} clonotypes")

    # Initialize QC columns
    df["qc_pass"] = True
    df["qc_flags"] = ""

    def add_flag(mask, flag_name):
        """Add a flag to rows matching mask."""
        df.loc[mask, "qc_pass"] = False
        current_flags = df.loc[mask, "qc_flags"]
        df.loc[mask, "qc_flags"] = current_flags.apply(
            lambda x: f"{x};{flag_name}" if x else flag_name
        )

    # CDR3 alpha length check
    if "CDR3_alpha" in df.columns:
        cdr3a = df["CDR3_alpha"].astype("string").fillna("")
        too_short = cdr3a.str.len() < min_cdr3_length
        too_long = cdr3a.str.len() > max_cdr3_length
        invalid_cdr3a = (too_short | too_long) & (cdr3a != "")

        add_flag(invalid_cdr3a, "cdr3a_length")
        n_invalid = invalid_cdr3a.sum()
        report.add_result(
            QCResult(
                n_invalid == 0,
                "cdr3_alpha_length",
                f"CDR3 alpha length: {n_invalid}/{n_rows} out of bounds",
                {"n_invalid": n_invalid, "min": min_cdr3_length, "max": max_cdr3_length},
            )
        )

    # CDR3 beta length check
    if "CDR3_beta" in df.columns:
        cdr3b = df["CDR3_beta"].astype("string").fillna("")
        too_short = cdr3b.str.len() < min_cdr3_length
        too_long = cdr3b.str.len() > max_cdr3_length
        invalid_cdr3b = (too_short | too_long) & (cdr3b != "")

        add_flag(invalid_cdr3b, "cdr3b_length")
        n_invalid = invalid_cdr3b.sum()
        report.add_result(
            QCResult(
                n_invalid == 0,
                "cdr3_beta_length",
                f"CDR3 beta length: {n_invalid}/{n_rows} out of bounds",
                {"n_invalid": n_invalid, "min": min_cdr3_length, "max": max_cdr3_length},
            )
        )

    # Read count check (supports both per-cell *_reads and clonotype *_reads_mean).
    # Secondary chain slots (TRA_2_reads, TRB_2_reads, ...) are NaN on normal
    # single-chain cells; only evaluate rows where a secondary chain is present.
    read_cols = [
        c for c in df.columns if c.endswith(("_reads", "_reads_mean")) or c == "reads"
    ]
    if read_cols:
        for col in read_cols:
            is_secondary = bool(re.search(r"_[2-9]_(?:reads|reads_mean)$", col))
            vals = pd.to_numeric(df[col], errors="coerce")
            low_reads = (vals.notna() & (vals < min_reads)) if is_secondary else (vals.fillna(0) < min_reads)
            add_flag(low_reads, f"low_{col}")
            n_low = low_reads.sum()
            if n_low > 0:
                report.add_warning(f"{n_low} clonotypes with {col} < {min_reads}")

    # UMI count check (supports both per-cell *_umis and clonotype *_umis_mean)
    umi_cols = [
        c for c in df.columns if c.endswith(("_umis", "_umis_mean")) or c == "umis"
    ]
    if umi_cols:
        for col in umi_cols:
            is_secondary = bool(re.search(r"_[2-9]_(?:umis|umis_mean)$", col))
            vals = pd.to_numeric(df[col], errors="coerce")
            low_umis = (vals.notna() & (vals < min_umis)) if is_secondary else (vals.fillna(0) < min_umis)
            add_flag(low_umis, f"low_{col}")
            n_low = low_umis.sum()
            if n_low > 0:
                report.add_warning(f"{n_low} clonotypes with {col} < {min_umis}")

    # Cell count check (supports both legacy `n_cells` and standard `cell_count`)
    cell_col = "n_cells" if "n_cells" in df.columns else ("cell_count" if "cell_count" in df.columns else None)
    if cell_col is not None:
        zero_cells = pd.to_numeric(df[cell_col], errors="coerce").fillna(0) <= 0
        add_flag(zero_cells, "zero_cells")
        n_zero = int(zero_cells.sum())
        report.add_result(
            QCResult(
                n_zero == 0,
                "cell_count",
                f"Cell count: {n_zero}/{n_rows} have zero cells",
                {"n_zero": n_zero},
            )
        )

    # Full sequence checks
    if check_full_sequences:
        for chain in ["alpha", "beta"]:
            seq_col = f"full_{chain}_aa"
            if seq_col in df.columns:
                seqs = df[seq_col].astype("string").fillna("")
                too_short = (seqs.str.len() < min_chain_length) & (seqs != "")
                too_long = seqs.str.len() > max_chain_length

                add_flag(too_short, f"{chain}_too_short")
                add_flag(too_long, f"{chain}_too_long")

                n_short = too_short.sum()
                n_long = too_long.sum()
                report.add_result(
                    QCResult(
                        n_short == 0 and n_long == 0,
                        f"{chain}_chain_length",
                        f"{chain.title()} chain: {n_short} too short, {n_long} too long",
                        {"n_short": n_short, "n_long": n_long},
                    )
                )

            dna_col = (
                f"full_{chain}_dna"
                if f"full_{chain}_dna" in df.columns
                else f"full_{chain}_nt"
            )
            if dna_col in df.columns:
                dna_seqs = df[dna_col].astype("string").fillna("")
                valid_dna = dna_seqs != ""

                # Frame check
                bad_frame = valid_dna & (dna_seqs.str.len() % 3 != 0)
                add_flag(bad_frame, f"{chain}_frame")
                n_bad_frame = bad_frame.sum()
                if n_bad_frame > 0:
                    report.add_warning(f"{n_bad_frame} {chain} chains not in frame")

                # Start codon check
                no_start = valid_dna & (~dna_seqs.str.upper().str.startswith("ATG"))
                add_flag(no_start, f"{chain}_no_start")
                n_no_start = no_start.sum()
                if n_no_start > 0:
                    report.add_warning(f"{n_no_start} {chain} chains missing start codon")

                # Stop codon check
                stop_codons = dna_seqs.str.upper().str[-3:]
                has_stop = stop_codons.isin(["TAA", "TAG", "TGA"])
                no_stop = valid_dna & (~has_stop)
                add_flag(no_stop, f"{chain}_no_stop")
                n_no_stop = no_stop.sum()
                if n_no_stop > 0:
                    report.add_warning(f"{n_no_stop} {chain} chains missing stop codon")

    # Summary
    n_pass = df["qc_pass"].sum()
    report.add_result(
        QCResult(
            n_pass == n_rows,
            "overall",
            f"Overall: {n_pass}/{n_rows} clonotypes pass QC",
            {"n_pass": n_pass, "n_fail": n_rows - n_pass},
        )
    )

    return df, report


def get_qc_summary(clonotypes: pd.DataFrame) -> dict:
    """
    Get a summary of QC statistics for a clonotype DataFrame.

    Parameters
    ----------
    clonotypes : pd.DataFrame
        DataFrame with clonotype information (may include qc_pass column)

    Returns
    -------
    dict
        Dictionary with QC statistics
    """
    summary = {
        "n_clonotypes": len(clonotypes),
    }

    # QC pass rate
    if "qc_pass" in clonotypes.columns:
        summary["n_qc_pass"] = clonotypes["qc_pass"].sum()
        summary["qc_pass_rate"] = (
            summary["n_qc_pass"] / len(clonotypes) if len(clonotypes) > 0 else 0
        )

    # Chain completeness (treat empty strings as missing, not complete)
    alpha_valid = (
        clonotypes["CDR3_alpha"].notna() & (clonotypes["CDR3_alpha"].astype(str).str.strip() != "")
        if "CDR3_alpha" in clonotypes.columns
        else None
    )
    beta_valid = (
        clonotypes["CDR3_beta"].notna() & (clonotypes["CDR3_beta"].astype(str).str.strip() != "")
        if "CDR3_beta" in clonotypes.columns
        else None
    )
    if alpha_valid is not None:
        summary["n_with_alpha"] = int(alpha_valid.sum())
    if beta_valid is not None:
        summary["n_with_beta"] = int(beta_valid.sum())
    if alpha_valid is not None and beta_valid is not None:
        summary["n_complete"] = int((alpha_valid & beta_valid).sum())

    # CDR3 length statistics (ignore empty/whitespace strings)
    for chain, col in [("alpha", "CDR3_alpha"), ("beta", "CDR3_beta")]:
        if col in clonotypes.columns:
            nonempty = clonotypes[col].dropna().astype(str).str.strip()
            nonempty = nonempty[nonempty != ""]
            lengths = nonempty.str.len()
            if len(lengths) > 0:
                summary[f"cdr3_{chain}_mean_length"] = lengths.mean()
                summary[f"cdr3_{chain}_min_length"] = lengths.min()
                summary[f"cdr3_{chain}_max_length"] = lengths.max()

    # Cell count statistics (supports both legacy `n_cells` and standard `cell_count`)
    cell_col = (
        "n_cells"
        if "n_cells" in clonotypes.columns
        else ("cell_count" if "cell_count" in clonotypes.columns else None)
    )
    if cell_col is not None:
        summary["total_cells"] = clonotypes[cell_col].sum()
        summary["mean_cells_per_clonotype"] = clonotypes[cell_col].mean()
        summary["max_cells_per_clonotype"] = clonotypes[cell_col].max()

    return summary


# =============================================================================
# Clonal-expansion QC (#161)
# =============================================================================
#
# A per-sample expansion fingerprint that flags an *unexpanded* repertoire at
# a glance — the one-line check that turns a half-day forensic dig (is this
# donor a bug, a swap, or genuinely near-polyclonal?) into a warning. All
# metrics derive from per-(clone, sample) cell counts tcrsift already has.

# Unexpanded heuristic: the top clone is tiny AND almost every clone is
# distinct (near-uniform), i.e. no clone took over — a failed/aborted
# expansion or a pre-expansion/baseline sort.
UNEXPANDED_TOP1_MAX = 0.01            # top clone < 1% of cells
UNEXPANDED_EFFECTIVE_RATIO_MIN = 0.8  # effective/observed clones > 0.8


def clonal_expansion_metrics(
    long_df: pd.DataFrame,
    *,
    group_col: str = "sample",
    clone_col: str = "CDR3ab",
    cells_col: str = "cells",
    ge_n: int = 10,
) -> pd.DataFrame:
    """Per-group clonal-expansion QC metrics + an unexpanded-repertoire flag.

    ``long_df`` is a per-(clone, group) table with a cell count (e.g. the
    output of :func:`tcrsift.clonotype.build_clone_sample_long`). For each
    group (sample or donor) returns one row with:

    - ``n_cells``, ``observed_clones``
    - ``top1_clone_fraction`` / ``top10_clone_fraction`` — cells in the
      largest 1 / 10 clones, over total cells.
    - ``effective_clones`` = ``exp(Shannon)`` (Hill number q=1).
    - ``clonality`` = ``1 − Shannon / ln(observed_clones)`` (0 = polyclonal,
      1 = monoclonal); ``gini_simpson`` = ``1 − Σ pᵢ²``.
    - ``fraction_cells_in_clones_ge_N`` — cells in clones with ≥ ``ge_n`` cells.
    - ``unexpanded`` (bool) + ``warning`` (str) when ``top1 < 1%`` **and**
      ``effective_clones / observed_clones > 0.8`` — near-polyclonal; likely a
      failed/aborted expansion or a pre-expansion/baseline sort.
    """
    if group_col not in long_df.columns:
        raise ValueError(f"clonal_expansion_metrics: missing {group_col!r}")
    rows = []
    for group, sub in long_df.groupby(group_col, observed=True):
        sizes = (
            sub.groupby(clone_col, observed=True)[cells_col].sum()
            .astype(float)
        )
        sizes = sizes[sizes > 0].sort_values(ascending=False)
        total = float(sizes.sum())
        n_clones = int(len(sizes))
        if total <= 0 or n_clones == 0:
            continue
        p = sizes / total
        shannon = float(-(p * np.log(p)).sum())
        effective = float(np.exp(shannon))
        norm_shannon = shannon / np.log(n_clones) if n_clones > 1 else 0.0
        ge = float(sizes[sizes >= ge_n].sum())
        top1 = float(sizes.iloc[0] / total)
        unexpanded = (
            top1 < UNEXPANDED_TOP1_MAX
            and (effective / n_clones) > UNEXPANDED_EFFECTIVE_RATIO_MIN
        )
        rows.append({
            group_col: group,
            "n_cells": int(total),
            "observed_clones": n_clones,
            "top1_clone_fraction": top1,
            "top10_clone_fraction": float(sizes.iloc[:10].sum() / total),
            "effective_clones": effective,
            "clonality": float(1.0 - norm_shannon),
            "gini_simpson": float(1.0 - (p**2).sum()),
            f"fraction_cells_in_clones_ge_{ge_n}": ge / total,
            "unexpanded": bool(unexpanded),
            "warning": (
                "near-polyclonal repertoire (top clone "
                f"{top1*100:.1f}% < 1%, {effective/n_clones*100:.0f}% of clones "
                "are effectively distinct) — possible failed/aborted expansion "
                "or a pre-expansion/baseline sort"
                if unexpanded else ""
            ),
        })
    return pd.DataFrame(rows)


def cdr3_anchor_integrity(
    df: pd.DataFrame,
    *,
    cdr3_cols: tuple[str, ...] = ("CDR3_beta", "CDR3_alpha"),
    conserved: str = "FW",
) -> dict[str, float]:
    """Fraction of CDR3s ending in a conserved anchor residue (F/W).

    A low value flags assembly/anchor problems (the OLGA-``Pgen=0`` cause and
    a sign of mis-trimmed junctions). Returns ``{col: fraction}`` per present
    CDR3 column; NaN when a column has no non-empty CDR3s.
    """
    out: dict[str, float] = {}
    conserved_set = set(conserved.upper())
    for col in cdr3_cols:
        if col not in df.columns:
            continue
        seqs = df[col].dropna().astype(str)
        seqs = seqs[seqs.str.len() > 0]
        out[col] = (
            float(seqs.str[-1].str.upper().isin(conserved_set).mean())
            if len(seqs) else float("nan")
        )
    return out


# =============================================================================
# Per-sample integrity QC (#161): GEX↔VDJ overlap, inter-sample barcode
# Jaccard (duplicate-input / swap detection), cellranger Sample ID/library.
# =============================================================================

def _base_barcode(bc: str) -> str:
    """Strip the cellranger gem-group suffix: ``ACGT...-1`` → ``ACGT...``."""
    return str(bc).rsplit("-", 1)[0]


def gex_vdj_overlap(
    adata,
    *,
    sample_col: str = "sample",
    vdj_cols: tuple[str, ...] = ("CDR3_beta", "CDR3_alpha"),
) -> pd.DataFrame:
    """Per-sample fraction of GEX cells that also carry a VDJ (TCR) call.

    A low overlap flags a GEX↔VDJ pairing problem (wrong VDJ library, a
    barcode-suffix mismatch, or a swap). Returns one row per sample with
    ``n_cells``, ``n_with_vdj`` and ``gex_vdj_overlap_fraction``.
    """
    obs = adata.obs
    present = [c for c in vdj_cols if c in obs.columns]
    if present:
        has_vdj = pd.DataFrame(
            {
                c: obs[c].notna() & (obs[c].astype(str).str.strip() != "")
                for c in present
            },
            index=obs.index,
        ).any(axis=1)
    else:
        has_vdj = pd.Series(False, index=obs.index)
    rows = []
    # Index POSITIONALLY, not by label: load_samples concatenates without
    # making obs_names unique and 10x reuses one barcode whitelist across
    # samples, so `has_vdj.loc[barcode]` would pull rows from *other* samples
    # (inflating counts; fraction could exceed 1.0). A boolean mask over the
    # sample column is immune to duplicate obs indices.
    has_vdj_arr = has_vdj.to_numpy()
    if sample_col in obs.columns:
        sample_vals = obs[sample_col]
        keys = list(sample_vals.dropna().unique())
        masks = [(s, (sample_vals == s).to_numpy()) for s in keys]
    else:
        masks = [("(all)", np.ones(len(obs), dtype=bool))]
    for sample, mask in masks:
        n = int(mask.sum())
        nv = int(has_vdj_arr[mask].sum())
        rows.append({
            sample_col: sample, "n_cells": n, "n_with_vdj": nv,
            "gex_vdj_overlap_fraction": nv / n if n else float("nan"),
        })
    return pd.DataFrame(rows)


def inter_sample_barcode_jaccard(
    adata, *, sample_col: str = "sample", strip_suffix: bool = True,
) -> pd.DataFrame:
    """Sample × sample Jaccard over (base) cell barcodes.

    Independent samples share ≈0 barcodes by chance, so a high off-diagonal
    value flags an **accidentally duplicated / copied input** (or a swap).
    Barcodes are compared on their base (gem-group suffix stripped) by
    default. Returns a square DataFrame indexed by sample (diagonal 1.0);
    empty when ``sample_col`` is absent.
    """
    obs = adata.obs
    if sample_col not in obs.columns:
        return pd.DataFrame()
    bcs = pd.Series(list(map(str, adata.obs_names)), index=obs.index)
    if strip_suffix:
        bcs = bcs.map(_base_barcode)
    non_na = obs[sample_col].notna()
    samples = sorted(obs.loc[non_na, sample_col].astype(str).unique())
    sets = {s: set(bcs[non_na & (obs[sample_col].astype(str) == s)]) for s in samples}
    mat = pd.DataFrame(0.0, index=samples, columns=samples)
    for a in samples:
        for b in samples:
            if a == b:
                mat.loc[a, b] = 1.0
                continue
            union = len(sets[a] | sets[b])
            mat.loc[a, b] = len(sets[a] & sets[b]) / union if union else 0.0
    return mat


def read_cellranger_metrics(gex_dir) -> dict[str, str]:
    """Best-effort cellranger ``metrics_summary.csv`` fields (Sample ID etc.).

    Searches ``gex_dir`` and its parents for ``metrics_summary.csv`` and
    returns the Sample-ID / chemistry / library columns of the first data
    row (so a genuine mislabel is visible without opening the file). Returns
    ``{}`` when nothing is found or parseable — never raises.
    """
    from pathlib import Path

    if gex_dir is None or pd.isna(gex_dir) or not str(gex_dir).strip():
        return {}
    start = Path(str(gex_dir))
    # Bound the upward search to a few levels (the cellranger `outs` layout puts
    # metrics_summary.csv within 1-2 dirs of the matrix). An unbounded walk to
    # the filesystem root could grab a sibling/parent sample's shared metrics.
    candidates = [start, *list(start.parents)[:3]]
    for base in candidates:
        f = base / "metrics_summary.csv"
        if not f.is_file():
            continue
        try:
            row = pd.read_csv(f).iloc[0].to_dict()
        except Exception:
            continue
        keep = ("sample id", "chemistry", "library")
        out = {str(k): str(v) for k, v in row.items()
               if any(t in str(k).lower() for t in keep)}
        if out:
            return out
    return {}


def sample_integrity_qc(
    adata,
    *,
    sample_col: str = "sample",
    min_gex_vdj_overlap: float = 0.3,
    max_cross_sample_jaccard: float = 0.2,
    min_anchor_integrity: float = 0.9,
) -> pd.DataFrame:
    """Per-sample integrity QC + warnings (#161).

    Combines :func:`gex_vdj_overlap`, :func:`inter_sample_barcode_jaccard`
    (max overlap with any *other* sample), :func:`cdr3_anchor_integrity`, and
    a best-effort cellranger Sample-ID lookup. Adds a ``warning`` string when
    GEX↔VDJ overlap is low, a sample's barcodes overlap another's (possible
    duplicate input), or CDR3 anchor integrity is low.
    """
    overlap = gex_vdj_overlap(adata, sample_col=sample_col)
    jac = inter_sample_barcode_jaccard(adata, sample_col=sample_col)
    obs = adata.obs
    rows = []
    for base in overlap.to_dict(orient="records"):
        sample = base[sample_col]
        s = str(sample)
        max_j = (
            float(np.nanmax(jac.loc[s].drop(s).to_numpy(dtype=float)))
            if not jac.empty and s in jac.index and len(jac) > 1 else 0.0
        )
        sub = (obs[obs[sample_col].astype(str) == s] if sample_col in obs.columns
               else obs)
        anchor = cdr3_anchor_integrity(sub)
        meta = {}
        if "gex_dir" in obs.columns and len(sub):
            valid_dirs = sub["gex_dir"].dropna()
            if len(valid_dirs):
                meta = read_cellranger_metrics(valid_dirs.iloc[0])
        warnings = []
        ov = base["gex_vdj_overlap_fraction"]
        if ov == ov and ov < min_gex_vdj_overlap:
            warnings.append(f"low GEX↔VDJ overlap ({ov*100:.0f}%)")
        if max_j > max_cross_sample_jaccard:
            warnings.append(
                f"barcodes overlap another sample (Jaccard {max_j:.2f}) — "
                "possible duplicate/copied input or swap")
        for col, frac in anchor.items():
            if frac == frac and frac < min_anchor_integrity:
                warnings.append(
                    f"low CDR3 anchor integrity {col} ({frac*100:.0f}% end F/W)")
        rows.append({
            **base,
            "max_cross_sample_barcode_jaccard": max_j,
            **{f"anchor_{c}": v for c, v in anchor.items()},
            **{f"cellranger_{k.lower().replace(' ', '_')}": v
               for k, v in meta.items()},
            "warning": "; ".join(warnings),
        })
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- #
# Per-cell QC + doublet funnel (#314)
# --------------------------------------------------------------------------- #
# The cell-level counterpart of the sequence/clone QC above: a documented,
# visualized per-cell funnel that filters an AnnData on the LoadConfig cell-QC
# thresholds and flags the doublet classes the single-TRB gate misses. Every
# step records cells-in → cells-out (a waterfall) so nothing is silently
# dropped. Tumor/CTA identity is intentionally OUT of scope (belongs in
# oncoref, #310), so the default lineage programs exclude it.

# Mutually-exclusive lineage identity programs (generic; tumor/osteoblast
# excluded — collagen co-expression would collide with the fibroblast program).
# A real single cell expresses one of these; two at once in one barcode is a
# cross-lineage doublet.
DEFAULT_LINEAGE_PROGRAMS: dict[str, list[str]] = {
    "T": ["CD3D", "CD3E", "CD3G", "TRAC", "TRBC1", "TRBC2", "CD2", "CD7"],
    "B/plasma": ["CD79A", "CD79B", "MS4A1", "JCHAIN", "MZB1", "IGHG1", "IGKC"],
    "myeloid": ["LYZ", "CD68", "C1QA", "C1QB", "C1QC", "CD14", "FCGR3A",
                "AIF1", "CSF1R"],
    "NK": ["KLRF1", "NCR1", "NCAM1", "NKG7", "GNLY", "KLRD1"],
    "endothelial": ["PECAM1", "VWF", "CLDN5", "CDH5", "EGFL7"],
    "fibroblast": ["COL1A1", "COL1A2", "DCN", "LUM", "PDGFRA"],
}

SOLID_TUMOR_LINEAGE_PROGRAMS: dict[str, list[str]] = {
    **DEFAULT_LINEAGE_PROGRAMS,
    "myeloid": DEFAULT_LINEAGE_PROGRAMS["myeloid"] + ["ACP5", "CTSK", "MMP9"],
}

MOUSE_LINEAGE_PROGRAMS: dict[str, list[str]] = {
    "T": ["CD3D", "CD3E", "CD3G", "TRAC", "TRBC1", "TRBC2", "CD2", "CD7"],
    "B/plasma": ["CD79A", "CD79B", "MS4A1", "JCHAIN", "MZB1", "IGHM", "IGKC"],
    "myeloid": ["LYZ2", "CD68", "C1QA", "C1QB", "C1QC", "CD14", "FCGR3",
                "FCGR4", "AIF1", "CSF1R"],
    "NK": ["NCR1", "KLRB1C", "ITGA2", "KLRA4", "KLRA7", "NKG7", "KLRD1"],
    "endothelial": ["PECAM1", "VWF", "CLDN5", "CDH5", "EGFL7"],
    "fibroblast": ["COL1A1", "COL1A2", "DCN", "LUM", "PDGFRA"],
}

MOUSE_SOLID_TUMOR_LINEAGE_PROGRAMS: dict[str, list[str]] = {
    **MOUSE_LINEAGE_PROGRAMS,
    "myeloid": MOUSE_LINEAGE_PROGRAMS["myeloid"] + ["ACP5", "CTSK", "MMP9"],
}


def lineage_programs_for_species(
    species: str = "human",
    *,
    solid_tumor: bool = False,
) -> dict[str, list[str]]:
    """Return disjoint lineage doublet programs for ``species``."""
    from .species import normalize_species

    if normalize_species(species) == "mouse":
        return MOUSE_SOLID_TUMOR_LINEAGE_PROGRAMS if solid_tumor else MOUSE_LINEAGE_PROGRAMS
    return SOLID_TUMOR_LINEAGE_PROGRAMS if solid_tumor else DEFAULT_LINEAGE_PROGRAMS


def _gene_vector(adata, gene: str, *, layer: str | None = None) -> np.ndarray:
    """Dense per-cell expression for one gene (zeros if absent).

    Resolves symbols across HGNC, MGI title-case, and Ensembl ``ENSG*``/``ENSMUSG*``
    via :func:`tcrsift.genes.resolve_adata_var_map`.
    """
    if gene in adata.var_names:
        vname = gene
    else:
        from .genes import resolve_adata_var_map

        _, sym_to_var = resolve_adata_var_map(adata, [gene])
        vname = sym_to_var.get(str(gene).upper())
        if vname is None:
            return np.zeros(adata.n_obs)
    sub = adata[:, vname]
    x = sub.layers[layer] if (layer is not None and layer in sub.layers) else sub.X
    arr = x.toarray() if hasattr(x, "toarray") else np.asarray(x)
    if arr.ndim == 2 and arr.shape[1] > 1:
        return arr.sum(axis=1).ravel()
    return arr.ravel()


def cross_lineage_doublets(
    adata,
    lineage_sets: dict[str, list[str]] | None = None,
    *,
    species: str | None = None,
    score_min: float = 0.5,
    min_programs: int = 2,
    require_high_umi: bool = True,
    umi_outlier_mult: float = 2.0,
    counts_layer: str | None = None,
) -> np.ndarray:
    """Mask of cells co-expressing ≥ ``min_programs`` disjoint lineage programs (#314).

    Resolves gene symbols across human HGNC, mouse MGI, and Ensembl IDs via
    :func:`tcrsift.genes.resolve_adata_var_map`, auto-selecting mouse lineage
    programs when ``lineage_sets`` is omitted and ``adata`` carries mouse symbols.
    """
    import scanpy as sc

    from .genes import resolve_adata_var_map
    from .species import resolve_species

    if lineage_sets is None:
        uns_sp = getattr(adata, "uns", {}).get("species")
        sp = resolve_species(species or uns_sp or "auto", adata=adata, warn_mismatch=False)
        lineage_sets = lineage_programs_for_species(sp)
    tmp = adata.copy()
    if not tmp.var_names.is_unique:
        tmp.var_names_make_unique()
    eff_layer = counts_layer if (counts_layer is not None and counts_layer in tmp.layers) else (
        "counts" if (counts_layer is None and "counts" in tmp.layers) else None
    )
    if eff_layer is not None:
        tmp.X = tmp.layers[eff_layer].copy()
        tmp.uns.pop("log1p", None)
    total = np.asarray(tmp.X.sum(axis=1)).ravel()
    if eff_layer is not None or "log1p" not in tmp.uns:
        sc.pp.normalize_total(tmp, target_sum=1e4)
        sc.pp.log1p(tmp)

    all_wanted = [g for genes in lineage_sets.values() for g in genes]
    _, sym_to_var = resolve_adata_var_map(tmp, all_wanted)

    on = np.zeros(tmp.n_obs, dtype=int)
    n_programs = 0
    for genes in lineage_sets.values():
        present = list(dict.fromkeys(
            g if g in tmp.var_names else sym_to_var[str(g).upper()]
            for g in genes
            if g in tmp.var_names or str(g).upper() in sym_to_var
        ))
        if not present:
            continue
        n_programs += 1
        n_pool = tmp.n_vars - len(present)
        if n_pool < 1:
            gx = tmp[:, present].X
            g_arr = np.asarray(gx.toarray() if hasattr(gx, "toarray") else gx, dtype=float)
            lin_scores = g_arr.mean(axis=1)
        else:
            ctrl = min(50, max(1, n_pool))
            n_bins = min(25, max(2, tmp.n_vars - 1))
            try:
                sc.tl.score_genes(
                    tmp,
                    present,
                    score_name="_lin",
                    ctrl_size=ctrl,
                    n_bins=n_bins,
                    use_raw=False,
                )
                lin_scores = tmp.obs["_lin"].to_numpy()
            except (RuntimeError, ZeroDivisionError):
                present_set = set(present)
                pool = [v for v in tmp.var_names if v not in present_set]
                gx = tmp[:, present].X
                px = tmp[:, pool].X
                g_arr = np.asarray(gx.toarray() if hasattr(gx, "toarray") else gx, dtype=float)
                p_arr = np.asarray(px.toarray() if hasattr(px, "toarray") else px, dtype=float)
                lin_scores = g_arr.mean(axis=1) - p_arr.mean(axis=1)
        on += (lin_scores > score_min).astype(int)

    if n_programs < min_programs:
        return np.zeros(adata.n_obs, dtype=bool)
    mask = on >= min_programs
    if require_high_umi:
        med = float(np.median(total)) if total.size else 0.0
        mask = mask & (total > umi_outlier_mult * med)
    return np.asarray(mask, dtype=bool)


def cd4_cd8_doublet_mask(
    adata,
    *,
    cd3_gene: str = "CD3E",
    cd4_gene: str = "CD4",
    cd8_genes: tuple[str, ...] = ("CD8A", "CD8B"),
    counts_layer: str | None = None,
    max_imbalance_ratio: float = 5.0,
) -> np.ndarray:
    """Mask of CD4⁺CD8⁺ double-positive T cells — gated on CD3 (#314).

    Requires both CD4 and CD8 expression >= 1 AND a balanced co-expression
    ratio (``max(CD4, CD8) <= max_imbalance_ratio * min(CD4, CD8)``) so a
    confident single-positive T cell with a single ambient UMI of the opposite
    co-receptor (e.g., CD8A=30, CD4=1) is not discarded as a doublet.
    """
    eff_layer = counts_layer if counts_layer is not None else ("counts" if "counts" in adata.layers else None)
    cd3 = _gene_vector(adata, cd3_gene, layer=eff_layer)
    cd4 = _gene_vector(adata, cd4_gene, layer=eff_layer)
    cd8 = np.zeros(adata.n_obs)
    for g in cd8_genes:
        cd8 = np.maximum(cd8, _gene_vector(adata, g, layer=eff_layer))
    both_pos = (cd3 >= 1) & (cd4 >= 1) & (cd8 >= 1)
    if max_imbalance_ratio is not None and max_imbalance_ratio > 0:
        major = np.maximum(cd4, cd8)
        minor = np.minimum(cd4, cd8)
        return both_pos & (major <= max_imbalance_ratio * minor)
    return both_pos


# Sentinel so an explicit ``None`` (disable this bound) is distinguishable from
# "not passed" (use the built-in default / config value) — #333.
class _UnsetType:
    pass


_UNSET = _UnsetType()


def cell_qc_funnel(
    adata,
    config=None,
    *,
    min_genes: int | None | _UnsetType = _UNSET,
    max_genes: int | None | _UnsetType = _UNSET,
    min_counts: int | None | _UnsetType = _UNSET,
    max_counts: int | None | _UnsetType = _UNSET,
    min_mito_pct: float | None | _UnsetType = _UNSET,
    max_mito_pct: float | None | _UnsetType = _UNSET,
    lineage_sets: dict[str, list[str]] | None = None,
    require_high_umi: bool = True,
    xlineage_score_min: float = 0.5,
    xlineage_min_programs: int = 2,
    umi_outlier_mult: float = 2.0,
    cd3_gene: str = "CD3E",
    cd4_gene: str = "CD4",
    cd8_genes: tuple[str, ...] = ("CD8A", "CD8B"),
    trb_doublet_col: str = "multi_TRB",
    low_coverage_genes: int | None = None,
    mark_low_coverage: bool = True,
    warn_frac: float = 0.10,
    prefix: str = "qc",
    species: str | None = None,
) -> tuple:
    """Per-cell QC + doublet funnel on the LoadConfig thresholds (#314).

    Filters ``adata`` in order, recording each step as a waterfall row so the
    cull is fully visible rather than buried:

    1. low-quality thresholds — ``min_genes`` / ``max_genes`` / ``min_counts`` /
       ``max_counts`` and the mito window (``min_mito_pct`` floor removes
       near-zero-mito ambient droplets; ``max_mito_pct`` removes dying cells);
    2. doublet gates — ``>=2`` productive TRB (from the loader's
       ``trb_doublet_col``), CD4/CD8 double-positive (CD3-gated), and
       cross-lineage co-expression (:func:`cross_lineage_doublets`).

    Thresholds mirror :class:`tcrsift.config.LoadConfig` — pass a ``config`` (a
    top-level :class:`tcrsift.config.TCRsiftConfig`, its flat ``load`` section, or
    anything exposing those attributes) to reuse them, or override any
    individually; explicit kwargs win over ``config`` win over the built-in
    defaults (so there is no parallel config). A ``TCRsiftConfig`` is unwrapped to
    its ``.load`` section automatically, so passing the top-level config is no
    longer silently ignored (#341).

    ``pct_counts_mt`` is left untouched if the caller already computed it (e.g.
    with ``scanpy.pp.calculate_qc_metrics``); it is only written when absent. The
    mito gate runs off tcrsift's own arithmetic either way, so which cells survive
    is independent of a caller's stored value (#338).

    **A resolved ``None`` means "disable this bound"** (#333), matching scanpy's
    None semantics — pass ``max_genes=None`` and no cell is dropped for having
    many genes. The bare-kwarg defaults are deliberately gentle: only the
    near-universal low-quality floors (``min_genes=250`` / ``min_counts=500``)
    and the dying-cell ceiling (``max_mito_pct=8``) are on; the context-dependent
    bounds — ``max_genes``, ``max_counts``, and the ``min_mito_pct`` *floor* —
    default OFF, because an unset caller should not be silently culled (a 2% mito
    floor legitimately removes most of a low-mito solid-tumor/stroma sample). The
    opinionated PBMC preset is one explicit ``config`` away (``LoadConfig()`` sets
    all six). As a backstop, any single step that removes more than ``warn_frac``
    (default 10%) of the cells entering it logs a loud WARNING — a large cull is
    never silent.

    The doublet-gate internals are tunable through the funnel (#327): the
    cross-lineage stringency (``xlineage_score_min`` / ``xlineage_min_programs`` /
    ``umi_outlier_mult``, forwarded to :func:`cross_lineage_doublets`) and the
    CD4/CD8/CD3 gene symbols (``cd3_gene`` / ``cd4_gene`` / ``cd8_genes``, for
    non-standard symbol sets or other species). ``lineage_sets`` is
    context-dependent: the default :data:`DEFAULT_LINEAGE_PROGRAMS` assumes
    blood/PBMC — for a solid tumor pass :data:`SOLID_TUMOR_LINEAGE_PROGRAMS`
    (folds osteoclasts into myeloid; keeps fibroblast, since tumor collagen is
    the handle for tumor+immune doublets and a pure tumor cell is only one
    program so it never self-flags) or your own.

    A doublet is NOT simply a high-coverage cell — a deeply sequenced singlet
    also has many genes. The decisive signal is disjoint-lineage co-expression;
    ``min_counts`` is a gentle low-quality floor, not a doublet call, so real
    small resting lymphocytes survive. Ambiguous low-coverage survivors are
    FLAGGED ``adata.obs["qc_low_coverage"]`` (default: below ``2×min_genes``)
    rather than dropped — the annotator (#312) labels the ones that also match
    no cell type "Low coverage".

    Returns ``(filtered_adata, waterfall_df)`` where ``waterfall_df`` has
    columns ``[step, reason, removed, remaining]`` (one row per QC/doublet
    class).
    """
    # Accept a top-level TCRsiftConfig (its thresholds live under `.load`) as well
    # as a flat LoadConfig / duck-typed object: unwrap the nested `.load` section
    # if present so `cell_qc_funnel(config=TCRsiftConfig())` isn't silently ignored
    # (#341). A flat config has no `.load`, so it is read directly.
    if config is not None and hasattr(config, "load"):
        config = config.load

    def _resolve(val, attr, default):
        # Explicitly passed (including None → disable) wins; else config
        # (including an explicit None on config → disable, #442); else default.
        if val is not _UNSET:
            return val
        if config is not None:
            cfg_val = getattr(config, attr, _UNSET)
            if cfg_val is not _UNSET:
                return cfg_val
        return default

    # A resolved None means "disable this bound" (#333). The bare-kwarg defaults
    # keep only the near-universal low-quality floors (min_genes / min_counts)
    # and the dying-cell ceiling (max_mito_pct); the context-dependent bounds
    # (max_genes / max_counts / the min_mito FLOOR) default to OFF so an unset
    # caller isn't silently culled (a 2% mito floor legitimately removes most of
    # a low-mito solid-tumor/stroma sample). The opinionated PBMC preset stays
    # reachable via ``config`` (e.g. LoadConfig(), which sets all six).
    min_genes = _resolve(min_genes, "min_genes", 250)
    max_genes = _resolve(max_genes, "max_genes", None)
    min_counts = _resolve(min_counts, "min_counts", 500)
    max_counts = _resolve(max_counts, "max_counts", None)
    min_mito_pct = _resolve(min_mito_pct, "min_mito_pct", None)
    max_mito_pct = _resolve(max_mito_pct, "max_mito_pct", 8.0)

    from .genes import adata_mito_mask
    from .species import resolve_species

    adata = adata.copy()
    if not adata.var_names.is_unique:
        adata.var_names_make_unique()
    resolved_sp = resolve_species(
        species or getattr(adata, "uns", {}).get("species", "auto"),
        adata=adata,
        warn_mismatch=False,
    )
    adata.uns["species"] = resolved_sp
    adata.var["mt"] = adata_mito_mask(adata)
    count_mat = adata.layers["counts"] if "counts" in adata.layers else adata.X
    counts = np.asarray(count_mat.sum(axis=1)).ravel()
    n_genes = np.asarray((count_mat > 0).sum(axis=1)).ravel()
    mt_mask = adata.var["mt"].to_numpy()
    mt_sub = adata[:, mt_mask]
    mt_mat = mt_sub.layers["counts"] if "counts" in mt_sub.layers else mt_sub.X
    mt_counts = np.asarray(mt_mat.sum(axis=1)).ravel()
    with np.errstate(invalid="ignore", divide="ignore"):
        pct_mt = np.where(counts > 0, 100.0 * mt_counts / counts, 0.0)
    adata.obs["_n_counts"] = counts
    adata.obs["_n_genes"] = n_genes
    # Gate the mito filters off our own deterministic arithmetic (`_pct_mt`), but
    # don't clobber a caller's pre-existing `pct_counts_mt` (e.g. from
    # scanpy.pp.calculate_qc_metrics), which can differ at ~the 6th decimal from
    # summation dtype/order (#338). Survivors are unaffected — the two agree at the
    # gate threshold — we just stop overwriting the value the caller plots.
    adata.obs["_pct_mt"] = pct_mt
    if "pct_counts_mt" not in adata.obs.columns:
        adata.obs["pct_counts_mt"] = pct_mt

    rows = [("input", "all cells", 0, adata.n_obs)]

    def drop(mask, step: str, reason: str):
        nonlocal adata
        n_before = adata.n_obs
        mask = np.asarray(mask, dtype=bool)
        n_rm = int(mask.sum())
        adata = adata[~mask].copy()
        rows.append((step, reason, n_rm, adata.n_obs))
        logger.info("cell_qc_funnel[%s] %s: -%d -> %d (%s)",
                    prefix, step, n_rm, adata.n_obs, reason)
        # A single step culling a large fraction is almost always a wrong/unfit
        # threshold, not a bad sample — never let it be silent (#333).
        if n_before and warn_frac and n_rm / n_before > warn_frac:
            logger.warning(
                "cell_qc_funnel[%s] %s removed %d/%d cells (%.0f%%) in one step "
                "(%s) — check the threshold; pass a different value or None to "
                "disable it.",
                prefix, step, n_rm, n_before, 100.0 * n_rm / n_before, reason,
            )

    if min_genes is not None:
        drop(adata.obs["_n_genes"] < min_genes, "min_genes", f"< {min_genes} genes")
    if max_genes is not None:
        drop(adata.obs["_n_genes"] > max_genes, "max_genes", f"> {max_genes} genes")
    if min_counts is not None:
        drop(adata.obs["_n_counts"] < min_counts, "min_counts", f"< {min_counts} UMIs")
    if max_counts is not None:
        drop(adata.obs["_n_counts"] > max_counts, "max_counts", f"> {max_counts} UMIs")
    has_mt_genes = bool(mt_mask.any())
    if not has_mt_genes and (
        (min_mito_pct is not None and min_mito_pct > 0) or max_mito_pct is not None
    ):
        logger.warning(
            "cell_qc_funnel[%s]: 0 mitochondrial genes detected in var_names; "
            "skipping mitochondrial QC bounds (min_mito_pct=%s, max_mito_pct=%s).",
            prefix,
            min_mito_pct,
            max_mito_pct,
        )
    else:
        if min_mito_pct is not None and min_mito_pct > 0:
            drop(adata.obs["_pct_mt"] < min_mito_pct, "min_mito",
                 f"< {min_mito_pct:g}% mito (ambient)")
        if max_mito_pct is not None:
            drop(adata.obs["_pct_mt"] > max_mito_pct, "max_mito",
                 f"> {max_mito_pct:g}% mito")

    if trb_doublet_col in adata.obs.columns:
        from ._schema import truthy_flag_series

        drop(truthy_flag_series(adata.obs[trb_doublet_col]), "tcr_2b",
             ">=2 productive TRB (T-T)")
    c_layer = "counts" if "counts" in adata.layers else None
    drop(
        cd4_cd8_doublet_mask(
            adata, cd3_gene=cd3_gene, cd4_gene=cd4_gene, cd8_genes=cd8_genes,
            counts_layer=c_layer,
        ),
        "cd4cd8_dp", "CD4+CD8 double-positive",
    )
    if adata.n_obs:
        drop(
            cross_lineage_doublets(
                adata, lineage_sets, species=resolved_sp, score_min=xlineage_score_min,
                min_programs=xlineage_min_programs, require_high_umi=require_high_umi,
                umi_outlier_mult=umi_outlier_mult, counts_layer=c_layer,
            ),
            "xlineage", f">={xlineage_min_programs} disjoint lineages",
        )

    if mark_low_coverage and adata.n_obs:
        # Default floor is 2×min_genes; if min_genes is disabled, fall back to a
        # fixed 2×the 250-gene default so the flag still means something (#333).
        if low_coverage_genes is not None:
            floor = low_coverage_genes
        else:
            floor = 2 * (min_genes if min_genes is not None else 250)
        adata.obs["qc_low_coverage"] = (adata.obs["_n_genes"] < floor).to_numpy()

    adata.obs = adata.obs.drop(columns=["_n_counts", "_n_genes", "_pct_mt"], errors="ignore")

    waterfall = pd.DataFrame(rows, columns=["step", "reason", "removed", "remaining"])
    return adata, waterfall
