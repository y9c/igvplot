"""Lightweight tabular genomic file parsers (BED, VCF, junction BED, STAR SJ, BEDPE)."""
from __future__ import annotations

import gzip
import re
from os import fspath
from typing import Dict, List, Optional, Tuple


def _canonical_contig(name: str) -> str:
    """Normalise common chromosome naming aliases (chr1 <-> 1, chrM <-> MT)."""
    s = str(name).strip()
    if s.startswith("chr"):
        s = s[3:]
    if s in ("M", "MT"):
        return "MT"
    return s


def _contig_matches(a: str, b: str) -> bool:
    """True if two contig names are identical or chr/Ensembl aliases."""
    return a == b or _canonical_contig(a) == _canonical_contig(b)


def _open_text(path):
    """Open plain text or gzip-compressed genomic tabular files."""
    p = fspath(path)
    if str(p).lower().endswith(".gz"):
        return gzip.open(p, "rt", encoding="utf-8", errors="replace")
    return open(p, encoding="utf-8", errors="replace")


def _parse_bed_features(bed_path) -> list:
    """Parse BED3+ -> list of (chrom, start, end, name, score)."""
    features = []
    with _open_text(bed_path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#") or line.startswith(("track", "browser")):
                continue
            parts = line.split("\t")
            if len(parts) < 3:
                continue
            try:
                s, e = int(parts[1]), int(parts[2])
            except ValueError:
                continue
            name = parts[3] if len(parts) > 3 else ""
            score = None
            if len(parts) > 4:
                try:
                    score = float(parts[4])
                except ValueError:
                    score = None
            features.append((parts[0], s, e, name, score))
    return features


def _parse_variants(source, chrom_filter: Optional[str] = None) -> Dict[int, str]:
    """Parse a VCF or BED of variants -> ``{0-based pos: "REF>ALT"}``."""
    sites: Dict[int, str] = {}
    lower = str(fspath(source)).lower()
    is_vcf = lower.endswith(".vcf") or lower.endswith(".vcf.gz")
    with _open_text(source) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 2:
                continue
            if is_vcf:
                if len(parts) < 5:
                    continue
                try:
                    chrom, pos1, ref, alt = (
                        parts[0],
                        int(parts[1]),
                        parts[3],
                        parts[4].split(",")[0],
                    )
                except (ValueError, IndexError):
                    continue
                label = f"{ref}>{alt}"
            else:
                if len(parts) < 3:
                    continue
                try:
                    chrom, pos1 = parts[0], int(parts[1]) + 1
                except (ValueError, IndexError):
                    continue
                if len(parts) >= 5:
                    label = f"{parts[3]}>{parts[4]}"
                elif len(parts) == 4 and parts[3]:
                    label = parts[3]
                else:
                    label = f"{chrom}:{pos1}"
            if chrom_filter is not None and not _contig_matches(chrom, chrom_filter):
                continue
            sites[pos1 - 1] = label
    return sites


def _parse_junction_bed(
    bed_path, chrom_filter: Optional[str] = None
) -> Dict[Tuple[int, int], int]:
    """Parse a junction BED -> ``{(start, end): count}``.

    Columns: ``chrom<TAB>start<TAB>end<TAB>[name]<TAB>[count]``. If the 5th
    column is numeric it is used as the supporting-read count, else 1.
    """
    counts: Dict[Tuple[int, int], int] = {}
    with _open_text(bed_path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#") or line.startswith(("track", "browser")):
                continue
            parts = line.split("\t")
            if len(parts) < 3:
                continue
            if chrom_filter is not None and not _contig_matches(parts[0], chrom_filter):
                continue
            try:
                s, e = int(parts[1]), int(parts[2])
            except ValueError:
                continue
            if e <= s:
                continue
            count = 1
            if len(parts) > 4:
                try:
                    count = max(int(parts[4]), 1)
                except ValueError:
                    pass
            counts[(s, e)] = counts.get((s, e), 0) + count
    return counts


def _looks_like_star_sj(sj_path) -> bool:
    """Heuristic: STAR SJ.out.tab lines have >= 9 tab-separated columns
    (junction BED files carry at most 8)."""
    try:
        with _open_text(sj_path) as fh:
            for line in fh:
                line = line.strip()
                if line and not line.startswith("#"):
                    return len(line.split("\t")) >= 9
    except OSError:
        pass
    return False


def _parse_star_sj(
    sj_path, chrom_filter: Optional[str] = None
) -> Dict[Tuple[int, int], int]:
    """Parse a STAR ``SJ.out.tab`` -> ``{(start, end): count}``.

    STAR columns (0-based): 0 chrom, 1 intron start (1-based inclusive),
    2 intron end (1-based inclusive), 3 strand (0/1/2), 4 motif, 5 annotated
    flag, 6 uniquely-mapping spanning reads, 7 multi-mapping spanning reads,
    8 max spliced overhang.
    """
    counts: Dict[Tuple[int, int], int] = {}
    with _open_text(sj_path) as fh:
        for line in fh:
            parts = line.strip().split("\t")
            if len(parts) < 9 or parts[0] == "chrom":
                continue
            if chrom_filter is not None and not _contig_matches(parts[0], chrom_filter):
                continue
            try:
                s = int(parts[1]) - 1  # STAR intron start is 1-based
                e = int(parts[2])      # 1-based inclusive == 0-based exclusive
                count = int(parts[6]) + int(parts[7])
            except ValueError:
                continue
            if e <= s:
                continue
            counts[(s, e)] = counts.get((s, e), 0) + max(count, 1)
    return counts


def _parse_bedpe(
    bedpe_path, chrom_filter: Optional[str] = None
) -> List[Tuple[int, int, float]]:
    """Parse a BEDPE file -> ``[(start1, end2, score), ...]`` arcs.

    Only records whose **both** ends lie on ``chrom_filter`` are kept.
    """
    arcs: List[Tuple[int, int, float]] = []
    with _open_text(bedpe_path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 6:
                continue
            if chrom_filter is not None and not (
                _contig_matches(parts[0], chrom_filter)
                and _contig_matches(parts[3], chrom_filter)
            ):
                continue
            try:
                s1, e1 = int(parts[1]), int(parts[2])
                s2, e2 = int(parts[4]), int(parts[5])
            except ValueError:
                continue
            score = 1.0
            if len(parts) > 7:
                try:
                    score = float(parts[7])
                except ValueError:
                    pass
            start, end = min(s1, s2), max(e1, e2)
            if end > start:
                arcs.append((start, end, score))
    return arcs


def _iupac_to_regex(motif: str) -> str:
    """Translate an IUPAC motif to a regex character class (case-insensitive)."""
    classes = {
        "A": "A", "C": "C", "G": "G", "T": "T", "U": "T",
        "R": "AG", "Y": "CT", "S": "GC", "W": "AT", "K": "GT",
        "M": "AC", "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG",
        "N": "ACGT", ".": "ACGT",
    }
    out = []
    for ch in motif:
        cls = classes.get(ch.upper())
        out.append(f"[{cls}]" if cls is not None else re.escape(ch))
    return "".join(out)
