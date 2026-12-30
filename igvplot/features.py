"""Load gene / feature annotation tracks, rendered by ``dna_features_viewer``.

``dna_features_viewer`` provides clean, publication-style gene/feature arrows
with automatic label layout. We keep the annotation in **global** reference
coordinates (0-based), crop it to the requested region, and plot it on a
matplotlib axis shared with the read/coverage axes so everything lines up.

Supports:
- GenBank (``.gb`` / ``.gbk`` / ``.genbank``, single- or multi-record),
- GFF3 / GTF (``.gff`` / ``.gff3`` / ``.gtf``, including ``.gz``) via a fast
  built-in parser (no optional ``bcbio-gff`` dependency required),
- Biopython ``SeqRecord``, ``GraphicRecord``, or a list of ``GraphicFeature``.
"""
from __future__ import annotations

import os
import re
from os import fspath
from typing import List, Optional, Union
from urllib.parse import unquote

from dna_features_viewer import BiopythonTranslator, GraphicFeature, GraphicRecord

from .parsers import _open_text
from .reads import _resolve_contig
from .region import Region
from .theme import FEATURE_COLORS, GENE_FACE

__all__ = ["load_features", "crop_to_region", "FeaturesError"]


class FeaturesError(Exception):
    """Raised when an annotation source cannot be loaded."""


class _IgvBiopythonTranslator(BiopythonTranslator):
    """BiopythonTranslator that preserves ``SeqFeature.type`` on each
    ``GraphicFeature`` and maps feature types to the igvplot theme palette."""

    def compute_feature_color(self, feature):
        ftype = str(getattr(feature, "type", "")).lower()
        return FEATURE_COLORS.get(ftype, GENE_FACE)

    def translate_feature(self, feature):
        gf = super().translate_feature(feature)
        gf.feature_type = getattr(feature, "type", "feature")
        return gf


def load_features(
    source: Union[str, "object", GraphicRecord, List[GraphicFeature]],
    region: Optional[Region] = None,
) -> GraphicRecord:
    """Load an annotation source and return a dna_features_viewer
    :class:`GraphicRecord` in **global** coordinates.

    Parameters
    ----------
    source:
        - a ``.gb`` / ``.genbank`` file path,
        - a ``.gff`` / ``.gff3`` / ``.gtf`` (or ``.gz``) file path,
        - a Biopython ``SeqRecord``,
        - an existing :class:`GraphicRecord` (used as-is), or
        - a list of :class:`GraphicFeature` (assumed to be in global
          coordinates).
    region:
        If given, multi-contig files select the matching contig and the
        record is cropped to this (0-based) interval.
    """
    if isinstance(source, os.PathLike):
        source = fspath(source)
    if isinstance(source, GraphicRecord):
        record = source
    elif isinstance(source, (str, bytes)):
        record = _load_from_path(fspath(source), region=region)
    elif isinstance(source, list):
        max_end = max((int(getattr(f, "end", 0)) for f in source), default=0)
        record = GraphicRecord(
            first_index=0,
            sequence_length=max(int(1e9), max_end + 1),
            features=source,
        )
    elif _looks_like_biopython_record(source):
        record = _IgvBiopythonTranslator().translate_record(source)
    else:
        raise FeaturesError(
            f"Unsupported annotation source of type {type(source).__name__}; "
            "expected a .gb/.gff/.gtf path, a SeqRecord, a GraphicRecord or a "
            "list of GraphicFeature."
        )

    if region is not None:
        record = crop_to_region(record, region)
    return record


def _load_from_path(path: str, region: Optional[Region] = None) -> GraphicRecord:
    lower = path.lower()
    if lower.endswith((".gb", ".gbk", ".genbank")):
        return _load_from_genbank(path, region=region)
    if lower.endswith((".gff", ".gff3", ".gtf", ".gff.gz", ".gff3.gz", ".gtf.gz")):
        return _load_from_gff(path, region=region)
    # Unknown extension -> try as GenBank, then as GFF/GTF.
    try:
        return _load_from_genbank(path, region=region)
    except Exception:
        return _load_from_gff(path, region=region)


def _load_from_genbank(path: str, region: Optional[Region] = None) -> GraphicRecord:
    from Bio import SeqIO

    with _open_text(path) as handle:
        records = list(SeqIO.parse(handle, "genbank"))
    if not records:
        raise FeaturesError(f"No GenBank records found in {path!r}")
    if region is not None and len(records) > 1:
        ids = []
        for r in records:
            if r.id:
                ids.append(r.id)
            if r.name and r.name != r.id:
                ids.append(r.name)
        target = _resolve_contig(region.chrom, ids)
        for rec in records:
            if rec.id == target or rec.name == target:
                return _IgvBiopythonTranslator().translate_record(rec)
    return _IgvBiopythonTranslator().translate_record(records[0])


_GTF_ATTR_RE = re.compile(r'([A-Za-z0-9_.-]+)\s+"([^"]*)"')


def _extract_gff_label(attrs: str, ftype: str) -> str:
    """Extract a readable label from GFF3 (``key=val;``) or GTF (``key "val";``) attributes."""
    parsed = {}
    if "=" in attrs:
        for item in attrs.split(";"):
            item = item.strip()
            if "=" in item:
                k, v = item.split("=", 1)
                parsed[k.strip().lower()] = unquote(v.strip())
    for k, v in _GTF_ATTR_RE.findall(attrs):
        parsed.setdefault(k.lower(), v)
    for key in ("gene_name", "name", "gene", "product", "transcript_name", "gene_id", "id"):
        if key in parsed and parsed[key]:
            return parsed[key]
    return ftype


def _load_from_gff(path: str, region: Optional[Region] = None) -> GraphicRecord:
    """Parse GFF3/GTF (plain or ``.gz``) natively without requiring ``bcbio-gff``."""
    features: List[GraphicFeature] = []
    max_end = 0
    raw_rows = []
    contigs = set()

    with _open_text(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith("##FASTA"):
                break
            if line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 9:
                continue
            chrom, _src, ftype, start_s, end_s, _score, strand_s, _phase, attrs = parts[:9]
            try:
                start0 = max(0, int(start_s) - 1)  # GFF/GTF is 1-based inclusive
                end0 = int(end_s)
            except ValueError:
                continue
            if end0 <= start0:
                continue
            contigs.add(chrom)
            raw_rows.append((chrom, ftype, start0, end0, strand_s, attrs))

    if not raw_rows:
        raise FeaturesError(f"No feature records found in GFF/GTF file {path!r}")

    target_chrom = _resolve_contig(region.chrom, contigs) if region is not None else None
    for chrom, ftype, start0, end0, strand_s, attrs in raw_rows:
        if target_chrom is not None and chrom != target_chrom:
            continue
        if region is not None and not region.overlaps(start0, end0):
            continue
        strand = 1 if strand_s == "+" else (-1 if strand_s == "-" else 0)
        label = _extract_gff_label(attrs, ftype)
        color = FEATURE_COLORS.get(ftype.lower(), GENE_FACE)
        gf = GraphicFeature(
            start=start0,
            end=end0,
            strand=strand,
            label=label,
            color=color,
        )
        gf.feature_type = ftype
        features.append(gf)
        if end0 > max_end:
            max_end = end0

    if region is not None:
        return GraphicRecord(
            first_index=region.start,
            sequence_length=region.length,
            features=features,
        )
    return GraphicRecord(
        first_index=0,
        sequence_length=max(max_end, 1),
        features=features,
    )


def _looks_like_biopython_record(source) -> bool:
    return hasattr(source, "features") and hasattr(source, "seq")


def crop_to_region(record: GraphicRecord, region: Region) -> GraphicRecord:
    """Crop a GraphicRecord to a 0-based interval, tolerating out-of-range.

    DnaFeaturesViewer's ``crop`` keeps features in global coordinates and sets
    ``first_index`` to the window start, so the plotted arrows align exactly
    with our read/coverage axes.
    """
    first_index = record.first_index or 0
    last_index = first_index + record.sequence_length
    if region.start >= last_index or region.end <= first_index:
        return GraphicRecord(
            first_index=region.start,
            sequence_length=region.length,
            features=[],
        )
    start = max(first_index, min(region.start, last_index))
    end = max(first_index, min(region.end, last_index))
    try:
        return record.crop((start, end))
    except Exception:
        return GraphicRecord(first_index=start, sequence_length=end - start, features=[])
