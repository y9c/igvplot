"""Genomic interval parsing and representation.

Coordinates are stored in the same convention as pysam / BAM files:
**0-based, half-open** (``start`` inclusive, ``end`` exclusive). Human-readable
region strings (``chr1:1,000-2,000``) use 1-based, inclusive coordinates and
are converted on parse.
"""
from __future__ import annotations

import re
from typing import Union

__all__ = ["Region"]


class Region:
    """A genomic interval on a single chromosome/contig.

    Parameters
    ----------
    chrom: str
        Chromosome / contig name.
    start: int
        0-based inclusive start position.
    end: int
        0-based exclusive end position.
    """

    __slots__ = ("chrom", "start", "end")

    def __init__(self, chrom: str, start: int, end: int):
        start = int(start)
        end = int(end)
        if not chrom:
            raise ValueError("chrom must be a non-empty string")
        if start < 0 or end < 0:
            raise ValueError("coordinates must be non-negative")
        if end < start:
            raise ValueError(f"end ({end}) is smaller than start ({start})")
        self.chrom = str(chrom)
        self.start = start
        self.end = end

    # ------------------------------------------------------------------ #
    # properties
    # ------------------------------------------------------------------ #
    @property
    def length(self) -> int:
        """Number of reference bases in the interval."""
        return self.end - self.start

    def __repr__(self) -> str:
        return f"Region({self.chrom!r}, {self.start}, {self.end})"

    def __eq__(self, other: object) -> bool:
        return (
            isinstance(other, Region)
            and (self.chrom, self.start, self.end) == (other.chrom, other.start, other.end)
        )

    def __hash__(self) -> int:
        return hash((self.chrom, self.start, self.end))

    # ------------------------------------------------------------------ #
    # constructors
    # ------------------------------------------------------------------ #
    @classmethod
    def from_string(cls, text: str, window: int = 100) -> "Region":
        """Parse a human-readable region.

        Accepts ``chr1:1,000-2,000`` (1-based, inclusive) or a centred
        ``chr1:1,000`` (window bp each side). Commas, underscores and whitespace
        in the coordinate part are ignored while contig names (e.g.
        ``NC_000001.11``, ``HLA-A``) are preserved verbatim.
        """
        raw = text.strip()
        if ":" not in raw:
            raise ValueError(
                f"Cannot parse region string {text!r}; expected 'chr1:1000-2000'"
            )
        chrom, coords_raw = raw.rsplit(":", 1)
        chrom = chrom.strip()
        coords = re.sub(r"[\s_,]", "", coords_raw)
        if not chrom or not re.match(r"^[A-Za-z0-9_.-]+$", chrom):
            raise ValueError(
                f"Cannot parse region string {text!r}; expected 'chr1:1000-2000'"
            )
        # centred 'chr:pos' -> window around a 1-based position
        if re.match(r"^\d+$", coords):
            return cls.centered(chrom, int(coords), window)
        match = re.match(r"^(?P<start>\d+)-(?P<end>\d+)$", coords)
        if not match:
            raise ValueError(
                f"Cannot parse region string {text!r}; expected 'chr1:1000-2000'"
            )
        start1, end1 = int(match.group("start")), int(match.group("end"))
        if start1 < 1:
            raise ValueError(f"Region {text!r} uses 1-based coordinates; start must be >= 1")
        if end1 < start1:
            raise ValueError(f"Region {text!r} has end < start")
        return cls(chrom, start1 - 1, end1)

    @classmethod
    def from_any(cls, region: Union["Region", str, tuple, list]) -> "Region":
        """Coerce a string, a ``(chrom, start, end)`` tuple/list, or a
        :class:`Region` into a :class:`Region`. Tuples/lists are 0-based,
        half-open (pysam convention)."""
        if isinstance(region, cls):
            return region
        if isinstance(region, str):
            return cls.from_string(region)
        if isinstance(region, (tuple, list)):
            if len(region) != 3:
                raise ValueError(
                    "a tuple/list region must have exactly 3 items: (chrom, start, end)"
                )
            chrom, start, end = region
            return cls(chrom, int(start), int(end))
        raise TypeError(f"Cannot build Region from {type(region).__name__}")

    @classmethod
    def centered(cls, chrom: str, pos: int, window: int = 100) -> "Region":
        """Build a region centred on a 1-based ``pos`` with ``window`` bases on
        each side (the smvplot 'chr:center' convention)."""
        pos, window = int(pos), int(window)
        if pos < 1:
            raise ValueError(f"1-based position must be >= 1, got {pos}")
        if window < 0:
            raise ValueError(f"window must be non-negative, got {window}")
        center0 = pos - 1  # 0-based
        start = max(0, center0 - window)
        return cls(chrom, start, center0 + window + 1)

    # ------------------------------------------------------------------ #
    # geometry
    # ------------------------------------------------------------------ #
    def overlaps(self, start: int, end: int) -> bool:
        """True if the half-open interval [start, end) overlaps this region."""
        return not (end <= self.start or start >= self.end)
