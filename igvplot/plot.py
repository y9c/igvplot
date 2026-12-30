"""Low-level matplotlib drawing primitives for the IGV-style tracks.

Each function draws one track onto a given axis in **global** reference
coordinates and returns the number of visual rows/lines used (used by the
view to auto-size axes).
"""
from __future__ import annotations

from typing import Dict, List, Optional, Tuple

import matplotlib as mpl
import matplotlib.collections as mcollections
import matplotlib.colors as mcolors
import matplotlib.patches as mpatches
import matplotlib.patheffects as mpatheffects
import numpy as np

from .reads import BASE_COLORS, Read, Reference
from .region import Region
from .theme import (
    BASE_MOD_COLORS,
    CATEGORICAL,
    DELETION,
    INSERTION,
    PAIR_ORIENTATION_COLORS,
    REF_BASE,
    SASHIMI,
    STRAND_FORWARD,
    STRAND_REVERSE,
    STRAND_UNKNOWN,
    get_theme,
)

__all__ = [
    "BASE_COLORS",
    "STRAND_COLORS",
    "COLOR_SCHEMES",
    "pack_reads_into_rows",
    "draw_read_track",
    "draw_coverage_track",
    "draw_sequence_track",
    "draw_sashimi_track",
    "draw_sites",
]

# IGV-style: forward reads light, reverse reads dark (modern palette).
STRAND_COLORS = {
    "forward": STRAND_FORWARD,
    "reverse": STRAND_REVERSE,
    "unknown": STRAND_UNKNOWN,
}
MISMATCH_INS_COLOR = INSERTION
DELETION_COLOR = DELETION

# Per-category colour palettes for discrete colouring (read-group, proper-pair).
COLOR_SCHEMES = {
    "readgroup": list(CATEGORICAL) + list(mcolors.TABLEAU_COLORS),
    "proper": {"proper": "#4a7db5", "improper": "#e5484d", "unpaired": "#9e9e9e"},
    "mate": {"connected": "#4a7db5", "unconnected": "#c8c8c8"},
}

# --------------------------------------------------------------------------- #
# Global font sizing
# --------------------------------------------------------------------------- #
# All rendered text is sized relative to this design base, so a single
# ``set_font_size(12)`` (or ``--fontSize 12``) scales *every* track's fonts
# proportionally instead of editing each draw call.
_BASE_DESIGN_FONT = 8.0
_FONT_SCALE = 1.0


def set_font_size(size) -> None:
    """Globally scale every rendered label by ``size`` points.

    ``size`` is the new base (in points) for the currently "8.0"-design text;
    a value of 8 leaves the figure unchanged, 12 makes everything 1.5x larger.
    Affects reads, coverage, features, sashimi, sequence, site and axis labels
    across all tracks. Call before ``render``/``savefig``.
    """
    global _FONT_SCALE
    val = float(size)
    if val <= 0 or not np.isfinite(val):
        raise ValueError(f"font size must be a positive finite number, got {size!r}")
    _FONT_SCALE = val / _BASE_DESIGN_FONT


def _get_renderer(fig):
    """Safely obtain a matplotlib renderer across Agg/PDF/SVG/GUI backends."""
    canvas = getattr(fig, "canvas", None)
    if canvas is None:
        return None
    getter = getattr(canvas, "get_renderer", None)
    if callable(getter):
        try:
            return getter()
        except Exception:
            pass
    fig_getter = getattr(fig, "_get_renderer", None)
    if callable(fig_getter):
        try:
            return fig_getter()
        except Exception:
            pass
    return None


def _fs(size):
    """Scale a design font size by the global font factor."""
    return size * _FONT_SCALE


def _tlabel(ax, text: str, fontsize: float = 11.2) -> None:
    """Modern horizontal track label (pyGenomeTracks-style), left of the axis."""
    t = get_theme()
    ax.set_ylabel(
        text,
        rotation=0,
        ha="right",
        va="center",
        fontsize=_fs(fontsize),
        weight="bold",
        color=t.text,
        labelpad=10,
    )


def _format_scale_val(val: float) -> str:
    """Format a numeric y-axis bound concisely (e.g. 0, 42, 0.85, 1.2k)."""
    if abs(val) < 1e-9:
        return "0"
    if abs(val) >= 10000:
        return f"{val / 1000:.1f}k"
    if abs(val - round(val)) < 1e-6 and abs(val) >= 1:
        return f"{int(round(val))}"
    if abs(val) >= 10:
        return f"{val:.1f}"
    return f"{val:.2f}"


def _range_badge(ax, lo: float, hi: float, suffix: str = "") -> None:
    """Draw a minimal IGV-style data-range badge (e.g. ``[0 - 42]``) in the
    upper-left corner of a quantitative track."""
    t = get_theme()
    text = f"[{_format_scale_val(lo)} – {_format_scale_val(hi)}{suffix}]"
    ax.text(
        0.007,
        0.91,
        text,
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=_fs(8.6),
        color=t.text_soft,
        bbox=dict(
            boxstyle="round,pad=0.20,rounding_size=0.3",
            facecolor=t.badge_bg,
            edgecolor=t.spine,
            linewidth=0.55,
            alpha=0.90,
        ),
        zorder=8,
    )


def _shade_color(color: str, factor: float = 0.78) -> Tuple[float, float, float]:
    """Return a slightly darker (factor < 1) or lighter (factor > 1) RGB tuple."""
    r, g, b = mcolors.to_rgb(color)
    if factor >= 1.0:
        f = factor - 1.0
        return (min(1.0, r + (1.0 - r) * f), min(1.0, g + (1.0 - g) * f), min(1.0, b + (1.0 - b) * f))
    return (max(0.0, r * factor), max(0.0, g * factor), max(0.0, b * factor))


def _gradient_area(ax, x: np.ndarray, y: np.ndarray, color: str, zorder: int = 1) -> None:
    """Fill the stepped area under ``y`` with a luminous 3-stop vertical gradient.

    Builds a step-mid polygon from the profile and clips a vertical gradient
    image to it — airy near the baseline and rich toward the crown.
    """
    from matplotlib.patches import PathPatch
    from matplotlib.path import Path

    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if x.size == 0:
        return
    if x.size == 1:
        left_edge, right_edge = x[0] - 0.5, x[0] + 0.5
        mid = np.array([left_edge, right_edge], dtype=float)
    else:
        dx_left = (x[1] - x[0]) / 2.0
        dx_right = (x[-1] - x[-2]) / 2.0
        mid = np.concatenate([[x[0] - dx_left], (x[:-1] + x[1:]) / 2.0, [x[-1] + dx_right]])
        left_edge, right_edge = float(mid[0]), float(mid[-1])

    vx = np.repeat(mid, 2)[1:-1]
    vy = np.repeat(y, 2)
    verts = [(left_edge, 0.0), *zip(vx, vy), (right_edge, 0.0), (left_edge, 0.0)]
    codes = [Path.MOVETO] + [Path.LINETO] * (len(verts) - 2) + [Path.CLOSEPOLY]
    path = Path(verts, codes)
    patch = PathPatch(path, facecolor="none", edgecolor="none", zorder=zorder)
    ax.add_patch(patch)

    ymax = max(float(np.max(y)) if len(y) else 1.0, 1e-9)
    rgba = mcolors.to_rgba(color)
    grad = np.linspace(0.0, 1.0, 256).reshape(-1, 1)
    cmap = mcolors.LinearSegmentedColormap.from_list(
        "_igvplot_area",
        [
            (0.0, (rgba[0], rgba[1], rgba[2], 0.05)),
            (0.45, (rgba[0], rgba[1], rgba[2], 0.26)),
            (1.0, (rgba[0], rgba[1], rgba[2], 0.64)),
        ],
    )
    ax.imshow(
        grad,
        aspect="auto",
        cmap=cmap,
        origin="lower",
        extent=[left_edge, right_edge, 0.0, ymax],
        zorder=zorder,
        interpolation="bilinear",
        clip_path=patch,
        rasterized=True,
    )


def _rgb_hex(color: Tuple[float, float, float]) -> str:
    return "#{:02x}{:02x}{:02x}".format(
        *(int(round(c * 255)) for c in color)
    )


def pack_reads_into_rows(
    reads: List[Read],
    region: Region,
    group_keys: Optional[List] = None,
    sort_keys: Optional[List] = None,
) -> Dict[int, int]:
    """Greedily assign each read to a row so that reads packed in the same row
    do not overlap on the reference. Returns ``{read_index: row_index}``.

    Reads are processed left-to-right (or by ``sort_keys``); each is placed in
    the lowest row whose rightmost occupied position ends at or before the
    read's (clipped) start. If ``group_keys`` is given, reads are processed
    grouped by that key (in order of first appearance) so that reads sharing a
    key cluster together vertically.
    """
    clipped = []
    for r in reads:
        cs = max(region.start, r.aleft)
        ce = min(region.end, r.aright)
        clipped.append((cs, ce))
    valid = [i for i, (s, e) in enumerate(clipped) if e - s >= 1]

    if group_keys is None:
        group_keys = [0] * len(reads)
    if sort_keys is None:
        sort_keys = [clipped[i][0] for i in range(len(reads))]
    labels: List = []
    for g in group_keys:
        if g not in labels:
            labels.append(g)
    rank = {lab: i for i, lab in enumerate(labels)}

    order = sorted(
        valid,
        key=lambda i: (rank[group_keys[i]], sort_keys[i], clipped[i][0]),
    )
    mapping: Dict[int, int] = {}
    row_offset = 0
    row_right_end: List[int] = []
    prev_group = None
    has_groups = len(labels) > 1
    for i in order:
        g = group_keys[i]
        if has_groups and prev_group is not None and g != prev_group:
            # Start each group on a fresh block of rows so groups never interleave.
            row_offset += len(row_right_end)
            row_right_end = []
        prev_group = g
        s, e = clipped[i]
        placed = False
        for local_row, right_end in enumerate(row_right_end):
            if right_end <= s:
                row_right_end[local_row] = max(right_end, e)
                mapping[i] = row_offset + local_row
                placed = True
                break
        if not placed:
            row_right_end.append(e)
            mapping[i] = row_offset + len(row_right_end) - 1
    return mapping


def _pack_pairs_into_rows(
    reads: List[Read],
    region: Region,
    group_keys: Optional[List] = None,
    sort_keys: Optional[List] = None,
) -> Dict[int, int]:
    """Return ``{read_index: row}`` for IGV's "view as pairs".

    Unlike :func:`pack_reads_into_rows` (which packs each read independently),
    mates that share a ``name`` are treated as one fragment and placed on the
    SAME row, so a paired fragment renders as a single joined horizontal unit
    (IGV "view as pairs"). Singleton reads are packed as normal.
    """
    clipped = []
    for r in reads:
        clipped.append((max(region.start, r.aleft), min(region.end, r.aright)))
    valid = {i for i, (s, e) in enumerate(clipped) if e - s >= 1}
    if group_keys is None:
        group_keys = [None] * len(reads)
    if sort_keys is None:
        sort_keys = [0] * len(reads)

    by_name: Dict[str, List[int]] = {}
    for i in range(len(reads)):
        by_name.setdefault(reads[i].name, []).append(i)

    # each unique fragment/singleton becomes one unit (iterate names, so a
    # paired fragment is NEVER processed twice)
    units = []  # (name, [read_idxs], (cs, ce), group, sort)
    for name, idxs_all in by_name.items():
        idxs = [j for j in idxs_all if j in valid]
        if not idxs:
            continue
        if len(idxs) >= 2:
            cs = min(clipped[j][0] for j in idxs)
            ce = max(clipped[j][1] for j in idxs)
        else:
            idxs = idxs[:1]
            cs, ce = clipped[idxs[0]]
        units.append((name, idxs, (cs, ce), group_keys[idxs[0]], sort_keys[idxs[0]]))

    labels: List = []
    for (name, idxs, _iv, g, _s) in units:
        if g not in labels:
            labels.append(g)
    rank = {g: i for i, g in enumerate(labels)}

    order = sorted(
        range(len(units)),
        key=lambda u: (rank[units[u][3]], units[u][4], units[u][2][0]),
    )
    row_offset = 0
    row_right: List[int] = []
    unit_row: Dict[int, int] = {}
    prev_group = None
    has_groups = len(labels) > 1
    for u in order:
        g = units[u][3]
        if has_groups and prev_group is not None and g != prev_group:
            row_offset += len(row_right)
            row_right = []
        prev_group = g
        cs, ce = units[u][2]
        placed = False
        for local_row, rt in enumerate(row_right):
            if rt <= cs:
                row_right[local_row] = ce
                unit_row[u] = row_offset + local_row
                placed = True
                break
        if not placed:
            row_right.append(ce)
            unit_row[u] = row_offset + len(row_right) - 1

    mapping: Dict[int, int] = {}
    for u, (name, idxs, _iv, _g, _s) in enumerate(units):
        for j in idxs:
            mapping[j] = unit_row[u]
    return mapping


def _read_exon_blocks(r: Read, s: int, e: int) -> List[Tuple[int, int]]:
    """Return the aligned (exon) blocks of a read clipped to ``[s, e]``.

    RNA-spliced reads carry ``junctions`` (CIGAR ``N`` ref-skips). Instead of
    drawing one solid bar over the whole aligned span (which would fill the
    intron), we split the read into its exon blocks so the intron gap is visible
    and a spliced read reads as separate blocks across the junction.
    """
    blocks: List[Tuple[int, int]] = []
    cur = s
    for js, je in sorted(r.junctions):
        js = max(js, s)
        je = min(je, e)
        if js > cur and js != je:
            blocks.append((cur, js))
        cur = max(cur, je)
    if e > cur:
        blocks.append((cur, e))
    return [(a, b) for a, b in blocks if b - a >= 1]


def _first_pair_strand_key(r: Read) -> str:
    """Return 'forward'/'reverse' for the strand of the first-of-pair mate."""
    if r.pairend_first:
        return "forward" if not r.is_reverse else "reverse"
    return "forward" if not r.mate_is_reverse else "reverse"


def _pair_orientation(r: Read) -> str:
    """Return 'FF'/'FR'/'RF'/'RR'/'unpaired' describing mate orientation."""
    if not r.paired:
        return "unpaired"
    own, mate = r.is_reverse, r.mate_is_reverse
    if not own and not mate:
        return "FF"
    if not own and mate:
        return "FR"
    if own and not mate:
        return "RF"
    return "RR"


_PAIR_ORIENTATION_COLORS = PAIR_ORIENTATION_COLORS

# Default colours for common nucleotide modifications come from the theme.


def base_mod_color(label: str) -> str:
    """Map a modification label/type to a colour (by substring match on known
    modifications, else grey)."""
    text = str(label).lower()
    for key, color in BASE_MOD_COLORS.items():
        if key in text:
            return color
    return BASE_MOD_COLORS["default"]


def _read_sort_value(r: Read, sort_by: str, base_pos: Optional[int] = None):
    """Return a numeric/orderable key for ordering reads within a group."""
    if sort_by == "start" or sort_by == "position":
        return (0, r.aleft)
    if sort_by == "strand":
        return (0 if not r.is_reverse else 1, r.aleft)
    if sort_by == "mapq":
        return (-int(r.mapq), r.aleft)
    if sort_by == "insert":
        return (-int(abs(r.insert_size)), r.aleft)
    if sort_by == "mate_start":
        return (r.mate_start if r.mate_start is not None else -1, r.aleft)
    if sort_by == "name":
        return (r.name or "", r.aleft)
    if sort_by == "base":
        # IGV-style sort by base at base_pos: cluster alt alleles by base
        # (A/C/G/T), then deletions spanning base_pos, then reference matches.
        if base_pos is not None:
            if base_pos in r.mismatches:
                return (0, r.mismatches[base_pos], r.aleft)
            for ds, de in r.deletions:
                if ds <= base_pos < de:
                    return (1, "-", r.aleft)
        return (2, "", r.aleft)
    raise ValueError(
        f"Unknown sort_by={sort_by!r}; choose from start, strand, mapq, insert, mate_start, name, base"
    )


def _tag_name(mode: str) -> Optional[str]:
    """Return the BAM tag name when ``mode`` is ``"tag:NAME"``, else None."""
    if isinstance(mode, str) and mode.lower().startswith("tag:"):
        name = mode.split(":", 1)[1].strip()
        return name or None
    return None


def _read_tag_value(r: Read, key: str) -> str:
    """String value of tag ``key`` on read ``r`` (``__none__`` when absent)."""
    v = r.tags.get(key)
    return "__none__" if v is None else str(v)


def _read_group_key(r: Read, group_by: str):
    if group_by == "none":
        return None
    if group_by == "strand":
        return "forward" if not r.is_reverse else "reverse"
    if group_by == "readgroup":
        return r.read_group or "__none__"
    if group_by == "proper":
        if not r.paired:
            return "unpaired"
        return "proper" if r.properly_paired else "improper"
    if group_by == "mate":
        return r.mate_chrom or "__none__"
    if group_by == "firstOfPairStrand":
        return _first_pair_strand_key(r)
    if group_by == "pairOrientation":
        return _pair_orientation(r)
    if group_by == "insert":
        return "insert"
    tag = _tag_name(group_by)
    if tag is not None:
        return _read_tag_value(r, tag)
    raise ValueError(
        f"Unknown group_by={group_by!r}; choose from none, strand, readgroup, "
        "proper, mate, firstOfPairStrand, pairOrientation, insert, tag:NAME"
    )


def _theme_strand_colors(strand_colors: Optional[Dict[str, str]] = None) -> Dict[str, str]:
    if strand_colors is not None:
        return strand_colors
    t = get_theme()
    return {
        "forward": t.strand_forward,
        "reverse": t.strand_reverse,
        "unknown": t.strand_unknown,
    }


def _theme_categorical() -> List[str]:
    return list(get_theme().categorical) + list(mcolors.TABLEAU_COLORS)


def _theme_pair_orientation_colors() -> Dict[str, str]:
    t = get_theme()
    return {
        "FF": t.primary,
        "FR": t.accent,
        "RF": t.amber,
        "RR": t.plum,
        "unpaired": t.neutral,
    }


def build_legend_items(
    color_by: str,
    reads: List[Read],
    group_by: str = "none",
    basemod_sites: Optional[Dict[int, tuple]] = None,
) -> List[Tuple[str, str]]:
    """Return ``[(label, color), ...]`` for an auto-generated legend of the
    given colour/group mode. Empty for continuous/trivial modes."""
    if color_by == "none":
        # fall back to grouping if colouring is off
        color_by = group_by
    t = get_theme()
    scols = _theme_strand_colors()
    cat = _theme_categorical()
    po_cols = _theme_pair_orientation_colors()
    items: List[Tuple[str, str]] = []
    add = items.append

    if color_by in ("strand", "firstOfPairStrand"):
        add(("forward", scols["forward"]))
        add(("reverse", scols["reverse"]))
    elif color_by == "pairOrientation":
        orders = ("FF", "FR", "RF", "RR")
        sampled = {_pair_orientation(r) for r in reads}
        for k in orders:
            if k in sampled:
                add((k, po_cols[k]))
    elif color_by == "readgroup":
        groups = sorted({r.read_group for r in reads if r.read_group is not None})
        for i, g in enumerate(groups):
            add((g, cat[i % len(cat)]))
    elif color_by == "proper":
        add(("proper", t.primary))
        add(("improper", t.accent))
        add(("unpaired", t.neutral))
    elif color_by == "mate":
        add(("connected", t.primary))
        add(("unconnected", t.neutral))
    elif color_by in ("insert", "tlen"):
        add(("insert < 10th pct", t.primary))
        add(("insert > 90th pct", t.accent))
    elif color_by == "unexpectedPair":
        add(("insert too short", t.primary))
        add(("insert too long", t.accent))
        add(("improper pair", t.amber))
    elif color_by == "basemod":
        seen = {}
        for pos, vals in (basemod_sites or {}).items():
            label = vals[1] if isinstance(vals, (tuple, list)) else str(vals)
            color = base_mod_color(label)
            if isinstance(vals, (tuple, list)) and len(vals) > 2:
                color = vals[2]
            seen[label] = color
        for label, color in seen.items():
            add((label, color))
    else:
        tag = _tag_name(color_by)
        if tag is not None:
            groups = sorted({str(r.tags[tag]) for r in reads if r.tags.get(tag) is not None})
            for i, g in enumerate(groups):
                add((g, cat[i % len(cat)]))
    return items

def _read_colormap(
    color_by: str,
    colormap: str,
    reads: List[Read],
    basemod_sites=None,
    strand_colors: Optional[Dict[str, str]] = None,
):
    """Return a ``color(read_index) -> hex`` callable for a colour mode.

    Supported ``color_by`` values: 'strand', 'firstOfPairStrand',
    'pairOrientation', 'mapq', 'insert'/'tlen', 'unexpectedPair', 'readgroup',
    'proper', 'mate', 'basemod', 'tag:NAME' (categorical colouring by an
    auxiliary BAM tag, e.g. ``tag:CB`` for single-cell barcodes), 'none'.
    """
    cmap = mpl.colormaps[colormap]
    t = get_theme()
    scols = _theme_strand_colors(strand_colors)
    cat = _theme_categorical()
    po_cols = _theme_pair_orientation_colors()

    # IGV-style insert-size thresholds (blue = too short, red = too long).
    sizes = sorted(abs(r.insert_size) for r in reads if r.insert_size > 0)
    if sizes:
        min_tlen = float(np.percentile(sizes, 10))
        max_tlen = float(np.percentile(sizes, 90))
        if max_tlen <= min_tlen:  # all inserts identical -> avoid degenerate norm
            max_tlen = min_tlen + 1.0
    else:
        min_tlen = max_tlen = 0.0

    def color_by_strand(r):
        key = "forward" if not r.is_reverse else "reverse"
        return scols.get(key, scols["unknown"])

    def color_by_first_pair_strand(r):
        key = _first_pair_strand_key(r)
        return scols.get(key, scols["unknown"])

    def color_by_pair_orientation(r):
        return po_cols[_pair_orientation(r)]

    def color_by_mapq(r):
        norm = mcolors.Normalize(vmin=0, vmax=60)
        return _rgb_hex(cmap(norm(r.mapq)))

    def color_by_insert(r):
        if r.insert_size and max_tlen:
            if r.insert_size < min_tlen:
                return t.primary  # too short
            if r.insert_size > max_tlen:
                return t.accent  # too long
            return _rgb_hex(cmap(mcolors.Normalize(vmin=min_tlen, vmax=max_tlen)(r.insert_size)))
        return scols["unknown"]

    def color_by_unexpected(r):
        if not r.paired:
            return scols["unknown"]
        if r.insert_size and r.insert_size < min_tlen:
            return t.primary
        if r.insert_size and r.insert_size > max_tlen:
            return t.accent
        if not r.properly_paired:
            return t.amber
        return scols["unknown"]

    rg_groups = sorted({r.read_group for r in reads if r.read_group is not None})
    rg_lookup = {
        g: cat[i % len(cat)]
        for i, g in enumerate(rg_groups)
    }

    def color_by_readgroup(r):
        if r.read_group is not None:
            return rg_lookup[r.read_group]
        return scols["unknown"]

    def make_tag_colorizer(key: str):
        """Categorical colouring by an auxiliary BAM tag (e.g. CB barcodes)."""
        groups = sorted({str(r.tags[key]) for r in reads if r.tags.get(key) is not None})
        lookup = {
            g: cat[i % len(cat)]
            for i, g in enumerate(groups)
        }

        def color_by_tag(r):
            v = r.tags.get(key)
            if v is None:
                return scols["unknown"]
            return lookup[str(v)]

        return color_by_tag

    def color_by_proper(r):
        if not r.paired:
            return t.neutral
        return t.primary if r.properly_paired else t.accent

    def color_by_mate(r):
        if r.paired and r.mate_start is not None and r.mate_chrom is not None:
            return t.primary
        return t.neutral

    def color_by_basemod(r):
        # Colour reads that span a modification site by that modification's
        # colour (IGV "color by base mod"): reads overlapping a mod site on an
        # aligned exon (not skipped by a CIGAR 'N' intron) are highlighted.
        mods = basemod_sites or {}
        if r.aleft <= r.aright:
            for pos, vals in mods.items():
                if r.aleft <= pos < r.aright:
                    if any(js <= pos < je for js, je in r.junctions):
                        continue
                    color = vals[2] if isinstance(vals, (tuple, list)) and len(vals) > 2 else base_mod_color(vals[1] if isinstance(vals, (tuple, list)) else str(vals))
                    return color
        return scols["unknown"]

    tag = _tag_name(color_by)
    if tag is not None:
        fn = make_tag_colorizer(tag)
        return lambda i, r: fn(r)

    dispatch = {
        "strand": color_by_strand,
        "firstOfPairStrand": color_by_first_pair_strand,
        "pairOrientation": color_by_pair_orientation,
        "mapq": color_by_mapq,
        "insert": color_by_insert,
        "tlen": color_by_insert,
        "unexpectedPair": color_by_unexpected,
        "readgroup": color_by_readgroup,
        "proper": color_by_proper,
        "mate": color_by_mate,
        "basemod": color_by_basemod,
        "none": lambda r: scols["unknown"],
    }
    if color_by not in dispatch:
        raise ValueError(
            f"Unknown color_by={color_by!r}; choose from "
            + ", ".join(sorted(dispatch))
        )
    return lambda i, r: dispatch[color_by](r)


def _mismatch_letter_color(
    chrom: str,
    pos: int,
    base: str,
    base_colors: Dict[str, str],
    reference=None,
    mismatch_colors: Optional[Dict[str, str]] = None,
) -> str:
    """Resolve the colour for a mismatch letter.

    ``base_colors`` maps the alternate letter (A/C/G/T) to a colour.
    ``mismatch_colors`` can additionally override by substitution type
    (``"REF>ALT"``, e.g. ``{"A>G": "#e63946"}``) or by plain alternate letter
    (``{"G": "#e63946"}``); the substitution form is resolved against the
    reference when it is available, otherwise it degrades to the alternate
    letter colour.
    """
    if mismatch_colors:
        key = base
        if reference is not None and getattr(reference, "available", False):
            ref_base = reference.base(chrom, pos)
            s_key = f"{ref_base}>{base}" if ref_base is not None else None
            if s_key is not None and s_key in mismatch_colors:
                return mismatch_colors[s_key]
        if key in mismatch_colors:
            return mismatch_colors[key]
    return base_colors.get(base, "#333333")


def draw_read_track(
    ax,
    reads: List[Read],
    region: Region,
    paint_base_letters: bool = True,
    base_fontsize: float = 11.0,
    strand_colors: Optional[Dict[str, str]] = None,
    base_colors: Optional[Dict[str, str]] = None,
    mismatch_colors: Optional[Dict[str, str]] = None,
    body_alpha: float = 1.0,
    color_by: str = "strand",
    colormap: str = "viridis",
    link_mates: bool = False,
    mate_color: Optional[str] = None,
    group_by: str = "none",
    show_soft_clips: bool = False,
    soft_clip_color: str = "#7f8c8d",
    deletion_color: str = DELETION_COLOR,
    insertion_color: str = MISMATCH_INS_COLOR,
    display_mode: str = "expanded",
    view_as_pairs: bool = False,
    highlight: Optional[set] = None,
    highlight_color: str = "#e67e22",
    show_all_bases: bool = False,
    sort_by: str = "start",
    show_insertion_text: bool = False,
    show_deletion_text: bool = False,
    basemod_sites: Optional[Dict[int, tuple]] = None,
    sort_base_pos: Optional[int] = None,
    color_fn: Optional = None,
    reference: Optional = None,
) -> int:
    """Draw a stacked pile of aligned reads (IGV-style).

    The read body is a rectangle coloured by ``color_by`` (strand /
    firstOfPairStrand / pairOrientation / mapq / insert or tlen /
    unexpectedPair / readgroup / proper / mate / none). Per-base mismatches are
    drawn as coloured nucleotide letters, insertions as '+', deletions as a red
    connecting line. Reads can be clustered vertically with ``group_by``, and
    soft-clipped ends can be shown. If ``link_mates``, paired reads that are
    both present are joined by a thin line.

    Returns the number of rows used.
    """
    strand_colors = _theme_strand_colors(strand_colors)
    base_colors = base_colors or BASE_COLORS
    if color_fn is None:
        color_fn = _read_colormap(
            color_by, colormap, reads, basemod_sites, strand_colors=strand_colors
        )

    squished = display_mode == "squished"
    full = display_mode == "full"
    show_letters = paint_base_letters and not squished
    body_alpha = 0.55 if squished else body_alpha

    group_keys = [_read_group_key(r, group_by) for r in reads] if group_by != "none" else None
    sort_keys = [_read_sort_value(r, sort_by, sort_base_pos) for r in reads]
    if view_as_pairs:
        # pack each fragment (both mates) onto one row -> IGV "view as pairs"
        mapping = _pack_pairs_into_rows(reads, region, group_keys, sort_keys)
    else:
        mapping = pack_reads_into_rows(reads, region, group_keys, sort_keys)
    clipped = {}
    for idx, r in enumerate(reads):
        clipped[idx] = (
            max(region.start, r.aleft),
            min(region.end, r.aright),
        )

    if full and not view_as_pairs:
        # one overlapping read per row, ordered by group then sort key
        valid_idxs = [i for i in range(len(reads)) if clipped[i][1] - clipped[i][0] >= 1]
        labels = []
        if group_keys is not None:
            for i in valid_idxs:
                g = group_keys[i]
                if g not in labels:
                    labels.append(g)
            rank = {lab: idx_r for idx_r, lab in enumerate(labels)}
        else:
            rank = {}
        order = sorted(
            valid_idxs,
            key=lambda i: (rank[group_keys[i]] if group_keys is not None else 0, sort_keys[i]),
        )
        mapping = {i: pos for pos, i in enumerate(order)}

    highlight_set = set(highlight) if highlight else None

    # Resolve reference so mismatch_colors={"A>G": ...} works even if a path
    # string was passed directly.
    owned_ref = False
    ref_obj = reference
    if reference is not None and not isinstance(reference, Reference):
        ref_obj = Reference(reference)
        owned_ref = True

    used_rows = set()
    n_drawn = 0
    for idx in range(len(reads)):
        row = mapping.get(idx)
        if row is None:
            continue
        s, e = clipped[idx]
        if e - s < 1:
            continue
        used_rows.add(row)
        n_drawn += 1

    n_used = len(used_rows) if used_rows else 0

    # Micro-breathing gap between read rows so dense pileups stay sculpted
    # instead of fusing into a heavy solid slab, while preserving compactness.
    if squished:
        row_half = 0.24
    elif n_used <= 45:
        row_half = 0.36
    elif n_used <= 100:
        row_half = 0.39
    else:
        row_half = 0.42
    # Avoid dark per-read outlines on ultra-dense pileups (>100 rows) where
    # sub-pixel strokes create diagonal moire interference.
    dense_pileup = n_used > 100

    # Adaptive font sizing + zoom-aware mismatch rendering: when zoomed out
    # (col_w_pts < 4.2pt), draw mismatches as crisp 1-bp vertical bars (true
    # IGV style) instead of overlapping letter blobs.
    eff_base_fs = _fs(base_fontsize)
    col_w_pts = float("inf")
    if n_used > 0 and (show_all_bases or show_letters):
        try:
            bbox_in = ax.get_position()
            ax_h_pts = bbox_in.height * ax.figure.get_figheight() * 72.0
            ax_w_pts = bbox_in.width * ax.figure.get_figwidth() * 72.0
            row_h_pts = ax_h_pts / max(n_used, 1)
            col_w_pts = ax_w_pts / max(region.length, 1)
            if show_all_bases:
                max_fs = min(row_h_pts * 0.78, col_w_pts * 1.15)
                eff_base_fs = max(3.5, min(eff_base_fs, max_fs))
            else:
                eff_base_fs = max(4.5, min(eff_base_fs, row_h_pts * 0.82))
        except Exception:
            pass
    mism_as_bars = (not show_all_bases) and show_letters and (col_w_pts < 4.2)

    body_patches: List[mpatches.Rectangle] = []
    body_facecolors: List = []
    body_edgecolors: List = []
    mism_bar_patches: List[mpatches.Rectangle] = []
    mism_bar_colors: List = []
    clip_patches: List[mpatches.Rectangle] = []
    highlight_patches: List[mpatches.Rectangle] = []
    intron_segs: List[List[Tuple[float, float]]] = []
    intron_colors: List = []
    del_segs: List[List[Tuple[float, float]]] = []

    try:
        for idx, r in enumerate(reads):
            row = mapping.get(idx)
            if row is None:
                continue
            s, e = clipped[idx]
            if e - s < 1:
                continue

            body_color = color_fn(idx, r)

            # Soft-clipped ends (thin lighter bars just outside the aligned span).
            if show_soft_clips and (r.clip_left or r.clip_right):
                if r.clip_left:
                    cs = max(region.start, s - r.clip_left)
                    if cs < s:
                        clip_patches.append(
                            mpatches.Rectangle(
                                (cs, row - row_half * 0.3),
                                s - cs,
                                row_half * 0.6,
                            )
                        )
                if r.clip_right:
                    ce = min(region.end, e + r.clip_right)
                    if ce > e:
                        clip_patches.append(
                            mpatches.Rectangle(
                                (e, row - row_half * 0.3),
                                ce - e,
                                row_half * 0.6,
                            )
                        )

            # Read body (hairline white edge keeps adjacent rows crisp). Spliced
            # reads are drawn as their exon blocks, with a thin line across the
            # intron so the junction is visible (IGV style).
            blocks = _read_exon_blocks(r, s, e)
            edge_col = _shade_color(body_color, 0.84)
            for bs, be in blocks:
                body_patches.append(
                    mpatches.Rectangle((bs, row - row_half), be - bs, 2 * row_half)
                )
                body_facecolors.append(body_color)
                body_edgecolors.append(edge_col)

            # thin connector across each intron so a spliced read stays one unit
            if len(blocks) > 1:
                for (_bs, be), (ns, _ne) in zip(blocks, blocks[1:]):
                    intron_segs.append([(be, row), (ns, row)])
                    intron_colors.append(body_color)

            # Highlight outline for user-selected reads.
            if highlight_set and r.name in highlight_set:
                for bs, be in blocks:
                    highlight_patches.append(
                        mpatches.Rectangle((bs, row - row_half), be - bs, 2 * row_half)
                    )

            # Deletions: connecting red line within the read.
            for ds, de in r.deletions:
                ds = max(ds, s)
                de = min(de, e)
                if de - ds < 1:
                    continue
                del_segs.append([(ds, row), (de, row)])
                if show_deletion_text:
                    ax.text(
                        (ds + de) / 2.0,
                        row + row_half + 0.12,
                        f"{de - ds}bp",
                        ha="center",
                        va="bottom",
                        fontsize=max(4.5, eff_base_fs - 1.5),
                        color=deletion_color,
                        zorder=6,
                    )

            # Insertions: '+' (optionally with the inserted-base count).
            for ipos, ibases in r.insertions.items():
                if s <= ipos < e and show_letters:
                    txt = f"+{len(ibases)}" if show_insertion_text else "+"
                    ax.text(
                        ipos + 0.5,
                        row,
                        txt,
                        ha="center",
                        va="center",
                        fontsize=eff_base_fs,
                        color=insertion_color,
                        weight="bold",
                        zorder=6,
                    )

            # Base-level "show all bases" view: render every aligned base as a
            # letter and leave '−' for deletions, so the reads read like a
            # multiple sequence alignment against the reference row below.
            if show_all_bases:
                del_pos = {
                    p
                    for (da, db) in r.deletions
                    for p in range(max(da, s), min(db, e))
                }
                for p in range(s, e):
                    if p in del_pos:
                        ax.text(
                            p + 0.5,
                            row,
                            "−",
                            ha="center",
                            va="center",
                            fontsize=eff_base_fs,
                            color="#9aa5b1",
                            zorder=6,
                        )
                    elif p in r.bases:
                        base = r.bases[p]
                        is_mismatch = p in r.mismatches
                        if is_mismatch:
                            letter_color = _mismatch_letter_color(
                                region.chrom, p, base, base_colors, ref_obj, mismatch_colors
                            )
                            weight = "bold"
                        else:
                            # matching bases recede so mismatches pop
                            letter_color = mcolors.to_rgba("#aeb8c4", 0.8)
                            weight = "normal"
                        ax.text(
                            p + 0.5,
                            row,
                            base,
                            ha="center",
                            va="center",
                            fontsize=eff_base_fs,
                            color=letter_color,
                            weight=weight,
                            zorder=6,
                        )
            elif show_letters:
                # Mismatch-only view: crisp 1-bp bars when zoomed out, coloured
                # letters with subtle legibility halo when zoomed in.
                for pos, base in sorted(r.mismatches.items()):
                    if s <= pos < e:
                        mcol = _mismatch_letter_color(
                            region.chrom, pos, base, base_colors, ref_obj, mismatch_colors
                        )
                        if mism_as_bars:
                            mism_bar_patches.append(
                                mpatches.Rectangle((pos, row - row_half), 1.0, 2 * row_half)
                            )
                            mism_bar_colors.append(mcol)
                        else:
                            ax.text(
                                pos + 0.5,
                                row,
                                base,
                                ha="center",
                                va="center",
                                fontsize=eff_base_fs,
                                color=mcol,
                                weight="bold",
                                zorder=6,
                            )
    finally:
        if owned_ref and ref_obj is not None:
            ref_obj.close()

    # Batch-add geometry collections for fast rendering even with deep pileups.
    if clip_patches:
        ax.add_collection(
            mcollections.PatchCollection(
                clip_patches,
                facecolor=soft_clip_color,
                edgecolor="none",
                alpha=0.8,
                zorder=1,
            )
        )
    if body_patches:
        ax.add_collection(
            mcollections.PatchCollection(
                body_patches,
                facecolors=body_facecolors,
                edgecolors="none" if dense_pileup else body_edgecolors,
                linewidth=0.0 if dense_pileup else 0.35,
                alpha=body_alpha,
                zorder=2,
            )
        )
    if mism_bar_patches:
        ax.add_collection(
            mcollections.PatchCollection(
                mism_bar_patches,
                facecolors=mism_bar_colors,
                edgecolor="none",
                alpha=0.95,
                zorder=4,
            )
        )
    if intron_segs:
        ax.add_collection(
            mcollections.LineCollection(
                intron_segs,
                colors=intron_colors,
                linewidths=0.9,
                alpha=min(1.0, body_alpha) * 0.9,
                zorder=2,
            )
        )
    if del_segs:
        ax.add_collection(
            mcollections.LineCollection(
                del_segs,
                colors=deletion_color,
                linewidths=2.0,
                zorder=3,
            )
        )
    if highlight_patches:
        ax.add_collection(
            mcollections.PatchCollection(
                highlight_patches,
                facecolor="none",
                edgecolor=highlight_color,
                linewidth=1.8,
                zorder=5,
            )
        )

    # ---- mate-pair links -------------------------------------------------
    if link_mates:
        by_name: Dict[str, List[int]] = {}
        for idx, r in enumerate(reads):
            by_name.setdefault(r.name, []).append(idx)
        mate_segs: List[List[Tuple[float, float]]] = []
        left_fwd_x, left_fwd_y, left_rev_x, left_rev_y = [], [], [], []
        right_fwd_x, right_fwd_y, right_rev_x, right_rev_y = [], [], [], []
        for name, idxs in by_name.items():
            if len(idxs) < 2:
                continue
            idxs = [i for i in idxs if i in mapping]
            if len(idxs) < 2:
                continue
            i1, i2 = idxs[0], idxs[1]
            r1, r2 = reads[i1], reads[i2]
            row1, row2 = mapping[i1], mapping[i2]
            s1, e1 = clipped[i1]
            s2, e2 = clipped[i2]
            if (s1, e1) <= (s2, e2):
                xl, yl, left_r, right_r = e1, row1, r1, r2
                xr, yr = s2, row2
            else:
                xl, yl, left_r, right_r = e2, row2, r2, r1
                xr, yr = s1, row1
            if xr < xl and yl == yr:
                continue  # overlapping mates on the same row need no backward line
            mate_segs.append([(xl, yl), (xr, yr)])
            if not left_r.is_reverse:
                left_fwd_x.append(xl)
                left_fwd_y.append(yl)
            else:
                left_rev_x.append(xl)
                left_rev_y.append(yl)
            if not right_r.is_reverse:
                right_fwd_x.append(xr)
                right_fwd_y.append(yr)
            else:
                right_rev_x.append(xr)
                right_rev_y.append(yr)
        if mate_segs:
            eff_mate_col = mate_color or get_theme().neutral
            ax.add_collection(
                mcollections.LineCollection(
                    mate_segs, colors=eff_mate_col, linewidths=0.72, alpha=0.52, zorder=1
                )
            )
            ms = max(2.0, min(3.4, eff_base_fs * 0.36))
            if left_fwd_x:
                ax.plot(left_fwd_x, left_fwd_y, ls="none", marker=">", ms=ms, color=eff_mate_col, alpha=0.72, zorder=2)
            if left_rev_x:
                ax.plot(left_rev_x, left_rev_y, ls="none", marker="<", ms=ms, color=eff_mate_col, alpha=0.72, zorder=2)
            if right_fwd_x:
                ax.plot(right_fwd_x, right_fwd_y, ls="none", marker="<", ms=ms, color=eff_mate_col, alpha=0.72, zorder=2)
            if right_rev_x:
                ax.plot(right_rev_x, right_rev_y, ls="none", marker=">", ms=ms, color=eff_mate_col, alpha=0.72, zorder=2)

    if n_used:
        ax.set_ylim(n_used - 0.5, -0.5)  # row 0 on top
    else:
        ax.set_ylim(-0.5, 0.5)

    # Subtle group dividers and inline group pills when reads are clustered.
    if group_by != "none" and group_keys is not None and n_used > 0:
        group_rows: Dict[object, List[int]] = {}
        for idx, r in enumerate(reads):
            row = mapping.get(idx)
            if row is None:
                continue
            s, e = clipped[idx]
            if e - s < 1:
                continue
            group_rows.setdefault(group_keys[idx], []).append(row)
        spans = sorted(
            ((min(rs), max(rs), g) for g, rs in group_rows.items() if rs),
            key=lambda item: item[0],
        )
        t = get_theme()
        trans_y = ax.get_yaxis_transform()
        for gi, (rmin, rmax, glabel) in enumerate(spans):
            if gi > 0:
                ax.axhline(
                    rmin - 0.5,
                    color=t.group_divider,
                    ls=(0, (3, 2)),
                    lw=0.8,
                    alpha=0.9,
                    zorder=4,
                )
            if len(spans) > 1 and (rmax - rmin + 1) >= 2 and not show_all_bases:
                disp = "unassigned" if glabel == "__none__" else str(glabel)
                ax.text(
                    0.006,
                    rmin + 0.15,
                    disp,
                    transform=trans_y,
                    ha="left",
                    va="top",
                    fontsize=_fs(8.4),
                    color=t.text_soft,
                    bbox=dict(
                        boxstyle="round,pad=0.12,rounding_size=0.25",
                        facecolor=t.badge_bg,
                        edgecolor=t.spine,
                        linewidth=0.5,
                        alpha=0.88,
                    ),
                    zorder=7,
                )

    ax.set_yticks([])
    _tlabel(ax, f"{n_drawn} reads")
    return n_used


def draw_coverage_track(
    ax,
    depths: np.ndarray,
    region: Region,
    fill_color: Optional[str] = None,
    mismatch_counts: Optional[np.ndarray] = None,
    mismatch_color: Optional[str] = None,
    ylabel: str = "depth",
    ymax: Optional[float] = None,
) -> float:
    """Draw per-base coverage as a stepped area plot, plus (optionally) red
    tick bars for positions where reads mismatch the reference ('variant
    pile'). ``ymax`` fixes the top of the y-axis (None = autoscale to the max
    depth). Returns the max depth (for shared y-axis auto-scaling)."""
    t = get_theme()
    fill_color = fill_color or t.coverage
    mismatch_color = mismatch_color or t.accent
    n = region.length
    vals = np.nan_to_num(np.asarray(depths, dtype=float))
    x = np.arange(region.start, region.end, dtype=float) + 0.5

    # luminous 3-stop vertical gradient + dual-stroke crown
    if n:
        _gradient_area(ax, x, vals, fill_color, zorder=1)
        edges = np.arange(region.start, region.end + 1, dtype=float)
        y_step = np.append(vals, vals[-1])
        ax.step(edges, y_step, where="post", color=fill_color, lw=2.8, alpha=0.14, zorder=2)
        ax.step(edges, y_step, where="post", color=fill_color, lw=1.25, zorder=3)
    max_val = float(vals.max()) if n else 0.0
    top = float(ymax) if ymax is not None else max(max_val, 1.0)
    ax.set_ylim(0, max(top, 1e-9))

    if mismatch_counts is not None and mismatch_counts.any():
        pos = np.nonzero(mismatch_counts)[0]
        heights = mismatch_counts[pos]
        ax.vlines(
            x[pos],
            [0] * len(pos),
            heights,
            color=mismatch_color,
            lw=1.4,
            zorder=3,
        )

    ax.set_yticks([])
    _range_badge(ax, 0.0, top)
    _tlabel(ax, ylabel)
    return max_val


def draw_sequence_track(
    ax,
    seq: str,
    region: Region,
    base_colors: Optional[Dict[str, str]] = None,
    base_fontsize: float = 11.0,
    min_px_per_char: float = 7.5,
) -> None:
    """Draw the reference nucleotide sequence on its own thin row.

    Letters are only drawn when the axis is wide enough to give each base
    ``min_px_per_char`` pixels (i.e. base resolution); otherwise a plain
    baseline is drawn so letters never overlap (IGV shows the sequence only at
    base resolution).
    """
    base_colors = base_colors or BASE_COLORS
    renderer = _get_renderer(ax.figure)
    try:
        if renderer is not None:
            ax_width_px = ax.get_window_extent(renderer).width
        else:
            ax_width_px = ax.get_position().width * ax.figure.get_figwidth() * ax.figure.dpi
    except Exception:
        ax_width_px = float("inf")
    legible = len(seq) * min_px_per_char <= ax_width_px

    if not legible:
        ax.plot([region.start, region.end], [0, 0], color=REF_BASE, lw=1.2, zorder=1)
        ax.set_xlim(region.start, region.end)
        ax.set_ylim(-0.4, 0.4)
        ax.set_yticks([])
        _tlabel(ax, "ref")
        return
    for i, base in enumerate(seq.upper()):
        if base not in base_colors:
            base = "N"
        pos = region.start + i
        ax.text(
            pos + 0.5,
            0,
            base,
            ha="center",
            va="center",
            fontsize=_fs(base_fontsize),
            color=base_colors.get(base, "#333333"),
            family="monospace",
            weight="bold",
            zorder=4,
        )
    ax.set_xlim(region.start, region.end)
    ax.set_ylim(-0.6, 0.6)
    ax.set_yticks([])
    _tlabel(ax, "ref")


def draw_sashimi_track(
    ax,
    counts: Dict[Tuple[int, int], int],
    region: Region,
    arc_color: Optional[str] = None,
    min_counts: int = 1,
    max_height: float = 1.0,
    label_fontsize: float = 9.5,
    thickness: Tuple[float, float] = (1.0, 4.0),
    jitter: float = 0.04,
) -> float:
    """Draw RNA-seq splice-junction arcs (sashimi plot).

    Junctions are drawn as dome-shaped cubic Bezier arcs (the IGV/ggsashimi
    convention): arc **thickness** scales with the number of supporting reads
    and arc **height** scales with the intron distance. Counts are labelled
    near each arc's peak. A deterministic jitter keeps nearby arcs separable.

    ``counts`` maps ``(skipped_start, skipped_end) -> n_supporting_reads`` (as
    returned by :func:`igvplot.reads.junction_counts`).

    Returns the maximum arc height used.
    """
    arc_color = arc_color or get_theme().accent
    items = []
    for (s, e), cnt in sorted(counts.items(), key=lambda kv: (kv[0][0], kv[0][1])):
        if cnt < min_counts:
            continue
        s = max(s, region.start)
        e = min(e, region.end)
        if e - s >= 1:
            items.append((s, e, cnt))
    if not items:
        ax.axis("off")
        return 0.0

    max_count = max(max(cnt for _, _, cnt in items), 1)
    largest_span = max(e - s for s, e, _ in items)
    lw_min, lw_max = thickness
    t_cur = get_theme()
    veil_patches: List[mpatches.PathPatch] = []
    glow_patches: List[mpatches.PathPatch] = []
    glow_lws: List[float] = []
    arc_patches: List[mpatches.PathPatch] = []
    arc_lws: List[float] = []

    for i, (s, e, cnt) in enumerate(items):
        span = e - s
        # arc height proportional to intron distance, normalised so the
        # largest junction fills the track (no dead headroom)
        h = max_height * (span / largest_span) if largest_span else max_height
        # deterministic jitter around the height to reduce overdraw
        h *= 1.0 + jitter * ((i % 3) - 1)

        # line thickness proportional to read support
        lw = lw_min + (lw_max - lw_min) * (cnt / max_count)

        # A cubic Bezier with endpoints at y=0 and symmetric control points at
        # y=h_ctrl peaks at exactly 0.75 * h_ctrl; scale control height so the
        # drawn arc apex matches ``h`` cleanly without wasted headroom.
        h_ctrl = h / 0.75
        verts = [
            (s, 0.0),
            (s, h_ctrl),
            (e, h_ctrl),
            (e, 0.0),
        ]
        codes = [
            mpl.path.Path.MOVETO,
            mpl.path.Path.CURVE4,
            mpl.path.Path.CURVE4,
            mpl.path.Path.CURVE4,
        ]
        path = mpl.path.Path(verts, codes)
        veil_patches.append(mpatches.PathPatch(path))
        glow_patches.append(mpatches.PathPatch(path))
        glow_lws.append(lw + 2.8)
        arc_patches.append(mpatches.PathPatch(path))
        arc_lws.append(lw)

        ax.text(
            (s + e) / 2.0,
            h + max_height * 0.04,
            str(cnt),
            ha="center",
            va="bottom",
            fontsize=_fs(max(9.2, label_fontsize)),
            color=arc_color,
            weight="bold",
            bbox=dict(
                boxstyle="round,pad=0.18,rounding_size=0.35",
                facecolor=t_cur.badge_bg,
                edgecolor=mcolors.to_rgba(arc_color, 0.38),
                linewidth=0.6,
                alpha=0.94,
            ),
            zorder=4,
        )

    if veil_patches:
        ax.add_collection(
            mcollections.PatchCollection(
                veil_patches,
                facecolor=mcolors.to_rgba(arc_color, 0.045),
                edgecolor="none",
                zorder=1,
            )
        )
        ax.add_collection(
            mcollections.PatchCollection(
                glow_patches,
                facecolor="none",
                edgecolor=arc_color,
                linewidths=glow_lws,
                alpha=0.14,
                capstyle="round",
                zorder=1.8,
            )
        )
        ax.add_collection(
            mcollections.PatchCollection(
                arc_patches,
                facecolor="none",
                edgecolor=arc_color,
                linewidths=arc_lws,
                alpha=0.92,
                capstyle="round",
                zorder=2,
            )
        )

    ax.set_ylim(-0.04, max_height * 1.32)
    ax.set_yticks([])
    _tlabel(ax, "junction")
    return max_height


def draw_sashimi_overlay_track(
    ax,
    sample_data,
    region: Region,
    max_height: float = 1.0,
    thickness: Tuple[float, float] = (1.0, 4.0),
    label_fontsize: float = 9.5,
) -> float:
    """Draw comparison sashimi arcs from several samples on one track.

    ``sample_data`` is a list of ``(color, label, counts)`` where ``counts`` is
    a ``{(splice_start, splice_end): n_reads}`` mapping. Each sample is drawn in
    its own colour in a vertically-stacked band, so junction usage can be
    compared across conditions/replicates (ggsashimi-style).

    Returns the height used.
    """
    if not sample_data:
        ax.axis("off")
        return 0.0
    n = len(sample_data)
    band = max_height / max(n, 1)
    max_count = max(
        max((c for _c, _l, counts in sample_data for c in counts.values()), default=1),
        1,
    )
    lw_min, lw_max = thickness
    for si, (color, label, counts) in enumerate(sample_data):
        base = (n - 1 - si) * band  # first sample on top
        hb = band * 0.92
        hb_ctrl = hb / 0.75
        for (s, e), cnt in sorted(counts.items(), key=lambda kv: (kv[0][0], kv[0][1])):
            s = max(s, region.start)
            e = min(e, region.end)
            if e - s < 1:
                continue
            lw = lw_min + (lw_max - lw_min) * (cnt / max_count)
            verts = [(s, base), (s, base + hb_ctrl), (e, base + hb_ctrl), (e, base)]
            codes = [
                mpl.path.Path.MOVETO,
                mpl.path.Path.CURVE4,
                mpl.path.Path.CURVE4,
                mpl.path.Path.CURVE4,
            ]
            ax.add_patch(
                mpl.patches.PathPatch(
                    mpl.path.Path(verts, codes),
                    facecolor="none",
                    lw=lw,
                    edgecolor=color,
                    alpha=0.9,
                    zorder=2 + si,
                )
            )
            ax.text(
                (s + e) / 2.0,
                base + hb * 0.55,
                str(cnt),
                ha="center",
                va="center",
                fontsize=_fs(label_fontsize - 2),
                color=color,
                weight="bold",
                path_effects=[mpatheffects.withStroke(linewidth=2.0, foreground=get_theme().halo)],
                zorder=3 + si,
            )
        # sample label on the left of its band
        ax.text(
            region.start,
            base + hb * 0.5,
            label,
            ha="left",
            va="center",
            fontsize=_fs(label_fontsize - 2),
            color=color,
            zorder=6,
        )
    ax.set_ylim(-0.05, n * band + 0.05)
    ax.set_yticks([])
    _tlabel(ax, "junction")
    return float(n * band)


def draw_interaction_arc(
    ax,
    start: float,
    end: float,
    region: Region,
    color: str = SASHIMI,
    strength: float = 1.0,
    max_height: float = 1.0,
    label_fontsize: float = 9.5,
) -> None:
    """Draw a single dome-shaped interaction arc between two positions."""
    s = max(start, region.start)
    e = min(end, region.end)
    if e - s < 1:
        return
    h = max_height * strength
    h_ctrl = h / 0.75
    verts = [(s, 0.0), (s, h_ctrl), (e, h_ctrl), (e, 0.0)]
    codes = [
        mpl.path.Path.MOVETO,
        mpl.path.Path.CURVE4,
        mpl.path.Path.CURVE4,
        mpl.path.Path.CURVE4,
    ]
    path = mpl.path.Path(verts, codes)
    ax.add_patch(
        mpl.patches.PathPatch(
            path,
            facecolor=mcolors.to_rgba(color, 0.04),
            edgecolor="none",
            zorder=1,
        )
    )
    ax.add_patch(
        mpl.patches.PathPatch(
            path,
            facecolor="none",
            lw=4.2,
            edgecolor=color,
            alpha=0.14,
            capstyle="round",
            zorder=1.8,
        )
    )
    ax.add_patch(
        mpl.patches.PathPatch(
            path,
            facecolor="none",
            lw=1.7,
            edgecolor=color,
            alpha=0.92,
            capstyle="round",
            zorder=2,
        )
    )
    if strength > 1.5:
        t_cur = get_theme()
        ax.text(
            (s + e) / 2.0,
            h + max_height * 0.04,
            f"{strength:.0f}",
            ha="center",
            va="bottom",
            fontsize=_fs(max(7.6, label_fontsize - 1.6)),
            color=color,
            weight="bold",
            bbox=dict(
                boxstyle="round,pad=0.15,rounding_size=0.35",
                facecolor=t_cur.badge_bg,
                edgecolor=mcolors.to_rgba(color, 0.35),
                linewidth=0.55,
                alpha=0.92,
            ),
            zorder=4,
        )


def draw_base_mod_track(
    ax,
    mods: Dict[int, tuple],
    region: Region,
    label_fontsize: float = 10.5,
    marker_size: float = 90,
) -> None:
    """Draw a strand-aware base-modification track.

    ``mods`` maps 0-based position -> ``(strand, label, color)``. Each site is
    drawn as a coloured triangle (up for + strand, down for - strand) with its
    label above. Used for m6A / m5C / etc. modification sites (the "base mod"
    track in IGV).
    """
    if not mods:
        ax.axis("off")
        return
    ax.axhline(0.0, color=get_theme().spine, lw=0.7, zorder=1)
    fwd_x, fwd_y, fwd_c = [], [], []
    rev_x, rev_y, rev_c = [], [], []
    halo_pe = [mpatheffects.withStroke(linewidth=2.0, foreground=get_theme().halo)]
    for pos, vals in sorted(mods.items()):
        if not region.overlaps(pos, pos + 1):
            continue
        strand, label, color = vals
        is_fwd = strand >= 0
        if is_fwd:
            fwd_x.append(pos + 0.5)
            fwd_y.append(0.22)
            fwd_c.append(color)
        else:
            rev_x.append(pos + 0.5)
            rev_y.append(-0.22)
            rev_c.append(color)
        ax.text(
            pos + 0.5,
            0.50 if is_fwd else -0.50,
            label,
            ha="center",
            va="bottom" if is_fwd else "top",
            fontsize=_fs(max(8.0, label_fontsize - 1.0)),
            color=color,
            weight="bold",
            path_effects=halo_pe,
            zorder=5,
        )
    if fwd_x:
        ax.scatter(fwd_x, fwd_y, marker="^", c=fwd_c, s=marker_size * 0.72, zorder=4)
    if rev_x:
        ax.scatter(rev_x, rev_y, marker="v", c=rev_c, s=marker_size * 0.72, zorder=4)
    ax.set_xlim(region.start, region.end)
    ax.set_ylim(-1.18, 1.18)
    ax.set_yticks([])
    _tlabel(ax, "bases")


def draw_sites(
    axes,
    region,
    sites: Dict[int, str],
    color: Optional[str] = None,
    label_color: Optional[str] = None,
    label_fontsize: float = 9.5,
    site_colors: Optional[Dict[int, str]] = None,
) -> None:
    """Draw vertical site markers across all stacked axes, with level-stacking
    of their labels so close sites do not overlap (mirrors dna_features_viewer's
    annotation layout). ``sites`` maps 0-based position -> label."""
    if not sites:
        return
    t = get_theme()
    color = color or t.neutral
    label_color = label_color or t.text_soft
    items = sorted(sites.items())
    ax = axes[0]
    renderer = _get_renderer(ax.figure)
    x0, x1 = ax.get_xlim()
    if renderer is not None:
        ax_bbox = ax.get_window_extent(renderer)
        axwidth_pts = max(float(ax_bbox.width), 1.0)
        axheight_pts = max(float(ax_bbox.height), 1.0)
    else:
        pos_box = ax.get_position()
        axwidth_pts = max(float(pos_box.width * ax.figure.get_figwidth() * 72.0), 1.0)
        axheight_pts = max(float(pos_box.height * ax.figure.get_figheight() * 72.0), 1.0)

    # measured width in data units + generous pill margin so close site pills
    # automatically stack onto clean levels and never overlap
    eff_site_fs = _fs(max(9.5, label_fontsize))
    pad_pts = eff_site_fs * 1.25

    def label_width_data(label: str) -> float:
        if renderer is not None:
            t_tmp = ax.text(0, 0, label, fontsize=eff_site_fs, weight="bold")
            w_pts = t_tmp.get_window_extent(renderer=renderer).width + pad_pts
            t_tmp.remove()
        else:
            w_pts = len(str(label)) * eff_site_fs * 0.66 + pad_pts
        return w_pts * (x1 - x0) / axwidth_pts

    # Position labels in axes-fraction y above the top track so inverted axes
    # (e.g. reads) or tiny/huge y-scales never misplace site annotations.
    trans = ax.get_xaxis_transform()
    line_step_ax = (eff_site_fs * 1.65) / axheight_pts
    base_y_ax = 1.0 + max(0.07, (eff_site_fs * 0.55) / axheight_pts)

    # level -> rightmost occupied data x on that label row
    row_rights: List[float] = []
    line_segs: List[List[Tuple[float, float]]] = []
    line_cols: List[str] = []
    pin_x: List[float] = []
    pin_y: List[float] = []
    pin_cols: List[str] = []

    for pos, label in items:
        cx = pos + 0.5
        if not (region.start <= pos < region.end):
            continue
        scolor = (site_colors or {}).get(pos, color)
        lcolor = (site_colors or {}).get(pos, label_color)
        half = label_width_data(label) / 2
        left = cx - half
        # pick the first row that is clear of the label to its left
        level = 0
        for i, right in enumerate(row_rights):
            if left > right:
                level = i
                break
            level = i + 1
        if level >= len(row_rights):
            row_rights.append(cx + half)
        else:
            row_rights[level] = max(row_rights[level], cx + half)

        y = base_y_ax + level * line_step_ax
        line_segs.append([(cx, 0.0), (cx, 1.0)])
        line_cols.append(scolor)
        pin_x.append(cx)
        pin_y.append(y)
        pin_cols.append(scolor)
        ax.text(
            cx,
            y + line_step_ax * 0.22,
            label,
            ha="center",
            va="bottom",
            fontsize=eff_site_fs,
            color=lcolor,
            weight="bold",
            transform=trans,
            clip_on=False,
            bbox=dict(
                boxstyle="round,pad=0.18,rounding_size=0.35",
                facecolor=t.badge_bg,
                edgecolor=mcolors.to_rgba(scolor, 0.38),
                linewidth=0.6,
                alpha=0.94,
            ),
            zorder=9,
        )

    if line_segs:
        for a in axes:
            a.add_collection(
                mcollections.LineCollection(
                    line_segs,
                    colors=line_cols,
                    linestyles=(0, (2.5, 2.5)),
                    linewidths=0.85,
                    alpha=0.50,
                    transform=a.get_xaxis_transform(),
                    zorder=0.5,
                )
            )
        ax.scatter(
            pin_x,
            pin_y,
            s=22,
            c=pin_cols,
            edgecolors=t.facecolor,
            linewidths=1.0,
            transform=trans,
            clip_on=False,
            zorder=8,
            alpha=0.95,
        )

