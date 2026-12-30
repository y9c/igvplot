"""Additional publication-grade genomic track primitives.

Implements six high-value visualisations that share igvplot's coordinate system
and :class:`~igvplot.theme.Theme` styling:

1. :func:`draw_ideogram_track` — chromosome ideogram with Giemsa bands & locus box
2. :func:`draw_heatmap_track` — multi-row genomic signal heatmap (ATAC/ChIP/scRNA)
3. :func:`draw_lollipop_track` — stem-and-head mutation/modification needle plot
4. :func:`draw_manhattan_track` — LocusZoom-style regional association scatter
5. :func:`draw_base_composition_track` — per-base A/C/G/T stacked composition bars
6. :func:`draw_transcripts_track` — classic CDS/UTR/intron-arrow isoform structure
"""
from __future__ import annotations

from typing import Dict, List, Optional, Sequence, Tuple, Union

import matplotlib.collections as mcollections
import matplotlib.colors as mcolors
import matplotlib.patches as mpatches
import matplotlib.patheffects as mpatheffects
import numpy as np

from .plot import _format_scale_val, _fs, _get_renderer, _range_badge, _shade_color, _tlabel
from .reads import BASE_COLORS
from .region import Region
from .theme import Theme, get_theme

__all__ = [
    "draw_ideogram_track",
    "draw_heatmap_track",
    "draw_lollipop_track",
    "draw_manhattan_track",
    "draw_base_composition_track",
    "draw_transcripts_track",
    "draw_methylation_track",
    "draw_cnv_track",
    "draw_conservation_track",
    "draw_domains_track",
    "draw_baf_track",
    "draw_coverage_diff_track",
]


def _human_bp(n: float) -> str:
    n = float(n)
    if n >= 1_000_000:
        return f"{n / 1_000_000:.2f} Mb"
    if n >= 1000:
        return f"{n / 1000:.1f} kb"
    return f"{int(round(n))} bp"


def _text_width_data(ax, text: str, fontsize: float, region: Region, pad_pts: float = 4.0) -> float:
    """Estimate the rendered width of ``text`` in genomic data units."""
    renderer = _get_renderer(ax.figure)
    if renderer is not None:
        ax_w_pts = max(float(ax.get_window_extent(renderer).width), 1.0)
        tmp = ax.text(0, 0, text, fontsize=fontsize, weight="bold")
        w_pts = float(tmp.get_window_extent(renderer=renderer).width) + pad_pts
        tmp.remove()
    else:
        pos_box = ax.get_position()
        ax_w_pts = max(float(pos_box.width * ax.figure.get_figwidth() * 72.0), 1.0)
        w_pts = len(str(text)) * fontsize * 0.64 + pad_pts
    return w_pts * max(region.length, 1) / ax_w_pts


# --------------------------------------------------------------------------- #
# 1. Chromosome Ideogram (non-shared x-axis showing full chromosome context)
# --------------------------------------------------------------------------- #
_STAIN_ALPHA = {
    "gneg": 0.0,
    "gpos25": 0.25,
    "gpos50": 0.50,
    "gpos75": 0.72,
    "gpos100": 0.92,
    "acen": 0.85,
    "gvar": 0.45,
    "stalk": 0.35,
}


def draw_ideogram_track(
    ax,
    region: Region,
    chrom_length: Optional[int] = None,
    bands: Optional[Sequence[Tuple[int, int, str]]] = None,
    centromere: Optional[Tuple[int, int]] = None,
    ylabel: Optional[str] = None,
    show_coords: bool = True,
    theme: Optional[Theme] = None,
) -> None:
    """Draw a chromosome ideogram with G-bands, centromere pinch, and a red
    viewport box marking ``region``."""
    t = get_theme(theme)
    clen = int(chrom_length) if chrom_length is not None else max(region.end * 2, region.end + 1000)
    clen = max(clen, region.end, 1)

    if centromere is None:
        c0 = int(clen * 0.36)
        c1 = int(clen * 0.41)
    else:
        c0 = max(0, min(int(centromere[0]), clen))
        c1 = max(c0, min(int(centromere[1]), clen))

    # Default rhythmic Giemsa-like bands when no cytoBand table is supplied
    if bands is None:
        stains = [
            "gneg", "gpos50", "gneg", "gpos75", "gneg", "gpos25",
            "acen",
            "gneg", "gpos100", "gneg", "gpos50", "gneg", "gpos75", "gneg", "gpos25", "gneg",
        ]
        edges = np.linspace(0, clen, len(stains) + 1)
        bands = [(int(edges[i]), int(edges[i + 1]), stains[i]) for i in range(len(stains))]

    h = 0.42
    # Two arms (p-arm and q-arm) with rounded ends and centromere pinch
    p_box = None
    if c0 > 0:
        p_box = mpatches.FancyBboxPatch(
            (0, -h),
            c0,
            2 * h,
            boxstyle=f"round,pad=0,rounding_size={h * 0.85}",
            facecolor=t.ideogram_band_light,
            edgecolor=t.ideogram_border,
            linewidth=0.9,
            zorder=2,
        )
        ax.add_patch(p_box)
    q_box = None
    if c1 < clen:
        q_box = mpatches.FancyBboxPatch(
            (c1, -h),
            clen - c1,
            2 * h,
            boxstyle=f"round,pad=0,rounding_size={h * 0.85}",
            facecolor=t.ideogram_band_light,
            edgecolor=t.ideogram_border,
            linewidth=0.9,
            zorder=2,
        )
        ax.add_patch(q_box)

    # Centromere hourglass connector (neutral tone so the red viewport box owns focus)
    if c1 > c0:
        cmid = (c0 + c1) / 2.0
        cen_poly = mpatches.Polygon(
            [
                (c0, -h * 0.85),
                (cmid, -h * 0.25),
                (c1, -h * 0.85),
                (c1, h * 0.85),
                (cmid, h * 0.25),
                (c0, h * 0.85),
            ],
            closed=True,
            facecolor=t.ideogram_centromere,
            edgecolor=t.ideogram_border,
            linewidth=0.7,
            alpha=0.9,
            zorder=3,
        )
        ax.add_patch(cen_poly)

    # G-bands batched into one PatchCollection per arm (fast + compact SVG/PDF)
    dark_rgba = mcolors.to_rgba(t.ideogram_band_dark)
    p_rects, p_cols = [], []
    q_rects, q_cols = [], []
    for bs, be, stain in bands:
        alpha = _STAIN_ALPHA.get(str(stain).lower(), 0.35)
        if alpha <= 0 or be <= bs or str(stain).lower() == "acen":
            continue
        col = (dark_rgba[0], dark_rgba[1], dark_rgba[2], alpha)
        if p_box is not None and be <= c0:
            p_rects.append(mpatches.Rectangle((bs, -h), be - bs, 2 * h))
            p_cols.append(col)
        elif q_box is not None and bs >= c1:
            q_rects.append(mpatches.Rectangle((bs, -h), be - bs, 2 * h))
            q_cols.append(col)
    if p_rects:
        pc_p = mcollections.PatchCollection(p_rects, facecolors=p_cols, edgecolor="none", zorder=2.5)
        pc_p.set_clip_path(p_box)
        ax.add_patch(p_box) if p_box not in ax.patches else None
        ax.add_collection(pc_p)
    if q_rects:
        pc_q = mcollections.PatchCollection(q_rects, facecolors=q_cols, edgecolor="none", zorder=2.5)
        pc_q.set_clip_path(q_box)
        ax.add_collection(pc_q)

    # Viewport indicator box (minimum visible width so tiny windows stay crisp)
    min_w = clen * 0.012
    vis_w = max(region.length, min_w)
    vis_center = (region.start + region.end) / 2.0
    vis_left = max(0.0, min(clen - vis_w, vis_center - vis_w / 2.0))
    ax.add_patch(
        mpatches.Rectangle(
            (vis_left, -h * 1.40),
            vis_w,
            2 * h * 1.40,
            facecolor=mcolors.to_rgba(t.ideogram_highlight, 0.16),
            edgecolor=t.ideogram_highlight,
            linewidth=1.5,
            zorder=5,
        )
    )

    if show_coords:
        coord_txt = (
            f"{region.chrom}:{region.start + 1:,}-{region.end:,}  ({_human_bp(region.length)})"
        )
        ax.text(
            1.0,
            1.02,
            coord_txt,
            transform=ax.transAxes,
            ha="right",
            va="bottom",
            fontsize=_fs(9.5),
            color=t.text_soft,
            zorder=6,
        )

    ax.set_xlim(-clen * 0.01, clen * 1.01)
    ax.set_ylim(-1.05, 1.05)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ("top", "right", "bottom", "left"):
        ax.spines[sp].set_visible(False)
    _tlabel(ax, ylabel if ylabel is not None else region.chrom, fontsize=11.0)


# --------------------------------------------------------------------------- #
# 2. Multi-row Genomic Signal Heatmap (e.g. multi-sample ATAC/ChIP/scRNA)
# --------------------------------------------------------------------------- #
def draw_heatmap_track(
    ax,
    matrix,
    region: Region,
    row_labels: Optional[Sequence[str]] = None,
    cmap: Optional[str] = None,
    vmin: Optional[float] = None,
    vmax: Optional[float] = None,
    ylabel: str = "",
    interpolation: str = "nearest",
    show_colorbar: bool = True,
    theme: Optional[Theme] = None,
) -> None:
    """Draw an ``(n_rows, n_bins)`` genomic signal heatmap aligned to ``region``."""
    t = get_theme(theme)
    eff_cmap = cmap or t.heatmap_cmap
    mat = np.asarray(matrix, dtype=float)
    if mat.ndim != 2 or mat.shape[0] == 0 or mat.shape[1] == 0:
        raise ValueError(f"add_heatmap expects a non-empty 2-D array, got shape {mat.shape}")

    n_rows = mat.shape[0]
    finite = mat[np.isfinite(mat)]
    if finite.size == 0:
        lo = 0.0 if vmin is None else float(vmin)
        hi = 1.0 if vmax is None else float(vmax)
    else:
        lo = float(finite.min()) if vmin is None else float(vmin)
        hi = float(finite.max()) if vmax is None else float(vmax)
    if hi <= lo:
        hi = lo + 1e-6

    im = ax.imshow(
        mat,
        aspect="auto",
        cmap=eff_cmap,
        vmin=lo,
        vmax=hi,
        interpolation=interpolation,
        extent=[region.start, region.end, n_rows - 0.5, -0.5],
        origin="upper",
        zorder=1,
    )

    # Subtle horizontal separators batched into a single LineCollection
    if n_rows > 1 and n_rows <= 30:
        sep_segs = [
            [(region.start, r + 0.5), (region.end, r + 0.5)]
            for r in range(n_rows - 1)
        ]
        ax.add_collection(
            mcollections.LineCollection(
                sep_segs, colors=t.facecolor, linewidths=0.6, alpha=0.8, zorder=2
            )
        )

    if row_labels is not None and len(row_labels) == n_rows:
        ax.set_yticks(np.arange(n_rows))
        ax.set_yticklabels(list(row_labels), fontsize=_fs(9.4), color=t.text)
        ax.tick_params(axis="y", length=0, pad=5)
    else:
        ax.set_yticks([])

    if ylabel:
        _tlabel(ax, ylabel)

    if show_colorbar:
        # Compact vertical colorbar tucked inside the right margin of the axis
        cax = ax.inset_axes([1.008, 0.12, 0.011, 0.76])
        cb = ax.figure.colorbar(im, cax=cax, orientation="vertical")
        cb.outline.set_edgecolor(t.spine)
        cb.outline.set_linewidth(0.5)
        cb.set_ticks([lo, hi])
        cb.set_ticklabels([_format_scale_val(lo), _format_scale_val(hi)])
        cb.ax.tick_params(labelsize=_fs(8.4), length=2, pad=2, colors=t.text_soft)


# --------------------------------------------------------------------------- #
# 3. Lollipop / Needle Plot (mutations, RNA mods, eQTL effects)
# --------------------------------------------------------------------------- #
def _normalise_lollipop_sites(sites, default_color: str) -> List[Tuple[int, float, str, str]]:
    out: List[Tuple[int, float, str, str]] = []
    if hasattr(sites, "items"):
        for pos, val in sites.items():
            if isinstance(val, (tuple, list)):
                v = float(val[0])
                lab = str(val[1]) if len(val) > 1 and val[1] is not None else ""
                col = str(val[2]) if len(val) > 2 and val[2] is not None else default_color
            else:
                v, lab, col = float(val), "", default_color
            out.append((int(pos), v, lab, col))
    else:
        for item in sites:
            pos = int(item[0])
            v = float(item[1])
            lab = str(item[2]) if len(item) > 2 and item[2] is not None else ""
            col = str(item[3]) if len(item) > 3 and item[3] is not None else default_color
            out.append((pos, v, lab, col))
    return sorted(out, key=lambda x: x[0])


def draw_lollipop_track(
    ax,
    sites,
    region: Region,
    color: Optional[str] = None,
    ylabel: str = "score",
    ymax: Optional[float] = None,
    ymin: Optional[float] = None,
    baseline: float = 0.0,
    size_scale: float = 1.0,
    show_labels: bool = True,
    theme: Optional[Theme] = None,
) -> None:
    """Draw a stem-and-head lollipop plot for point mutations, modifications,
    or directional effect sizes."""
    t = get_theme(theme)
    default_col = color or t.accent
    parsed = [
        item for item in _normalise_lollipop_sites(sites, default_col)
        if region.overlaps(item[0], item[0] + 1)
    ]

    ax.axhline(baseline, color=t.spine, lw=0.9, zorder=1)
    if not parsed:
        ax.set_xlim(region.start, region.end)
        ax.set_ylim(baseline - 0.1, baseline + 1.0)
        ax.set_yticks([])
        _tlabel(ax, ylabel)
        return

    vals = [v for _, v, _, _ in parsed]
    max_abs = max((abs(v - baseline) for v in vals), default=1.0) or 1.0
    data_lo = min(min(vals), baseline)
    data_hi = max(max(vals), baseline)
    lo = float(ymin) if ymin is not None else (data_lo - 0.22 * max_abs if data_lo < baseline else baseline)
    hi = float(ymax) if ymax is not None else (data_hi + 0.28 * max_abs if data_hi > baseline else baseline + 0.2)
    if hi <= lo:
        hi = lo + 1.0

    # Batch stems via LineCollection
    stems = [[(pos + 0.5, baseline), (pos + 0.5, v)] for pos, v, _, _ in parsed]
    stem_colors = [c for _, _, _, c in parsed]
    ax.add_collection(
        mcollections.LineCollection(stems, colors=stem_colors, linewidths=1.5, alpha=0.85, zorder=2)
    )

    xs = np.array([pos + 0.5 for pos, _, _, _ in parsed], dtype=float)
    ys = np.array(vals, dtype=float)
    sizes = np.array(
        [(36.0 + 55.0 * (abs(v - baseline) / max_abs)) * size_scale for v in vals],
        dtype=float,
    )
    ax.scatter(
        xs,
        ys,
        s=sizes,
        c=stem_colors,
        edgecolors=t.facecolor,
        linewidths=1.0,
        zorder=4,
    )

    if show_labels:
        # Smart collision-aware label placement: stagger nearby labels vertically
        # with a delicate leader line and expand y-headroom automatically.
        lbl_fs = _fs(9.4)
        span_y = hi - lo
        pad = span_y * 0.075
        tier_step = span_y * 0.19
        placed_above: List[Tuple[float, float, float]] = []  # (x0, x1, y)
        placed_below: List[Tuple[float, float, float]] = []
        leader_segs: List[List[Tuple[float, float]]] = []
        leader_cols: List[str] = []
        halo_pe = [mpatheffects.withStroke(linewidth=2.4, foreground=t.halo)]
        for pos, v, lab, col in parsed:
            if not lab:
                continue
            above = v >= baseline
            cx = pos + 0.5
            w_data = _text_width_data(ax, lab, lbl_fs, region, pad_pts=6.0)
            x0, x1 = cx - w_data / 2.0, cx + w_data / 2.0
            y_pos = v + pad if above else v - pad
            pool = placed_above if above else placed_below
            staggered = False
            for _ in range(4):
                conflict = any(
                    not (x1 <= ox0 or x0 >= ox1) and abs(y_pos - oy) < tier_step * 0.85
                    for ox0, ox1, oy in pool
                )
                if not conflict:
                    break
                y_pos = y_pos + tier_step if above else y_pos - tier_step
                staggered = True
            pool.append((x0, x1, y_pos))
            if staggered:
                leader_segs.append([(cx, v + (pad * 0.4 if above else -pad * 0.4)), (cx, y_pos)])
                leader_cols.append(col)
            if above and y_pos + tier_step * 0.9 > hi:
                hi = y_pos + tier_step * 0.9
            elif not above and y_pos - tier_step * 0.9 < lo:
                lo = y_pos - tier_step * 0.9
            ax.text(
                cx,
                y_pos,
                lab,
                ha="center",
                va="bottom" if above else "top",
                fontsize=lbl_fs,
                color=col,
                weight="bold",
                path_effects=halo_pe,
                zorder=5,
            )
        if leader_segs:
            ax.add_collection(
                mcollections.LineCollection(
                    leader_segs, colors=leader_cols, linestyles=":", linewidths=0.8, alpha=0.65, zorder=3
                )
            )

    ax.set_xlim(region.start, region.end)
    ax.set_ylim(lo, hi)
    ax.set_yticks([])
    _range_badge(ax, min(data_lo, baseline), max(data_hi, baseline))
    _tlabel(ax, ylabel)


# --------------------------------------------------------------------------- #
# 4. Regional Association / Manhattan (LocusZoom-style) Track
# --------------------------------------------------------------------------- #
def _ld_color(r2: float, ld_bins: Tuple[Tuple[float, str], ...]) -> str:
    for cut, col in ld_bins:
        if r2 >= cut:
            return col
    return ld_bins[-1][1]


def draw_manhattan_track(
    ax,
    positions: Sequence[int],
    values: Sequence[float],
    region: Region,
    is_pvalue: bool = False,
    ld: Optional[Sequence[float]] = None,
    threshold: Optional[float] = None,
    lead_pos: Optional[int] = None,
    lead_label: Optional[str] = None,
    color: Optional[str] = None,
    ylabel: str = "-log10(P)",
    ymax: Optional[float] = None,
    theme: Optional[Theme] = None,
) -> None:
    """Draw a LocusZoom-style regional association scatter track."""
    t = get_theme(theme)
    ld_bins = t.ld_bins
    pos_arr = np.asarray(positions, dtype=float)
    val_arr = np.asarray(values, dtype=float)
    if pos_arr.shape != val_arr.shape:
        raise ValueError("positions and values must have the same length")
    ld_full = None
    if ld is not None:
        ld_full = np.asarray(ld, dtype=float)
        if ld_full.shape != pos_arr.shape:
            raise ValueError("ld must have the same length as positions")
    if is_pvalue:
        val_arr = -np.log10(np.clip(val_arr, 1e-300, 1.0))

    mask = (pos_arr >= region.start) & (pos_arr < region.end) & np.isfinite(val_arr)
    px = pos_arr[mask] + 0.5
    py = val_arr[mask]
    ld_arr = ld_full[mask] if ld_full is not None else None

    if px.size == 0:
        ax.set_xlim(region.start, region.end)
        ax.set_ylim(0, 1.0)
        ax.set_yticks([])
        _tlabel(ax, ylabel)
        return

    if ld_arr is not None:
        colors = [_ld_color(float(r2), ld_bins) for r2 in ld_arr]
    else:
        colors = [color or t.primary] * px.size

    # Identify lead variant (explicit or highest y)
    if lead_pos is not None:
        lead_idx = int(np.argmin(np.abs((px - 0.5) - float(lead_pos))))
    else:
        lead_idx = int(np.argmax(py))

    # Non-lead points
    non_lead = np.arange(px.size) != lead_idx
    if non_lead.any():
        ax.scatter(
            px[non_lead],
            py[non_lead],
            s=28,
            c=[colors[i] for i in range(px.size) if non_lead[i]],
            edgecolors=t.facecolor,
            linewidths=0.5,
            alpha=0.88,
            zorder=3,
        )

    # Lead SNP diamond marker with luminous focal halo
    lead_color = t.plum if ld_arr is not None else t.accent
    ax.scatter(
        [px[lead_idx]],
        [py[lead_idx]],
        s=155,
        marker="D",
        c=[mcolors.to_rgba(lead_color, 0.18)],
        edgecolors="none",
        zorder=4.5,
    )
    ax.scatter(
        [px[lead_idx]],
        [py[lead_idx]],
        s=76,
        marker="D",
        c=[lead_color],
        edgecolors=t.facecolor,
        linewidths=1.1,
        zorder=5,
    )
    if lead_label:
        ax.text(
            px[lead_idx],
            py[lead_idx] + max(float(py.max()), 1.0) * 0.07,
            lead_label,
            ha="center",
            va="bottom",
            fontsize=_fs(9.8),
            color=lead_color,
            weight="bold",
            path_effects=[mpatheffects.withStroke(linewidth=2.4, foreground=t.halo)],
            zorder=6,
        )

    if threshold is not None:
        ax.axhline(
            float(threshold),
            color=t.accent,
            ls=(0, (3, 2)),
            lw=0.85,
            alpha=0.65,
            zorder=2,
        )

    # Compact LD legend harmonised to theme
    if ld_arr is not None:
        ld_handles = [
            mpatches.Patch(facecolor=col, edgecolor="none", label=f"≥{cut:.1f}" if cut > 0 else "<0.2")
            for cut, col in ld_bins
        ]
        leg = ax.legend(
            handles=ld_handles,
            title="LD r²",
            title_fontsize=_fs(8.4),
            fontsize=_fs(8.4),
            loc="upper right",
            ncol=len(ld_handles),
            frameon=True,
            facecolor=t.badge_bg,
            edgecolor=t.spine,
            framealpha=0.90,
            handlelength=0.8,
            handletextpad=0.3,
            columnspacing=0.6,
        )
        leg.get_frame().set_linewidth(0.5)
        leg.get_title().set_color(t.text_soft)

    top = float(ymax) if ymax is not None else max(float(py.max()), float(threshold or 0.0), 1.0) * 1.22
    ax.set_xlim(region.start, region.end)
    ax.set_ylim(0.0, top)
    ax.set_yticks([])
    _range_badge(ax, 0.0, top)
    _tlabel(ax, ylabel)


# --------------------------------------------------------------------------- #
# 5. Per-base A/C/G/T Stacked Composition Track
# --------------------------------------------------------------------------- #
def draw_base_composition_track(
    ax,
    counts: np.ndarray,
    region: Region,
    base_colors: Optional[Dict[str, str]] = None,
    ylabel: str = "bases",
    normalize: bool = True,
    min_depth: int = 1,
    show_legend: bool = True,
    theme: Optional[Theme] = None,
) -> None:
    """Draw a stacked per-base A/C/G/T composition bar track.

    ``counts`` has shape ``(region.length, 4)`` for columns ``[A, C, G, T]``.
    """
    t = get_theme(theme)
    bcolors = base_colors or BASE_COLORS
    arr = np.asarray(counts, dtype=float)
    if arr.ndim != 2 or arr.shape != (region.length, 4):
        raise ValueError(
            f"counts must have shape ({region.length}, 4) for [A, C, G, T], got {arr.shape}"
        )
    arr = np.clip(np.nan_to_num(arr), 0.0, None)

    totals = arr.sum(axis=1)
    valid = totals >= max(1, int(min_depth))
    heights = np.zeros_like(arr)
    if normalize:
        np.divide(arr, totals[:, None], out=heights, where=valid[:, None])
    else:
        heights[valid] = arr[valid]

    x = np.arange(region.start, region.end, dtype=float)
    bottom = np.zeros(region.length, dtype=float)
    bases = ("A", "C", "G", "T")
    polys: List[List[Tuple[float, float]]] = []
    poly_colors: List[str] = []
    for col_i, base in enumerate(bases):
        h = heights[:, col_i]
        nz = np.nonzero(h > 0)[0]
        if nz.size:
            bcol = bcolors.get(base, "#9e9e9e")
            for idx_p in nz:
                x0 = float(x[idx_p])
                y0 = float(bottom[idx_p])
                y1 = y0 + float(h[idx_p])
                polys.append([(x0, y0), (x0 + 1.0, y0), (x0 + 1.0, y1), (x0, y1)])
                poly_colors.append(bcol)
            bottom += h
    if polys:
        ax.add_collection(
            mcollections.PolyCollection(
                polys, facecolors=poly_colors, edgecolor="none", zorder=2
            )
        )

    top = 1.0 if normalize else max(float(totals.max()) if totals.size else 1.0, 1.0)
    ax.set_xlim(region.start, region.end)
    ax.set_ylim(0.0, top * 1.04)
    ax.set_yticks([])
    _range_badge(ax, 0.0, top)
    _tlabel(ax, ylabel)

    if show_legend:
        handles = [
            mpatches.Patch(facecolor=bcolors[b], edgecolor="none", label=b)
            for b in bases
        ]
        leg = ax.legend(
            handles=handles,
            loc="upper right",
            ncol=4,
            fontsize=_fs(8.6),
            frameon=True,
            facecolor=t.badge_bg,
            edgecolor=t.spine,
            framealpha=0.88,
            handlelength=0.8,
            handletextpad=0.3,
            columnspacing=0.6,
        )
        leg.get_frame().set_linewidth(0.5)


# --------------------------------------------------------------------------- #
# 6. Classic Transcript Isoform Track (CDS + half-height UTR + intron arrows)
# --------------------------------------------------------------------------- #
def draw_transcripts_track(
    ax,
    transcripts: Sequence[dict],
    region: Region,
    cds_color: Optional[str] = None,
    utr_color: Optional[str] = None,
    intron_color: Optional[str] = None,
    ylabel: str = "isoforms",
    show_labels: bool = True,
    theme: Optional[Theme] = None,
) -> int:
    """Draw GENCODE/IGV-style multi-isoform transcript models.

    Each item in ``transcripts`` is a dict with:
    - ``name``: str
    - ``strand``: ``1`` (``'+'``), ``-1`` (``'-'``), or ``0``
    - ``exons``: list of ``(start, end)`` 0-based half-open tuples
    - ``cds`` (optional): ``(cds_start, cds_end)`` 0-based half-open span
    - ``color`` (optional): per-transcript CDS colour override
    """
    t = get_theme(theme)
    c_cds = cds_color or t.transcript_cds
    c_int = intron_color or t.transcript_intron

    visible = []
    for tx in transcripts:
        exons = sorted((int(s), int(e)) for s, e in tx.get("exons", []) if int(e) > int(s))
        if not exons:
            continue
        tx_start, tx_end = exons[0][0], exons[-1][1]
        if not region.overlaps(tx_start, tx_end):
            continue
        visible.append((tx, exons, tx_start, tx_end))

    if not visible:
        ax.set_xlim(region.start, region.end)
        ax.set_ylim(-0.5, 0.5)
        ax.set_yticks([])
        _tlabel(ax, ylabel)
        return 0

    cds_patches: List[mpatches.Rectangle] = []
    cds_colors: List[str] = []
    cds_edges: List = []
    utr_patches: List[mpatches.Rectangle] = []
    utr_colors: List = []
    intron_segs: List[List[Tuple[float, float]]] = []
    arrow_fwd_x, arrow_fwd_y = [], []
    arrow_rev_x, arrow_rev_y = [], []

    cds_half = 0.27
    utr_half = 0.13
    arrow_spacing = max(region.length / 18.0, 8.0)

    for row, (tx, exons, tx_start, tx_end) in enumerate(visible):
        strand_raw = tx.get("strand", 1)
        strand = 1 if strand_raw in (1, "+", "forward") else (-1 if strand_raw in (-1, "-", "reverse") else 0)
        tx_cds_col = tx.get("color") or c_cds
        tx_utr_col = utr_color or mcolors.to_rgba(tx_cds_col, 0.42)
        cds_span = tx.get("cds")

        # Intron backbone + directional chevrons across introns
        vis_s = max(tx_start, region.start)
        vis_e = min(tx_end, region.end)
        intron_segs.append([(vis_s, row), (vis_e, row)])

        for (_, e1), (s2, _) in zip(exons, exons[1:]):
            is_ = max(e1, region.start)
            ie_ = min(s2, region.end)
            if ie_ - is_ >= arrow_spacing * 0.5 and strand != 0:
                n_arr = max(1, int((ie_ - is_) / arrow_spacing))
                xs_arr = np.linspace(is_, ie_, n_arr + 2)[1:-1]
                if strand > 0:
                    arrow_fwd_x.extend(xs_arr.tolist())
                    arrow_fwd_y.extend([row] * len(xs_arr))
                else:
                    arrow_rev_x.extend(xs_arr.tolist())
                    arrow_rev_y.extend([row] * len(xs_arr))

        # Exons split into CDS (full height) and UTR (half height, soft tint of CDS)
        for es, ee in exons:
            cs = max(es, region.start)
            ce = min(ee, region.end)
            if ce <= cs:
                continue
            if cds_span is None:
                cds_patches.append(mpatches.Rectangle((cs, row - cds_half), ce - cs, 2 * cds_half))
                cds_colors.append(tx_cds_col)
                cds_edges.append(_shade_color(tx_cds_col, 0.78))
            else:
                cds_s, cds_e = int(cds_span[0]), int(cds_span[1])
                if cs < cds_s:
                    u_end = min(ce, cds_s)
                    if u_end > cs:
                        utr_patches.append(
                            mpatches.Rectangle((cs, row - utr_half), u_end - cs, 2 * utr_half)
                        )
                        utr_colors.append(tx_utr_col)
                ov_s, ov_e = max(cs, cds_s), min(ce, cds_e)
                if ov_e > ov_s:
                    cds_patches.append(
                        mpatches.Rectangle((ov_s, row - cds_half), ov_e - ov_s, 2 * cds_half)
                    )
                    cds_colors.append(tx_cds_col)
                    cds_edges.append(_shade_color(tx_cds_col, 0.78))
                if ce > cds_e:
                    u_start = max(cs, cds_e)
                    if ce > u_start:
                        utr_patches.append(
                            mpatches.Rectangle((u_start, row - utr_half), ce - u_start, 2 * utr_half)
                        )
                        utr_colors.append(tx_utr_col)

        if show_labels and tx.get("name"):
            ax.text(
                vis_s,
                row - cds_half - 0.10,
                str(tx["name"]),
                ha="left",
                va="bottom",
                fontsize=_fs(9.4),
                weight="bold",
                color=t.text,
                path_effects=[mpatheffects.withStroke(linewidth=2.2, foreground=t.halo)],
                zorder=5,
            )

    if intron_segs:
        ax.add_collection(
            mcollections.LineCollection(intron_segs, colors=c_int, linewidths=1.0, zorder=1)
        )
    if arrow_fwd_x:
        ax.plot(arrow_fwd_x, arrow_fwd_y, ls="none", marker=">", ms=3.2, color=c_int, zorder=2)
    if arrow_rev_x:
        ax.plot(arrow_rev_x, arrow_rev_y, ls="none", marker="<", ms=3.2, color=c_int, zorder=2)
    if utr_patches:
        ax.add_collection(
            mcollections.PatchCollection(
                utr_patches, facecolors=utr_colors, edgecolor=t.facecolor, linewidth=0.35, zorder=3
            )
        )
    if cds_patches:
        ax.add_collection(
            mcollections.PatchCollection(
                cds_patches, facecolors=cds_colors, edgecolors=cds_edges, linewidth=0.7, zorder=4
            )
        )

    n_rows = len(visible)
    ax.set_xlim(region.start, region.end)
    ax.set_ylim(n_rows - 0.35, -0.88)  # row 0 on top with generous headroom for labels
    ax.set_yticks([])
    _tlabel(ax, ylabel)
    return n_rows


# --------------------------------------------------------------------------- #
# 7. Methylation Beta-Value Track (WGBS / EM-seq / Nanopore, single or multi)
# --------------------------------------------------------------------------- #
def _gaussian_smooth(
    x: np.ndarray,
    y: np.ndarray,
    grid: np.ndarray,
    bandwidth: float,
    weights: Optional[np.ndarray] = None,
) -> np.ndarray:
    """Pure-numpy Gaussian kernel regression (Nadaraya-Watson) smoother."""
    bw = max(float(bandwidth), 1.0)
    diff = (grid[:, None] - x[None, :]) / bw
    k = np.exp(-0.5 * diff * diff)
    if weights is not None:
        k = k * np.clip(weights, 1e-6, None)[None, :]
    denom = k.sum(axis=1)
    num = (k * y[None, :]).sum(axis=1)
    return np.divide(num, denom, out=np.full_like(grid, np.nan), where=denom > 1e-9)


def draw_methylation_track(
    ax,
    series: Sequence[dict],
    region: Region,
    smooth: bool = True,
    bandwidth: Optional[float] = None,
    show_points: bool = True,
    fill_under: bool = True,
    ylabel: str = "methylation",
    theme: Optional[Theme] = None,
) -> None:
    """Draw single- or multi-sample CpG / RNA methylation beta-value tracks.

    ``series`` is a list of dicts:
    ``{"positions": array, "beta": array, "coverage": optional array,
       "label": optional str, "color": optional str}``.
    """
    t = get_theme(theme)
    bw = float(bandwidth) if bandwidth is not None else max(region.length * 0.04, 5.0)
    grid = np.linspace(region.start, region.end, min(max(region.length, 60), 400))

    has_labels = False
    for si, item in enumerate(series):
        pos = np.asarray(item["positions"], dtype=float)
        beta = np.asarray(item["beta"], dtype=float)
        if pos.shape != beta.shape:
            raise ValueError("methylation positions and beta must have the same length")
        cov = item.get("coverage")
        cov_arr = np.asarray(cov, dtype=float) if cov is not None else None
        if cov_arr is not None and cov_arr.shape != pos.shape:
            raise ValueError("methylation coverage must have the same length as positions")
        col = item.get("color") or t.categorical[si % len(t.categorical)]
        lab = item.get("label")

        mask = (pos >= region.start) & (pos < region.end) & np.isfinite(beta)
        px = pos[mask] + 0.5
        py = np.clip(beta[mask], 0.0, 1.0)
        pc = np.clip(np.nan_to_num(cov_arr[mask]), 0.0, None) if cov_arr is not None else None
        if px.size == 0:
            continue

        if show_points:
            if pc is not None and pc.max() > 0:
                sizes = 10.0 + 32.0 * (pc / max(float(pc.max()), 1.0))
            else:
                sizes = 16.0
            ax.scatter(
                px,
                py,
                s=sizes,
                c=[col],
                alpha=0.35 if smooth else 0.85,
                edgecolors="none",
                zorder=2,
            )

        if smooth and px.size >= 2:
            ys = _gaussian_smooth(px, py, grid, bandwidth=bw, weights=pc)
            valid = np.isfinite(ys)
            if valid.any():
                ax.plot(
                    grid[valid],
                    ys[valid],
                    color=col,
                    lw=4.4,
                    alpha=0.14,
                    zorder=3.5,
                )
                ax.plot(
                    grid[valid],
                    ys[valid],
                    color=col,
                    lw=1.85,
                    label=lab,
                    zorder=4,
                )
                if fill_under:
                    ax.fill_between(
                        grid[valid],
                        0.0,
                        ys[valid],
                        color=col,
                        alpha=0.13 if len(series) == 1 else 0.06,
                        lw=0,
                        zorder=1,
                    )
                if lab:
                    has_labels = True
        elif lab:
            ax.plot([], [], color=col, lw=1.8, label=lab)
            has_labels = True

    ax.axhline(0.5, color=t.grid, ls=(0, (3, 3)), lw=0.7, zorder=0)
    ax.set_xlim(region.start, region.end)
    ax.set_ylim(-0.04, 1.06)
    ax.set_yticks([])
    _range_badge(ax, 0.0, 1.0)
    _tlabel(ax, ylabel)

    if has_labels and len(series) > 1:
        leg = ax.legend(
            loc="upper right",
            ncol=min(len(series), 4),
            fontsize=_fs(9.0),
            frameon=True,
            facecolor=t.badge_bg,
            edgecolor=t.spine,
            framealpha=0.90,
            handlelength=1.2,
            columnspacing=0.8,
        )
        leg.get_frame().set_linewidth(0.5)


# --------------------------------------------------------------------------- #
# 8. Copy Number Variation (CNV / log2 ratio + segmented calls)
# --------------------------------------------------------------------------- #
def draw_cnv_track(
    ax,
    segments: Sequence[Tuple[int, int, float]],
    region: Region,
    bin_positions: Optional[Sequence[int]] = None,
    bin_values: Optional[Sequence[float]] = None,
    gain_threshold: float = 0.25,
    loss_threshold: float = -0.25,
    gain_color: Optional[str] = None,
    loss_color: Optional[str] = None,
    neutral_color: Optional[str] = None,
    ylabel: str = "log2(CN)",
    ylim: Optional[Tuple[float, float]] = None,
    theme: Optional[Theme] = None,
) -> None:
    """Draw a CNV log2-ratio track with optional bin scatter and coloured
    gain / loss / neutral horizontal segments."""
    t = get_theme(theme)
    c_gain = gain_color or t.gain
    c_loss = loss_color or t.loss
    c_neut = neutral_color or t.neutral
    all_vals: List[float] = [0.0]

    if bin_positions is not None and bin_values is not None:
        bp = np.asarray(bin_positions, dtype=float)
        bv = np.asarray(bin_values, dtype=float)
        if bp.shape != bv.shape:
            raise ValueError("bin_positions and bin_values must have the same length")
        mask = (bp >= region.start) & (bp < region.end) & np.isfinite(bv)
        if mask.any():
            px, py = bp[mask] + 0.5, bv[mask]
            cols = [
                c_gain if v >= gain_threshold else (c_loss if v <= loss_threshold else c_neut)
                for v in py
            ]
            ax.scatter(px, py, s=11, c=cols, alpha=0.28, edgecolors="none", zorder=2)
            all_vals.extend([float(py.min()), float(py.max())])

    ax.axhline(0.0, color=t.spine, ls=(0, (3, 2)), lw=0.9, zorder=1)

    seg_lines: List[List[Tuple[float, float]]] = []
    seg_cols: List[str] = []
    glow_lines: List[List[Tuple[float, float]]] = []
    glow_cols: List[str] = []
    fill_polys: List[List[Tuple[float, float]]] = []
    fill_cols: List = []

    for seg in segments:
        s, e, val = int(seg[0]), int(seg[1]), float(seg[2])
        cs, ce = max(s, region.start), min(e, region.end)
        if ce <= cs:
            continue
        col = c_gain if val >= gain_threshold else (c_loss if val <= loss_threshold else c_neut)
        if val >= gain_threshold or val <= loss_threshold:
            glow_lines.append([(cs, val), (ce, val)])
            glow_cols.append(col)
        seg_lines.append([(cs, val), (ce, val)])
        seg_cols.append(col)
        fill_polys.append([(cs, 0.0), (ce, 0.0), (ce, val), (cs, val)])
        fill_cols.append(mcolors.to_rgba(col, 0.13))
        all_vals.append(val)

    if fill_polys:
        ax.add_collection(
            mcollections.PolyCollection(fill_polys, facecolors=fill_cols, edgecolor="none", zorder=2)
        )
    if glow_lines:
        ax.add_collection(
            mcollections.LineCollection(
                glow_lines, colors=glow_cols, linewidths=5.8, alpha=0.16, capstyle="butt", zorder=3.5
            )
        )
    if seg_lines:
        ax.add_collection(
            mcollections.LineCollection(
                seg_lines, colors=seg_cols, linewidths=2.5, capstyle="butt", zorder=4
            )
        )

    if ylim is not None:
        lo, hi = float(ylim[0]), float(ylim[1])
    else:
        lim = max(max(abs(v) for v in all_vals), 0.8) * 1.32
        lo, hi = -lim, lim

    ax.set_xlim(region.start, region.end)
    ax.set_ylim(lo, hi)
    ax.set_yticks([])
    _range_badge(ax, lo, hi)
    _tlabel(ax, ylabel)


# --------------------------------------------------------------------------- #
# 9. Evolutionary Conservation Track (PhyloP / PhastCons bidirectional)
# --------------------------------------------------------------------------- #
def draw_conservation_track(
    ax,
    scores: Sequence[float],
    region: Region,
    pos_color: Optional[str] = None,
    neg_color: Optional[str] = None,
    ylabel: str = "PhyloP",
    ymax: Optional[float] = None,
    ymin: Optional[float] = None,
    theme: Optional[Theme] = None,
) -> None:
    """Draw a bidirectional conservation track (conserved > 0 above baseline,
    accelerated < 0 below baseline) with translucent fill and crisp outline."""
    t = get_theme(theme)
    c_pos = pos_color or t.conserved
    c_neg = neg_color or t.accelerated
    vals = np.asarray(scores, dtype=float)
    if vals.ndim != 1 or vals.size != region.length:
        raise ValueError(
            f"conservation scores must have length {region.length}, got shape {vals.shape}"
        )

    edges = np.arange(region.start, region.end + 1, dtype=float)
    if vals.size:
        pos_v = np.clip(vals, 0.0, None)
        neg_v = np.clip(vals, None, 0.0)
        pos_step = np.append(pos_v, pos_v[-1])
        neg_step = np.append(neg_v, neg_v[-1])
        ax.fill_between(edges, 0.0, pos_step, step="post", color=c_pos, alpha=0.28, lw=0, zorder=2)
        ax.step(edges, pos_step, where="post", color=c_pos, lw=2.4, alpha=0.14, zorder=2.5)
        ax.step(edges, pos_step, where="post", color=c_pos, lw=1.15, zorder=3)
        ax.fill_between(edges, 0.0, neg_step, step="post", color=c_neg, alpha=0.28, lw=0, zorder=2)
        ax.step(edges, neg_step, where="post", color=c_neg, lw=2.4, alpha=0.14, zorder=2.5)
        ax.step(edges, neg_step, where="post", color=c_neg, lw=1.15, zorder=3)

    ax.axhline(0.0, color=t.spine, lw=0.85, zorder=3)
    finite = vals[np.isfinite(vals)]
    lo = float(ymin) if ymin is not None else min(float(finite.min()) if finite.size else -1.0, 0.0)
    hi = float(ymax) if ymax is not None else max(float(finite.max()) if finite.size else 1.0, 0.5)
    if hi <= lo:
        hi = lo + 1.0
    pad = (hi - lo) * 0.14
    ax.set_xlim(region.start, region.end)
    ax.set_ylim(lo - pad if lo < 0 else 0.0, hi + pad)
    ax.set_yticks([])
    _range_badge(ax, lo, hi)
    _tlabel(ax, ylabel)


# --------------------------------------------------------------------------- #
# 10. Protein Domains / Cis-Regulatory Elements Track (editorial soft pills)
# --------------------------------------------------------------------------- #
def _darken_or_lighten(hex_col: str, is_dark_bg: bool) -> Tuple[float, float, float]:
    r, g, b = mcolors.to_rgb(hex_col)
    if is_dark_bg:
        return (min(1.0, r * 1.25 + 0.15), min(1.0, g * 1.25 + 0.15), min(1.0, b * 1.25 + 0.15))
    return (r * 0.72, g * 0.72, b * 0.72)


def draw_domains_track(
    ax,
    domains: Sequence[Union[Tuple, dict]],
    region: Region,
    ylabel: str = "elements",
    theme: Optional[Theme] = None,
) -> int:
    """Draw modern translucent editorial domain / cis-regulatory element pills
    on a subtle backbone line. Overlapping elements pack automatically."""
    t = get_theme(theme)
    bg_r, bg_g, bg_b = mcolors.to_rgb(t.facecolor)
    is_dark_bg = (0.299 * bg_r + 0.587 * bg_g + 0.114 * bg_b) < 0.45

    parsed = []
    for i, item in enumerate(domains):
        if isinstance(item, dict):
            s, e = int(item["start"]), int(item["end"])
            lab = str(item.get("label", ""))
            col = item.get("color") or t.categorical[i % len(t.categorical)]
        else:
            s, e = int(item[0]), int(item[1])
            lab = str(item[2]) if len(item) > 2 else ""
            col = str(item[3]) if len(item) > 3 and item[3] else t.categorical[i % len(t.categorical)]
        cs, ce = max(s, region.start), min(e, region.end)
        if ce > cs:
            parsed.append((cs, ce, lab, col))

    if not parsed:
        ax.set_xlim(region.start, region.end)
        ax.set_ylim(-0.5, 0.5)
        ax.set_yticks([])
        _tlabel(ax, ylabel)
        return 0

    parsed.sort(key=lambda x: (x[0], -(x[1] - x[0])))
    row_ends: List[int] = []
    placed = []
    for cs, ce, lab, col in parsed:
        assigned = None
        for ri, rend in enumerate(row_ends):
            if rend <= cs:
                row_ends[ri] = ce
                assigned = ri
                break
        if assigned is None:
            assigned = len(row_ends)
            row_ends.append(ce)
        placed.append((assigned, cs, ce, lab, col))

    n_rows = len(row_ends)
    backbone_segs = [[(region.start, r), (region.end, r)] for r in range(n_rows)]
    ax.add_collection(
        mcollections.LineCollection(backbone_segs, colors=t.spine, linewidths=0.85, zorder=1)
    )

    half_h = 0.30
    lbl_fs = _fs(9.2)
    halo_pe = [mpatheffects.withStroke(linewidth=2.2, foreground=t.halo)]
    has_top_external = False
    boxes: List[mpatches.FancyBboxPatch] = []
    box_fcs: List = []
    box_ecs: List[str] = []
    for row, cs, ce, lab, col in placed:
        fill_rgba = mcolors.to_rgba(col, 0.22 if is_dark_bg else 0.16)
        boxes.append(
            mpatches.FancyBboxPatch(
                (cs, row - half_h),
                ce - cs,
                2 * half_h,
                boxstyle="round,pad=0,rounding_size=0.10",
                mutation_aspect=0.15,
            )
        )
        box_fcs.append(fill_rgba)
        box_ecs.append(col)
        if lab:
            ink = _darken_or_lighten(col, is_dark_bg=is_dark_bg)
            w_data = _text_width_data(ax, lab, lbl_fs, region, pad_pts=6.0)
            fits_inside = w_data <= (ce - cs) * 0.92
            if fits_inside:
                ax.text(
                    (cs + ce) / 2.0,
                    row,
                    lab,
                    ha="center",
                    va="center",
                    fontsize=lbl_fs,
                    color=ink,
                    weight="bold",
                    zorder=5,
                    clip_on=True,
                )
            else:
                if row == 0:
                    has_top_external = True
                ax.text(
                    (cs + ce) / 2.0,
                    row - half_h - 0.08,
                    lab,
                    ha="center",
                    va="bottom",
                    fontsize=lbl_fs,
                    color=ink,
                    weight="bold",
                    path_effects=halo_pe,
                    zorder=6,
                    clip_on=False,
                )
    if boxes:
        ax.add_collection(
            mcollections.PatchCollection(
                boxes, facecolors=box_fcs, edgecolors=box_ecs, linewidths=1.2, zorder=3
            )
        )

    ax.set_xlim(region.start, region.end)
    ax.set_ylim(n_rows - 0.45, -0.82 if has_top_external else -0.5)
    ax.set_yticks([])
    _tlabel(ax, ylabel)
    return n_rows


# --------------------------------------------------------------------------- #
# 11. B-Allele Frequency (BAF / LOH) Track
# --------------------------------------------------------------------------- #
def draw_baf_track(
    ax,
    positions: Sequence[int],
    baf: Sequence[float],
    region: Region,
    het_color: Optional[str] = None,
    shift_color: Optional[str] = None,
    het_band: float = 0.15,
    ylabel: str = "BAF",
    theme: Optional[Theme] = None,
) -> None:
    """Draw a B-Allele Frequency (0–1) scatter track for LOH / allelic imbalance."""
    t = get_theme(theme)
    c_het = het_color or t.primary
    c_shift = shift_color or t.accent
    pos = np.asarray(positions, dtype=float)
    vals = np.asarray(baf, dtype=float)
    if pos.shape != vals.shape:
        raise ValueError("positions and baf must have the same length")

    mask = (pos >= region.start) & (pos < region.end) & np.isfinite(vals)
    px = pos[mask] + 0.5
    py = np.clip(vals[mask], 0.0, 1.0)

    ax.axhline(0.5, color=t.spine, ls=(0, (3, 2)), lw=0.9, zorder=1)
    ax.axhspan(0.5 - het_band, 0.5 + het_band, color=t.grid, alpha=0.6, zorder=0)
    if px.size:
        cols = [
            c_het if abs(float(v) - 0.5) <= het_band else c_shift
            for v in py
        ]
        ax.scatter(
            px,
            py,
            s=18,
            c=cols,
            alpha=0.82,
            edgecolors=t.facecolor,
            linewidths=0.35,
            zorder=3,
        )

    ax.set_xlim(region.start, region.end)
    ax.set_ylim(-0.04, 1.12)
    ax.set_yticks([])
    _range_badge(ax, 0.0, 1.0)
    _tlabel(ax, ylabel)


# --------------------------------------------------------------------------- #
# 12. Differential Coverage Track (Sample A - Sample B)
# --------------------------------------------------------------------------- #
def draw_coverage_diff_track(
    ax,
    diff: np.ndarray,
    region: Region,
    pos_color: Optional[str] = None,
    neg_color: Optional[str] = None,
    ylabel: str = "Δdepth",
    ymax: Optional[float] = None,
    labels: Optional[Tuple[str, str]] = None,
    theme: Optional[Theme] = None,
) -> None:
    """Draw a bidirectional differential coverage track (``A - B``)."""
    t = get_theme(theme)
    c_pos = pos_color or t.accent
    c_neg = neg_color or t.primary
    vals = np.asarray(diff, dtype=float)
    edges = np.arange(region.start, region.end + 1, dtype=float)
    if vals.size:
        pos_v = np.clip(vals, 0.0, None)
        neg_v = np.clip(vals, None, 0.0)
        pos_step = np.append(pos_v, pos_v[-1])
        neg_step = np.append(neg_v, neg_v[-1])
        ax.fill_between(edges, 0.0, pos_step, step="post", color=c_pos, alpha=0.28, lw=0, zorder=2)
        ax.step(edges, pos_step, where="post", color=c_pos, lw=2.4, alpha=0.14, zorder=2.5)
        ax.step(edges, pos_step, where="post", color=c_pos, lw=1.15, zorder=3)
        ax.fill_between(edges, 0.0, neg_step, step="post", color=c_neg, alpha=0.28, lw=0, zorder=2)
        ax.step(edges, neg_step, where="post", color=c_neg, lw=2.4, alpha=0.14, zorder=2.5)
        ax.step(edges, neg_step, where="post", color=c_neg, lw=1.15, zorder=3)

    ax.axhline(0.0, color=t.spine, lw=0.85, zorder=3)
    finite = vals[np.isfinite(vals)]
    lim = float(ymax) if ymax is not None else max(float(np.abs(finite).max()) if finite.size else 1.0, 1e-6)
    ax.set_xlim(region.start, region.end)
    ax.set_ylim(-lim * 1.24, lim * 1.24)
    ax.set_yticks([])
    _range_badge(ax, -lim, lim)
    _tlabel(ax, ylabel)

    if labels is not None and len(labels) == 2:
        handles = [
            mpatches.Patch(facecolor=c_pos, edgecolor="none", label=f"+ {labels[0]}"),
            mpatches.Patch(facecolor=c_neg, edgecolor="none", label=f"− {labels[1]}"),
        ]
        leg = ax.legend(
            handles=handles,
            loc="upper right",
            ncol=2,
            fontsize=_fs(8.8),
            frameon=True,
            facecolor=t.badge_bg,
            edgecolor=t.spine,
            framealpha=0.90,
            handlelength=1.0,
            columnspacing=0.8,
        )
        leg.get_frame().set_linewidth(0.5)


