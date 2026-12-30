"""High-level IGV-style view that stacks feature, coverage and read tracks on
shared x-axes and renders them to a matplotlib figure.

The gene/feature track is drawn by ``dna_features_viewer`` on the same
coordinate axis as the pysam-derived reads/coverage, so genomic loci line up
exactly between tracks.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple, Union

import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
from dna_features_viewer import GraphicRecord
from matplotlib.figure import Figure
from matplotlib.gridspec import GridSpec

from .bigwig import read_bigwig_coverage
from .features import load_features
from .parsers import (
    _iupac_to_regex,
    _looks_like_star_sj,
    _parse_bed_features,
    _parse_bedpe,
    _parse_junction_bed,
    _parse_star_sj,
    _parse_variants,
)
from .plot import (
    _fs,
    _gradient_area,
    _range_badge,
    _read_exon_blocks,
    _tlabel,
    build_legend_items,
    draw_base_mod_track,
    draw_coverage_track,
    draw_interaction_arc,
    draw_read_track,
    draw_sashimi_overlay_track,
    draw_sashimi_track,
    draw_sequence_track,
    draw_sites,
)
from .reads import (
    Read,
    Reference,
    _open_alignment,
    _resolve_contig,
    compute_coverage,
    fetch_reads,
    junction_counts,
)
from .region import Region
from .theme import (
    BED,
    COVERAGE,
    FEATURE_COLORS,
    GENE_EDGE,
    HIGH_BG,
    SASHIMI,
    SPINE,
    TAD,
    Theme,
    get_theme,
    set_theme,
)
from .tracks import (
    draw_baf_track,
    draw_base_composition_track,
    draw_cnv_track,
    draw_conservation_track,
    draw_coverage_diff_track,
    draw_domains_track,
    draw_heatmap_track,
    draw_ideogram_track,
    draw_lollipop_track,
    draw_manhattan_track,
    draw_methylation_track,
    draw_transcripts_track,
)

__all__ = ["GenomeView", "MultiPanel", "compose", "plot_view"]


class _OneBasedLocator(mticker.MaxNLocator):
    """Pick clean round 1-based genomic ticks (e.g. 6,950 / 7,000 / 7,050)
    and place them at their corresponding 0-based data positions (t - 1)."""

    def tick_values(self, vmin, vmax):
        return super().tick_values(vmin + 1.0, vmax + 1.0) - 1.0


def _xy(ax) -> Tuple[float, float]:
    """Return (xmin, xmax) as floats for an axis."""
    x0, x1 = ax.get_xlim()
    return float(x0), float(x1)


def _human_bp(n: float) -> str:
    """Format a base-pair length human-readable ('1.5 kb', '300 bp')."""
    n = float(n)
    if n >= 1_000_000:
        return f"{n / 1_000_000:.1f} Mb"
    if n >= 1000:
        return f"{n / 1000:.1f} kb"
    return f"{int(n)} bp"


def _style_gene_labels(ax) -> None:
    """Restyle dna_features_viewer's inline labels to a clean, modern look."""
    t = get_theme()
    bbox = dict(
        boxstyle="round,pad=0.14,rounding_size=0.35",
        facecolor=t.badge_bg,
        edgecolor=t.spine,
        linewidth=0.6,
        alpha=0.92,
    )
    for txt in ax.texts:
        txt.set_bbox(bbox)
        txt.set_color(t.text)
        txt.set_fontsize(_fs(11))


def _style_gene_patches(ax, levels: int = 1) -> None:
    """Tune dna_features_viewer's feature bars: keep per-type colors but
    thicken bars to fill the track (they default to hairlines) and soften
    edges."""
    # The bars are FancyArrowPatches whose thickness is set by
    # ``mutation_scale`` in display units (~14px per unit at 72 dpi), so we
    # size them relative to the final axis height.
    h_in = ax.get_position().height * ax.figure.get_figheight()
    fill = 0.62 / max(1, levels)  # bar fills 62% of each stacked band
    ms = max(1.0, fill * h_in * 72.0 / 14.0)
    for p in ax.patches:
        try:
            # Keep dfv's per-type color; just soften the edge and thicken
            p.set_edgecolor(GENE_EDGE)
            p.set_linewidth(0.5)
            p.set_alpha(0.95)
            p.set_mutation_scale(ms)
        except (AttributeError, TypeError):
            pass


def _feature_levels(record) -> int:
    """Number of stacked levels dna_features_viewer needs for ``record``.

    Greedy interval packing (sort by start, first level whose last feature ends
    before this one starts) — matches dfv's overlap stacking closely enough to
    clamp the axis height.
    """
    ends: List[float] = []
    for f in sorted(record.features or [], key=lambda f: int(f.start)):
        s, e = float(f.start), float(f.end)
        placed = False
        for i, last in enumerate(ends):
            if s >= last:
                ends[i] = e
                placed = True
                break
        if not placed:
            ends.append(e)
    return max(1, len(ends))


@dataclass
class Track:
    """A single stacked track: a drawing recipe plus a height-weight."""

    weight: float
    kind: str
    draw: object
    shared_x: bool = True

    def render(self, ax, region) -> None:
        self.draw(ax, region)


class GenomeView:
    """Collect tracks and render them as one stacked, shared-x figure."""

    def __init__(
        self,
        region: Union[Region, str, tuple],
        figsize: Tuple[float, float] = (14, 7),
        dpi: int = 120,
        reference: Optional[str] = None,
        title: Optional[str] = None,
        theme: Optional[Union[str, Theme]] = None,
        panel_label: Optional[str] = None,
        track_spacing: float = 0.08,
        show_grid: bool = False,
        show_coord_header: bool = False,
    ):
        self.region = Region.from_any(region)
        self.figsize = figsize
        self.dpi = dpi
        self.theme: Optional[Theme] = get_theme(theme) if theme is not None else None
        self.panel_label = panel_label
        self.track_spacing = float(track_spacing)
        self.show_grid = bool(show_grid)
        self.show_coord_header = bool(show_coord_header)
        self.tracks: List[Track] = []
        self.sites: Dict[int, str] = {}
        self._site_colors: Dict[int, str] = {}
        self._reference = Reference(reference) if reference is not None else None
        self._legend_items: List[Tuple[str, str]] = []
        self._continuous_legend: Optional[Tuple[str, str, float, float]] = None
        self._show_legend = True
        self._highlight_regions: List[Tuple[float, float, str, float]] = []
        self._base_mods: Dict[int, tuple] = {}
        self._title: Optional[str] = None
        # regions this small default to the base-resolution "show all bases" view
        self.auto_base_threshold = 200
        if title:
            self.set_title(title)

    # ------------------------------------------------------------------ #
    # public track adders
    # ------------------------------------------------------------------ #
    def add_features(
        self,
        source=None,
        weight: float = 0.9,
        plot_kwargs: Optional[dict] = None,
        feature_types: Optional[set] = None,
        min_feature_length: int = 0,
        feature_colors: Optional[dict] = None,
        ylabel: str = "genes",
    ) -> "GenomeView":
        """Add a gene/feature track rendered by dna_features_viewer.

        ``source`` is anything accepted by :func:`igvplot.features.load_features`
        (a .gb/.gff path, a Biopython SeqRecord, a GraphicRecord, or a list of
        GraphicFeature).

        ``feature_types`` keeps only features whose ``type`` is in the set
        (e.g. ``{"gene", "CDS", "mRNA", "exon"}``) — handy to hide tiny point
        variants and show a clean structural gene track. ``min_feature_length``
        drops features shorter than this many base pairs (default 0 = keep all).

        ``feature_colors`` is an optional ``{feature_type: color}`` mapping to
        override the default dna_features_viewer colors. Keys are matched
        case-insensitively. When not given, a built-in modern palette is used
        (gene = slate blue, mRNA = teal, exon = coral, CDS = indigo, UTR =
        amber, promoter = sage green, etc.).
        """
        region = self.region
        if source is None:
            record = GraphicRecord(first_index=region.start, sequence_length=region.length, features=[])
        else:
            record = load_features(source, region=region)

        feats = list(record.features or [])
        if feature_types is not None:
            accepted = {str(t).lower() for t in feature_types}
            feats = [
                f for f in feats
                if str(getattr(f, "feature_type", "")).lower() in accepted
            ]
        if min_feature_length:
            feats = [
                f for f in feats
                if abs(getattr(f, "end", 0) - getattr(f, "start", 0)) >= min_feature_length
            ]

        # Apply custom or default feature colours
        if feature_colors is not None:
            colors = {str(k).lower(): v for k, v in feature_colors.items()}
        else:
            colors = FEATURE_COLORS
        for f in feats:
            ftype = str(getattr(f, "feature_type", "")).lower()
            if ftype in colors:
                f.color = colors[ftype]

        record = GraphicRecord(
            first_index=region.start,
            sequence_length=region.length,
            features=feats,
        ) if feats != list(record.features or []) else record

        kwargs = dict(
            with_ruler=False,
            draw_line=False,
            annotate_inline=True,
        )
        if plot_kwargs:
            kwargs.update(plot_kwargs)

        def _draw(ax, region):
            record.plot(ax=ax, **kwargs)
            # Clamp the axis to the feature stack: dna_features_viewer reserves
            # a tall annotation canvas by default, which left a mostly empty
            # track with the gene pinned to the bottom.
            levels = _feature_levels(record)
            _style_gene_patches(ax, levels)
            _style_gene_labels(ax)
            ax.set_ylim(-0.42, (levels - 1) + 0.42)
            # Re-enable the axis frame (dfv turns it off) so ylabel & left spine render.
            ax.set_axis_on()
            ax.tick_params(axis="x", which="both", bottom=False, labelbottom=False)
            ax.set_yticks([])
            if ylabel:
                _tlabel(ax, ylabel)

        self.tracks.append(Track(weight=weight, kind="features", draw=_draw))
        return self

    def add_coverage(
        self,
        bam_path: Optional[str] = None,
        bigwig: Optional[str] = None,
        depths: Optional[np.ndarray] = None,
        reference: Optional[Union[str, Reference]] = None,
        min_mapq: int = 0,
        strand: Optional[str] = None,
        weight: float = 1.0,
        fill_color: str = COVERAGE,
        ylabel: str = "depth",
        ymax: Optional[float] = None,
        log: bool = False,
    ) -> "GenomeView":
        """Add a per-base coverage track.

        Supply exactly one of ``bam_path`` (pileup from an indexed BAM/CRAM),
        ``bigwig`` (a BigWig file, for very large files), or precomputed
        ``depths`` (length == region.length, 0-based). ``ymax`` sets a fixed
        top of the y-axis (None = autoscale); ``log=True`` plots
        ``log1p(depth)`` for heavy-tailed coverage.
        """
        region = self.region
        if depths is None:
            if bigwig is not None:
                depths = read_bigwig_coverage(bigwig, region)
                mismatches = None
            elif bam_path is not None:
                depths, mismatches = compute_coverage(
                    bam_path, region, reference=reference, min_mapq=min_mapq, strand=strand
                )
            else:
                raise ValueError(
                    "add_coverage needs one of bam_path, bigwig or precomputed depths"
                )
        else:
            mismatches = None
        if log:
            depths = np.log1p(np.clip(np.asarray(depths, dtype=float), 0.0, None))
            mismatches = None  # mismatch tick heights are in raw-count units

        # propagate any reference (path or Reference) so later add_reads /
        # add_sashimi calls reuse it for mismatch detection
        if reference is not None:
            old = self._reference
            self._reference = reference
            if isinstance(old, Reference) and old is not reference:
                old.close()

        def _draw(ax, region):
            draw_coverage_track(
                ax,
                depths,
                region=region,
                fill_color=fill_color,
                mismatch_counts=mismatches,
                ylabel=ylabel,
                ymax=ymax,
            )

        self.tracks.append(Track(weight=weight, kind="coverage", draw=_draw))
        return self

    # ------------------------------------------------------------------ #
    # legend / highlight controls
    # ------------------------------------------------------------------ #
    def add_legend_items(self, items: List[Tuple[str, str]]) -> "GenomeView":
        self._legend_items.extend(items)
        return self

    def set_legend(self, show: bool) -> "GenomeView":
        self._show_legend = show
        return self

    def set_title(self, title: str) -> "GenomeView":
        self._title = title
        return self

    def set_theme(self, theme: Union[str, Theme]) -> "GenomeView":
        """Apply a named theme preset (``'editorial'``, ``'nature'``, ``'dark'``,
        ``'minimal'``) or a custom :class:`~igvplot.theme.Theme` to this view."""
        self.theme = get_theme(theme)
        return self

    def set_panel_label(self, label: str) -> "GenomeView":
        """Add a bold publication panel corner label (e.g. ``'A'``, ``'B'``)."""
        self.panel_label = label
        return self

    # ------------------------------------------------------------------ #
    # Extended scientific track types (v0.2.0)
    # ------------------------------------------------------------------ #
    def add_ideogram(
        self,
        chrom_length: Optional[int] = None,
        bands=None,
        centromere: Optional[Tuple[int, int]] = None,
        ylabel: Optional[str] = None,
        show_coords: bool = True,
        weight: float = 0.48,
    ) -> "GenomeView":
        """Add a chromosome ideogram track with G-bands, centromere pinch, and
        a red viewport box showing where ``region`` sits on the chromosome."""
        def _draw(ax, region):
            draw_ideogram_track(
                ax,
                region=region,
                chrom_length=chrom_length,
                bands=bands,
                centromere=centromere,
                ylabel=ylabel,
                show_coords=show_coords,
                theme=self.theme,
            )

        self.tracks.append(Track(weight=weight, kind="ideogram", draw=_draw, shared_x=False))
        return self

    def add_heatmap(
        self,
        matrix,
        row_labels=None,
        cmap: Optional[str] = None,
        vmin: Optional[float] = None,
        vmax: Optional[float] = None,
        ylabel: str = "",
        interpolation: str = "nearest",
        show_colorbar: bool = True,
        weight: float = 2.0,
    ) -> "GenomeView":
        """Add a multi-row genomic signal heatmap (``n_rows x n_bins``), e.g.
        multi-sample ChIP/ATAC-seq or single-cell pseudobulk tracks."""
        mat = np.asarray(matrix, dtype=float)
        if mat.ndim != 2 or mat.shape[0] == 0 or mat.shape[1] == 0:
            raise ValueError(f"add_heatmap expects a non-empty 2-D array, got shape {mat.shape}")

        def _draw(ax, region):
            draw_heatmap_track(
                ax,
                mat,
                region=region,
                row_labels=row_labels,
                cmap=cmap,
                vmin=vmin,
                vmax=vmax,
                ylabel=ylabel,
                interpolation=interpolation,
                show_colorbar=show_colorbar,
                theme=self.theme,
            )

        self.tracks.append(Track(weight=weight, kind="heatmap", draw=_draw))
        return self

    def add_lollipop(
        self,
        sites,
        color: Optional[str] = None,
        ylabel: str = "score",
        ymax: Optional[float] = None,
        ymin: Optional[float] = None,
        baseline: float = 0.0,
        size_scale: float = 1.0,
        show_labels: bool = True,
        weight: float = 1.3,
    ) -> "GenomeView":
        """Add a stem-and-head lollipop plot for mutations, RNA modifications,
        or directional effect sizes.

        ``sites`` may be ``{pos: val}``, ``{pos: (val, label[, color])}``, or
        an iterable of ``(pos, val[, label[, color]])`` tuples.
        """
        def _draw(ax, region):
            draw_lollipop_track(
                ax,
                sites,
                region=region,
                color=color,
                ylabel=ylabel,
                ymax=ymax,
                ymin=ymin,
                baseline=baseline,
                size_scale=size_scale,
                show_labels=show_labels,
                theme=self.theme,
            )

        self.tracks.append(Track(weight=weight, kind="lollipop", draw=_draw))
        return self

    def add_manhattan(
        self,
        positions,
        values,
        is_pvalue: bool = False,
        ld=None,
        threshold: Optional[float] = None,
        lead_pos: Optional[int] = None,
        lead_label: Optional[str] = None,
        color: Optional[str] = None,
        ylabel: str = "-log10(P)",
        ymax: Optional[float] = None,
        weight: float = 1.8,
    ) -> "GenomeView":
        """Add a LocusZoom-style regional association scatter track.

        Pass ``values`` as ``-log10(p)`` (default) or raw p-values with
        ``is_pvalue=True``. Supply ``ld`` (r^2 in ``[0, 1]``) for LD colouring.
        """
        def _draw(ax, region):
            draw_manhattan_track(
                ax,
                positions,
                values,
                region=region,
                is_pvalue=is_pvalue,
                ld=ld,
                threshold=threshold,
                lead_pos=lead_pos,
                lead_label=lead_label,
                color=color,
                ylabel=ylabel,
                ymax=ymax,
                theme=self.theme,
            )

        self.tracks.append(Track(weight=weight, kind="manhattan", draw=_draw))
        return self

    def add_base_composition(
        self,
        bam_path: Optional[str] = None,
        counts: Optional[np.ndarray] = None,
        min_mapq: int = 0,
        min_base_quality: int = 0,
        normalize: bool = True,
        min_depth: int = 1,
        base_colors: Optional[Dict[str, str]] = None,
        ylabel: str = "bases",
        show_legend: bool = True,
        weight: float = 1.2,
    ) -> "GenomeView":
        """Add a per-base stacked A/C/G/T composition bar track.

        Supply either ``bam_path`` (computed via pysam pileup) or a precomputed
        ``(region.length, 4)`` array of ``[A, C, G, T]`` counts.
        """
        region = self.region
        if counts is None:
            if bam_path is None:
                raise ValueError("add_base_composition needs bam_path or counts")
            arr = np.zeros((region.length, 4), dtype=np.int64)
            base_idx = {"A": 0, "C": 1, "G": 2, "T": 3}
            with _open_alignment(bam_path, reference=self._reference) as bam:
                chrom = _resolve_contig(region.chrom, bam.references)
                for col in bam.pileup(
                    chrom,
                    region.start,
                    region.end,
                    min_base_quality=min_base_quality,
                    stepper="samtools",
                    truncate=True,
                ):
                    idx = col.reference_pos - region.start
                    if idx < 0 or idx >= region.length:
                        continue
                    for pread in col.pileups:
                        seg = pread.alignment
                        if (
                            seg.is_unmapped
                            or seg.is_supplementary
                            or seg.is_secondary
                            or seg.is_duplicate
                            or seg.is_qcfail
                        ):
                            continue
                        if min_mapq and seg.mapping_quality < min_mapq:
                            continue
                        if pread.is_del or pread.is_refskip or pread.query_position is None:
                            continue
                        b = (seg.query_sequence or "")[
                            pread.query_position : pread.query_position + 1
                        ].upper()
                        bi = base_idx.get(b)
                        if bi is not None:
                            arr[idx, bi] += 1
        else:
            arr = np.asarray(counts, dtype=float)

        def _draw(ax, region):
            draw_base_composition_track(
                ax,
                arr,
                region=region,
                base_colors=base_colors,
                ylabel=ylabel,
                normalize=normalize,
                min_depth=min_depth,
                show_legend=show_legend,
                theme=self.theme,
            )

        self.tracks.append(Track(weight=weight, kind="base_composition", draw=_draw))
        return self

    def add_transcripts(
        self,
        source,
        cds_color: Optional[str] = None,
        utr_color: Optional[str] = None,
        intron_color: Optional[str] = None,
        ylabel: str = "isoforms",
        show_labels: bool = True,
        weight: float = 1.3,
    ) -> "GenomeView":
        """Add a GENCODE/IGV-style multi-isoform transcript track (full-height
        CDS blocks, half-height UTR blocks, and directional intron arrows).

        ``source`` is either a list of transcript dicts
        (``{"name", "strand", "exons": [(s, e), ...], "cds": (cs, ce)}``) or a
        GTF / GFF3 file path (plain or ``.gz``) grouped by ``transcript_id``.
        """
        import os as _os

        if isinstance(source, (str, bytes, _os.PathLike)):
            tx_list = self._parse_transcripts_from_gff(source, self.region)
        else:
            tx_list = list(source)

        def _draw(ax, region):
            draw_transcripts_track(
                ax,
                tx_list,
                region=region,
                cds_color=cds_color,
                utr_color=utr_color,
                intron_color=intron_color,
                ylabel=ylabel,
                show_labels=show_labels,
                theme=self.theme,
            )

        self.tracks.append(Track(weight=weight, kind="transcripts", draw=_draw))
        return self

    def add_methylation(
        self,
        positions=None,
        beta=None,
        coverage=None,
        series=None,
        smooth: bool = True,
        bandwidth: Optional[float] = None,
        show_points: bool = True,
        fill_under: bool = True,
        color: Optional[str] = None,
        label: Optional[str] = None,
        ylabel: str = "methylation",
        weight: float = 1.5,
    ) -> "GenomeView":
        """Add a WGBS / EM-seq / Nanopore methylation beta-value track.

        Pass either single-sample ``positions`` + ``beta`` (plus optional
        ``coverage``) or multi-sample ``series=[{"positions": ..., "beta": ...,
        "coverage": ..., "label": ..., "color": ...}, ...]``.
        """
        if series is None:
            if positions is None or beta is None:
                raise ValueError("add_methylation needs (positions, beta) or series")
            series_list = [
                {
                    "positions": positions,
                    "beta": beta,
                    "coverage": coverage,
                    "label": label,
                    "color": color,
                }
            ]
        else:
            series_list = list(series)

        def _draw(ax, region):
            draw_methylation_track(
                ax,
                series_list,
                region=region,
                smooth=smooth,
                bandwidth=bandwidth,
                show_points=show_points,
                fill_under=fill_under,
                ylabel=ylabel,
                theme=self.theme,
            )

        self.tracks.append(Track(weight=weight, kind="methylation", draw=_draw))
        return self

    def add_cnv(
        self,
        segments,
        bin_positions=None,
        bin_values=None,
        gain_threshold: float = 0.25,
        loss_threshold: float = -0.25,
        gain_color: Optional[str] = None,
        loss_color: Optional[str] = None,
        neutral_color: Optional[str] = None,
        ylabel: str = "log2(CN)",
        ylim: Optional[Tuple[float, float]] = None,
        weight: float = 1.4,
    ) -> "GenomeView":
        """Add a copy-number variation (CNV) log2-ratio & segmented-call track.

        ``segments`` is a sequence of ``(start, end, log2_ratio)`` tuples.
        Optional ``bin_positions`` / ``bin_values`` draw underlying bin dots.
        """
        def _draw(ax, region):
            draw_cnv_track(
                ax,
                segments,
                region=region,
                bin_positions=bin_positions,
                bin_values=bin_values,
                gain_threshold=gain_threshold,
                loss_threshold=loss_threshold,
                gain_color=gain_color,
                loss_color=loss_color,
                neutral_color=neutral_color,
                ylabel=ylabel,
                ylim=ylim,
                theme=self.theme,
            )

        self.tracks.append(Track(weight=weight, kind="cnv", draw=_draw))
        return self

    def add_conservation(
        self,
        scores,
        pos_color: Optional[str] = None,
        neg_color: Optional[str] = None,
        ylabel: str = "PhyloP",
        ymax: Optional[float] = None,
        ymin: Optional[float] = None,
        weight: float = 1.1,
    ) -> "GenomeView":
        """Add a bidirectional evolutionary conservation track (PhyloP / PhastCons).

        ``scores`` is a 1-D array of length ``region.length`` (positive values
        shaded above zero, negative accelerated values shaded below zero).
        """
        if hasattr(scores, "to_numpy"):
            scores = scores.to_numpy()
        vals = np.asarray(scores, dtype=float)
        if vals.ndim != 1 or vals.size != self.region.length:
            raise ValueError(
                f"add_conservation expects 1-D array of length {self.region.length}, got {vals.shape}"
            )

        def _draw(ax, region):
            draw_conservation_track(
                ax,
                vals,
                region=region,
                pos_color=pos_color,
                neg_color=neg_color,
                ylabel=ylabel,
                ymax=ymax,
                ymin=ymin,
                theme=self.theme,
            )

        self.tracks.append(Track(weight=weight, kind="conservation", draw=_draw))
        return self

    def add_domains(
        self,
        domains,
        ylabel: str = "elements",
        weight: float = 0.85,
    ) -> "GenomeView":
        """Add a protein-domain / cis-regulatory-element capsule track.

        ``domains`` is a sequence of ``(start, end, label[, color])`` tuples or
        ``{"start", "end", "label", "color"}`` dicts.
        """
        def _draw(ax, region):
            draw_domains_track(
                ax,
                domains,
                region=region,
                ylabel=ylabel,
                theme=self.theme,
            )

        self.tracks.append(Track(weight=weight, kind="domains", draw=_draw))
        return self

    def add_baf(
        self,
        positions,
        baf,
        het_color: Optional[str] = None,
        shift_color: Optional[str] = None,
        het_band: float = 0.15,
        ylabel: str = "BAF",
        weight: float = 1.2,
    ) -> "GenomeView":
        """Add a B-Allele Frequency (0–1) scatter track for LOH / allelic imbalance."""
        def _draw(ax, region):
            draw_baf_track(
                ax,
                positions,
                baf,
                region=region,
                het_color=het_color,
                shift_color=shift_color,
                het_band=het_band,
                ylabel=ylabel,
                theme=self.theme,
            )

        self.tracks.append(Track(weight=weight, kind="baf", draw=_draw))
        return self

    def add_coverage_diff(
        self,
        bam_a: Optional[str] = None,
        bam_b: Optional[str] = None,
        depths_a: Optional[np.ndarray] = None,
        depths_b: Optional[np.ndarray] = None,
        min_mapq: int = 0,
        normalize: bool = False,
        pos_color: Optional[str] = None,
        neg_color: Optional[str] = None,
        labels: Optional[Tuple[str, str]] = None,
        ylabel: str = "Δdepth",
        ymax: Optional[float] = None,
        weight: float = 1.3,
    ) -> "GenomeView":
        """Add a bidirectional differential coverage track (``A - B``).

        Supply either two BAM paths (``bam_a``, ``bam_b``) or two precomputed
        depth arrays (``depths_a``, ``depths_b``). With ``normalize=True``,
        each profile is scaled by its mean depth before differencing so depth
        differences do not dominate fold-change patterns.
        """
        region = self.region
        if depths_a is None:
            if bam_a is None:
                raise ValueError("add_coverage_diff needs bam_a or depths_a")
            da, _ = compute_coverage(bam_a, region, min_mapq=min_mapq)
        else:
            da = np.asarray(depths_a, dtype=float)
        if depths_b is None:
            if bam_b is None:
                raise ValueError("add_coverage_diff needs bam_b or depths_b")
            db, _ = compute_coverage(bam_b, region, min_mapq=min_mapq)
        else:
            db = np.asarray(depths_b, dtype=float)

        da = np.asarray(da, dtype=float)
        db = np.asarray(db, dtype=float)
        if normalize:
            ma = float(da.mean()) if da.size else 0.0
            mb = float(db.mean()) if db.size else 0.0
            if ma > 0:
                da = da / ma
            if mb > 0:
                db = db / mb
        diff = da - db

        def _draw(ax, region):
            draw_coverage_diff_track(
                ax,
                diff,
                region=region,
                pos_color=pos_color,
                neg_color=neg_color,
                ylabel=ylabel,
                ymax=ymax,
                labels=labels,
                theme=self.theme,
            )

        self.tracks.append(Track(weight=weight, kind="coverage_diff", draw=_draw))
        return self

    @staticmethod
    def _parse_transcripts_from_gff(path, region: Region) -> List[dict]:
        """Group GTF/GFF3 exon and CDS rows by ``transcript_id`` / ``Parent``."""
        import re as _re
        from .parsers import _open_text

        gtf_re = _re.compile(r'([A-Za-z0-9_.-]+)\s+"([^"]*)"')
        rows = []
        contigs = set()
        with _open_text(path) as fh:
            for line in fh:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                parts = line.split("\t")
                if len(parts) < 9:
                    continue
                ftype = parts[2].lower()
                if ftype not in ("exon", "cds"):
                    continue
                try:
                    s0, e0 = max(0, int(parts[3]) - 1), int(parts[4])
                except ValueError:
                    continue
                if e0 <= s0:
                    continue
                contigs.add(parts[0])
                rows.append((parts[0], ftype, s0, e0, parts[6], parts[8]))

        target = _resolve_contig(region.chrom, contigs) if contigs else region.chrom
        grouped: Dict[str, dict] = {}
        for chrom, ftype, s0, e0, strand_s, attrs in rows:
            if chrom != target:
                continue
            parsed = {}
            if "=" in attrs:
                for item in attrs.split(";"):
                    if "=" in item:
                        k, v = item.split("=", 1)
                        parsed[k.strip().lower()] = v.strip()
            for k, v in gtf_re.findall(attrs):
                parsed.setdefault(k.lower(), v)
            tx_id = parsed.get("transcript_id") or parsed.get("parent") or parsed.get("id") or "tx1"
            tx_name = parsed.get("transcript_name") or parsed.get("gene_name") or tx_id
            strand = 1 if strand_s == "+" else (-1 if strand_s == "-" else 0)
            entry = grouped.setdefault(
                tx_id, {"name": tx_name, "strand": strand, "exons": [], "_cds": []}
            )
            if ftype == "exon":
                entry["exons"].append((s0, e0))
            elif ftype == "cds":
                entry["_cds"].append((s0, e0))

        out: List[dict] = []
        for entry in grouped.values():
            exons = entry["exons"] or entry["_cds"]
            if not exons:
                continue
            cds_list = entry["_cds"]
            cds_span = (
                (min(s for s, _ in cds_list), max(e for _, e in cds_list))
                if cds_list
                else None
            )
            out.append(
                {
                    "name": entry["name"],
                    "strand": entry["strand"],
                    "exons": exons,
                    "cds": cds_span,
                }
            )
        return out

    def add_base_mods(
        self,
        sites,
        weight: float = 0.5,
    ) -> "GenomeView":
        """A base-modification (methylation) track, IGV-style.

        ``sites`` maps a 0-based position to either a label (strand +1),
        ``(strand, label)``, or ``(strand, label, color)`` (or is an iterable of
        those tuples). Reads drawn with ``color_by='basemod'`` are coloured by
        the modification they span. Supports a `--basemod` BED in the CLI.
        """
        mods = self._parse_mod_sites(sites)
        if mods:
            self._base_mods.update(mods)

        def _draw(ax, region):
            draw_base_mod_track(ax, self._base_mods, region=region)

        self.tracks.append(Track(weight=weight, kind="base_mod", draw=_draw))
        return self

    def add_hic(
        self,
        matrix,
        cmap: str = "Reds",
        vmin: float = None,
        vmax: float = None,
        weight: float = 3.0,
        ylabel: str = "Hi-C contact",
        interpolation: str = "nearest",
    ) -> "GenomeView":
        """Add a Hi-C contact-map heatmap track (pyGenomeTracks 'hic' style).

        ``matrix`` is a dense ``(n, n)`` array of contact counts sampled across
        the region (bin ``i`` spans genomic bin ``i``); it is rendered as a
        heatmap aligned to the region's genomic coordinates.
        """
        mat = np.asarray(matrix, dtype=float)
        if mat.ndim != 2:
            raise ValueError(
                f"add_hic expects a 2-D contact matrix, got shape {mat.shape}"
            )

        def _draw(ax, region):
            ax.imshow(
                mat,
                aspect="auto",
                cmap=cmap,
                vmin=vmin,
                vmax=vmax,
                interpolation=interpolation,
                extent=[region.start, region.end, region.end, region.start],
                origin="upper",
                zorder=1,
                clip_on=True,
            )
            ax.set_yticks([])
            _tlabel(ax, ylabel)

        self.tracks.append(Track(weight=weight, kind="hic", draw=_draw))
        return self

    def add_tads(self, boundaries, color: str = TAD, label: str = "TAD") -> "GenomeView":
        """Add a TAD/domain-boundary track: dashed vertical lines at ``boundaries``
        (0-based positions) with a small triangle marker."""
        import matplotlib.patches as mpatches

        def _draw(ax, region):
            half_w = max(2.0, region.length * 0.008)
            for b in boundaries:
                b = float(b)
                if not (region.start <= b < region.end):
                    continue
                ax.axvline(b, color=color, ls=(0, (2, 2)), lw=0.9, alpha=0.6, zorder=2)
                ax.add_patch(
                    mpatches.Polygon(
                        [[b - half_w, 0.0], [b + half_w, 0.0], [b, 1.0]],
                        closed=True,
                        facecolor=color,
                        edgecolor="none",
                        alpha=0.85,
                        zorder=3,
                    )
                )
            ax.axhline(0, color=SPINE, lw=0.8, zorder=1)  # baseline
            ax.set_xlim(region.start, region.end)
            ax.set_ylim(-0.2, 1.0)
            ax.set_yticks([])
            _tlabel(ax, label)

        self.tracks.append(Track(weight=0.4, kind="tads", draw=_draw))
        return self

    def add_scale_bar(self, window_bp: int = None, label: str = None, weight: float = 0.3) -> "GenomeView":
        """Add a scale-bar track (pyGenomeTracks 'scale' style)."""
        import matplotlib.patches as mpatches

        def _draw(ax, region):
            wb = int(window_bp) if window_bp else max(1, int(region.length * 0.25))
            ax.add_patch(
                mpatches.Rectangle(
                    (region.start, -0.12), wb, 0.24, facecolor="#3d4451", edgecolor="none"
                )
            )
            ax.text(
                region.start + wb / 2.0,
                0.22,
                label or _human_bp(wb),
                ha="center",
                va="bottom",
                fontsize=_fs(9.5),
                color="#3d4451",
            )
            ax.set_xlim(region.start, region.end)
            ax.set_ylim(-0.3, 0.7)
            ax.set_yticks([])
            _tlabel(ax, "scale", fontsize=9)

        self.tracks.append(Track(weight=weight, kind="scale", draw=_draw))
        return self

    def add_bed_features(
        self,
        bed_path: str,
        weight: float = 1.0,
        color: str = BED,
        feature_type: str = "annotation",
    ) -> "GenomeView":
        """Add a BED/narrowPeak annotation track (pyGenomeTracks 'bed' style).
        Reads BED3+ (start/end 0-based, col4 = label); narrowPeak score is used
        to scale peak height."""
        import matplotlib.patches as mpatches

        features = _parse_bed_features(bed_path)

        def _draw(ax, region):
            for chrom, s, e, name, score in features:
                if chrom != region.chrom:
                    continue
                s = max(s, region.start)
                e = min(e, region.end)
                if e <= s:
                    continue
                h = min(1.0, 0.2 + float(score or 0) / 1000.0) if score is not None else 0.6
                ax.add_patch(
                    mpatches.Rectangle(
                        (s, 0), e - s, h, facecolor=color, edgecolor="white",
                        lw=0.4, zorder=2,
                    )
                )
                if name:
                    ax.text(s, h + 0.05, name, ha="left", va="bottom", fontsize=_fs(9), color="#57606a")
            ax.set_xlim(region.start, region.end)
            ax.set_ylim(0, 1.15)
            ax.set_yticks([])
            _tlabel(ax, feature_type, fontsize=9)

        self.tracks.append(Track(weight=weight, kind="bed", draw=_draw))
        return self

    @staticmethod
    def _parse_mod_sites(sites) -> Dict[int, tuple]:
        from .plot import base_mod_color

        mods: Dict[int, tuple] = {}
        entries = sites.items() if hasattr(sites, "items") else list(sites)
        for entry in entries:
            if hasattr(sites, "items"):
                pos, val = entry
                if isinstance(val, (tuple, list)):
                    if len(val) >= 3:
                        strand, label, color = val[0], val[1], val[2]
                    else:
                        strand, label = val[0], val[1]
                        color = base_mod_color(label)
                else:
                    strand, label, color = 1, val, base_mod_color(val)
            else:
                # (pos, strand, label[, color])
                if len(entry) == 3:
                    pos, strand, label = entry
                    color = base_mod_color(label)
                elif len(entry) == 4:
                    pos, strand, label, color = entry
                else:
                    raise ValueError(f"Unrecognised base-mod entry: {entry!r}")
            mods[int(pos)] = (int(strand), str(label), color)
        return mods

    def add_highlight_regions(
        self,
        regions,
        color: str = HIGH_BG,
        alpha: float = 0.3,
    ) -> "GenomeView":
        """Shade background ``regions`` across every track.

        ``regions`` is an iterable of ``(start, end)`` (0-based) or
        ``(start, end, color, alpha)`` tuples.
        """
        for item in regions:
            if len(item) == 2:
                start, end = item
                rcolor, ralpha = color, alpha
            elif len(item) == 4:
                start, end, rcolor, ralpha = item
            else:
                raise ValueError("highlight regions must be (start, end) or (start, end, color, alpha)")
            self._highlight_regions.append((float(start), float(end), rcolor, ralpha))
        return self

    def add_coverage_overlay(
        self,
        samples: List[Tuple[Optional[str], str, str]],
        reference: Optional[str] = None,
        min_mapq: int = 0,
        weight: float = 1.2,
        ymax: Optional[float] = None,
        label: str = "coverage",
    ) -> "GenomeView":
        """Overlay coverage from several samples on a single shared axis.

        ``samples`` is a list of ``(bam_path_or_None, color, label)``; each
        entry's coverage is drawn as an area on the same axis with a legend.
        """

        def _draw(ax, region):
            edges = np.arange(region.start, region.end + 1, dtype=float)
            series, tops = [], []
            for bam_path, color, slabel in samples:
                if bam_path is None:
                    raise ValueError("add_coverage_overlay needs a bam_path per sample")
                depths, _ = compute_coverage(bam_path, region, reference=reference, min_mapq=min_mapq)
                series.append((depths, color, slabel))
                tops.append(float(depths.max()) if depths.size else 0.0)
            top = float(ymax) if ymax is not None else max(max(tops, default=0.0), 1.0)
            for depths, color, slabel in series:
                if depths.size:
                    y_step = np.append(depths, depths[-1])
                    ax.fill_between(edges, y_step, step="post", color=color, alpha=0.32, lw=0, label=slabel)
                    ax.step(edges, y_step, where="post", color=color, lw=1.1, zorder=3)
            ax.set_ylim(0, max(top, 1e-9))
            ax.set_yticks([])
            _range_badge(ax, 0.0, top)
            if len(samples) > 1:
                leg = ax.legend(
                    fontsize=_fs(8.5),
                    frameon=True,
                    facecolor="white",
                    edgecolor=SPINE,
                    framealpha=0.92,
                    ncol=len(samples),
                    loc="upper right",
                )
                leg.get_frame().set_linewidth(0.6)
            _tlabel(ax, label)

        self.tracks.append(Track(weight=weight, kind="coverage_overlay", draw=_draw))
        return self

    def add_coverage_strands(
        self,
        bam_path: str,
        reference: Optional[Union[str, Reference]] = None,
        min_mapq: int = 0,
        weight: float = 1.4,
        forward_color: str = "#457b9d",
        reverse_color: str = "#e63946",
        ylabel: str = "depth",
        ymax: Optional[float] = None,
    ) -> "GenomeView":
        """Add strand-specific coverage (RNA-seq sense/antisense).

        Forward-strand coverage is drawn above the baseline, reverse-strand
        coverage is reflected below it, so you can read strand-specific
        transcription in one track.
        """

        def _draw(ax, region):
            edges = np.arange(region.start, region.end + 1, dtype=float)
            fwd, _ = compute_coverage(bam_path, region, reference=reference,
                                      min_mapq=min_mapq, strand="forward")
            rev, _ = compute_coverage(bam_path, region, reference=reference,
                                      min_mapq=min_mapq, strand="reverse")
            if fwd.size:
                fwd_step = np.append(fwd, fwd[-1])
                rev_step = np.append(rev, rev[-1])
                ax.fill_between(edges, fwd_step, step="post", color=forward_color, alpha=0.5, lw=0, zorder=2)
                ax.step(edges, fwd_step, where="post", color=forward_color, lw=1.1, zorder=3)
                ax.fill_between(edges, -rev_step, step="post", color=reverse_color, alpha=0.5, lw=0, zorder=2)
                ax.step(edges, -rev_step, where="post", color=reverse_color, lw=1.1, zorder=3)
            ax.axhline(0, color="#888888", lw=0.8, zorder=1)
            top = float(ymax) if ymax is not None else max(float(fwd.max()) if fwd.size else 0.0, float(rev.max()) if rev.size else 0.0, 1.0)
            ax.set_ylim(-top, top)
            ax.set_yticks([])
            _range_badge(ax, -top, top)
            _tlabel(ax, ylabel)

        self.tracks.append(Track(weight=weight, kind="coverage_strands", draw=_draw))
        return self

    def add_reads_overlay(
        self,
        samples,
        reference: Optional[Union[str, Reference]] = None,
        min_mapq: int = 0,
        max_reads: Optional[int] = None,
        weight: float = 3.0,
        label: str = "reads",
        paint_base_letters: bool = True,
    ) -> "GenomeView":
        """Overlay raw alignment reads from several BAMs on one shared axis.

        ``samples`` is a list of ``(bam_path, color, label)``. Reads from all
        samples are packed together and each sample is drawn in its own flat
        colour (with a legend), so you can compare alignments across conditions
        or replicates directly.
        """
        import matplotlib.patches as mpatches

        ref = reference or self._reference

        def _draw(ax, region):
            combined: List[Read] = []
            colors = {}
            for bam, color, slabel in samples:
                if bam is None:
                    raise ValueError("add_reads_overlay needs a bam_path per sample")
                for r in fetch_reads(bam, region, reference=ref, min_mapq=min_mapq,
                                     max_reads=max_reads):
                    r._overlay_label = slabel
                    combined.append(r)
                colors[slabel] = color

            def color_of(i, r):
                return colors.get(getattr(r, "_overlay_label", None), "#9e9e9e")

            draw_read_track(
                ax, combined, region=region, color_fn=color_of,
                paint_base_letters=paint_base_letters, display_mode="expanded",
                show_soft_clips=False,
            )
            if len(samples) > 1:
                handles = [mpatches.Patch(facecolor=c, edgecolor="none", label=lab) for _, c, lab in samples]
                leg = ax.legend(
                    handles=handles,
                    fontsize=_fs(8.5),
                    frameon=True,
                    facecolor="white",
                    edgecolor=SPINE,
                    framealpha=0.92,
                    ncol=min(3, len(samples)),
                    loc="upper right",
                )
                leg.get_frame().set_linewidth(0.6)
            _tlabel(ax, label)

        self.tracks.append(Track(weight=weight, kind="reads_overlay", draw=_draw))
        return self

    def add_sashimi_overlay(
        self,
        samples,
        reference: Optional[Union[str, Reference]] = None,
        min_counts: int = 1,
        weight: float = 1.6,
    ) -> "GenomeView":
        """Compare splice-junction usage across samples (ggsashimi-style).

        ``samples`` is a list of ``(bam_path, color, label)``; each sample's
        junctions are drawn in its own colour in a stacked band on one track.
        """
        ref = reference or self._reference

        def _draw(ax, region):
            data = []
            for bam, color, slabel in samples:
                if bam is None:
                    raise ValueError("add_sashimi_overlay needs a bam_path per sample")
                reads = fetch_reads(bam, region, reference=ref)
                counts = junction_counts(reads, region, min_counts=min_counts)
                data.append((color, slabel, counts))
            draw_sashimi_overlay_track(ax, data, region=region)

        self.tracks.append(Track(weight=weight, kind="sashimi_overlay", draw=_draw))
        return self

    def add_junctions_bed(
        self,
        bed_path: str,
        arc_color: str = SASHIMI,
        weight: float = 1.2,
        label: str = "junction",
    ) -> "GenomeView":
        """Draw precomputed splice junctions (no BAM needed).

        Accepts either a junction BED (``chrom<TAB>start<TAB>end<TAB>[name]
        <TAB>[count]``) or a STAR ``SJ.out.tab`` (auto-detected by its wider
        tab-separated format). Arc thickness/height scale with the supporting
        read count (default 1).
        """
        region = self.region
        if _looks_like_star_sj(bed_path):
            counts = _parse_star_sj(bed_path, region.chrom)
        else:
            counts = _parse_junction_bed(bed_path, region.chrom)

        def _draw(ax, region):
            draw_sashimi_track(ax, counts, region=region, arc_color=arc_color)
            _tlabel(ax, label)

        self.tracks.append(Track(weight=weight, kind="junction_bed", draw=_draw))
        return self

    def add_bedpe(
        self,
        bedpe_path: str,
        color: str = SASHIMI,
        weight: float = 1.8,
        label: str = "events",
        min_score: float = 0.0,
    ) -> "GenomeView":
        """Add interaction arcs from a BEDPE file (SVs, loops, contacts).

        Records whose **both** ends are on the viewed chromosome are drawn as
        arcs from start1 to end2; arc height scales with the BEDPE ``score``
        column (column 8; default 1.0). ``min_score`` filters weak events.
        """
        region = self.region
        arcs = [
            (s, e, sc)
            for s, e, sc in _parse_bedpe(bedpe_path, region.chrom)
            if sc >= min_score
        ]

        def _draw(ax, region):
            heights = []
            for s, e, score in arcs:
                draw_interaction_arc(
                    ax, s, e, region, color=color, strength=score, max_height=1.0
                )
                heights.append(score)
            top = 1.0 * max(heights, default=1.0)
            ax.set_xlim(region.start, region.end)
            ax.set_ylim(-0.03, top * 1.12 + 0.03)
            ax.set_yticks([])
            _tlabel(ax, label)

        self.tracks.append(Track(weight=weight, kind="bedpe", draw=_draw))
        return self

    def add_signal(
        self,
        values,
        color: str = COVERAGE,
        ylabel: str = "signal",
        ymax: Optional[float] = None,
        log: bool = False,
        weight: float = 1.0,
    ) -> "GenomeView":
        """Add a generic numeric signal track from a 1-D array.

        ``values`` has length ``region.length`` and is drawn as a filled
        stepped area aligned to the region. Pandas/polars Series and other
        array-likes (anything exposing ``to_numpy``/the buffer protocol) work
        too. Useful for any score/profile (e.g. a signal array, a per-base
        score from a model). ``log=True`` plots ``log1p(values)`` — handy for
        heavy-tailed bigwig-style signals.
        """
        region = self.region
        if hasattr(values, "to_numpy"):  # pandas/polars Series
            values = values.to_numpy()
        vals = np.asarray(values, dtype=float)
        if vals.ndim != 1:
            raise ValueError(f"add_signal expects a 1-D array, got {vals.ndim}D")
        if vals.size != region.length:
            raise ValueError(
                f"signal length {vals.size} != region length {region.length}"
            )
        if log:
            vals = np.log1p(np.clip(vals, 0.0, None))

        def _draw(ax, region):
            x = np.arange(region.start, region.end, dtype=float) + 0.5
            edges = np.arange(region.start, region.end + 1, dtype=float)
            if vals.size:
                y_step = np.append(vals, vals[-1])
                if float(vals.min()) >= 0:
                    _gradient_area(ax, x, vals, color, zorder=1)
                else:
                    ax.fill_between(edges, y_step, step="post", color=color, alpha=0.4, lw=0, zorder=1)
                ax.step(edges, y_step, where="post", color=color, lw=1.0, zorder=2)
            lo = min(0.0, float(vals.min())) if vals.size else 0.0
            hi = float(ymax) if ymax is not None else (float(vals.max()) if vals.size else 1.0)
            ax.set_ylim(min(lo, hi), max(hi, 1e-9))
            ax.set_yticks([])
            _range_badge(ax, min(lo, hi), max(hi, 1e-9))
            _tlabel(ax, ylabel)

        self.tracks.append(Track(weight=weight, kind="signal", draw=_draw))
        return self

    def add_gc(
        self,
        reference: Optional[Union[str, Reference]] = None,
        window: int = 50,
        step: int = 10,
        color: str = "#2a9d8f",
        ylabel: str = "GC%",
        weight: float = 0.8,
    ) -> "GenomeView":
        """Add a GC-content track computed from the reference sequence.

        GC% is computed in ``window``-bp windows every ``step`` bp across the
        region and drawn as a stepped line. Requires a reference fasta.
        """
        region = self.region
        ref = reference or self._reference
        if ref is None:
            raise ValueError("add_gc requires a reference fasta")
        opened = not isinstance(ref, Reference)
        r = ref if isinstance(ref, Reference) else Reference(ref)
        seq = r.get(region.chrom, region.start, region.end)
        if opened:
            r.close()
        if not seq:
            raise ValueError(
                f"reference has no sequence for {region.chrom!r} in {region!r}"
            )

        def _draw(ax, region):
            xs, gcs = [], []
            half = max(1, window // 2)
            seq_len = len(seq)
            for offset in range(0, seq_len, max(1, step)):
                lo = max(0, offset - half)
                hi = min(seq_len, offset + half)
                chunk = seq[lo:hi].upper()
                if not chunk:
                    continue
                g = chunk.count("G") + chunk.count("C")
                gc = 100.0 * g / len(chunk)
                xs.append(region.start + offset + 0.5)
                gcs.append(gc)
            if not xs:
                ax.axis("off")
                return
            x_arr = np.asarray(xs, dtype=float)
            y_arr = np.asarray(gcs, dtype=float)
            _gradient_area(ax, x_arr, y_arr, color, zorder=1)
            ax.step(x_arr, y_arr, where="mid", color=color, lw=1.0, zorder=2)
            ax.set_xlim(region.start, region.end)
            ax.set_ylim(0, 100)
            ax.set_yticks([])
            _range_badge(ax, 0.0, 100.0, suffix="%")
            _tlabel(ax, ylabel)

        self.tracks.append(Track(weight=weight, kind="gc", draw=_draw))
        return self

    def add_variants(self, source: str, color: str = "#e0492f") -> "GenomeView":
        """Mark variants from a VCF/BED file as ``REF>ALT`` across every track.

        Parses the file and registers the sites (like :meth:`add_sites`), so the
        variant positions and labels appear as markers across all stacked tracks
        in ``color``.
        """
        region = self.region
        sites = _parse_variants(source, region.chrom)
        self.sites.update(sites)
        for pos in sites:
            self._site_colors[pos] = color
        return self

    def add_arc(
        self,
        pairs,
        color: str = SASHIMI,
        weight: float = 2.0,
        label: str = "interaction",
        max_height: float = 1.0,
    ) -> "GenomeView":
        """Add generic interaction/loop arcs between genomic positions.

        ``pairs`` is an iterable of ``(start, end)`` or ``(start, end, strength)``
        where ``strength`` scales arc height (and labels arcs with strength > 1.5).
        Useful for loops, RNA-RNA contacts or any pairwise connection.
        """

        def _draw(ax, region):
            heights = []
            for item in pairs:
                if len(item) == 2:
                    s, e, strength = item[0], item[1], 1.0
                else:
                    s, e, strength = item[0], item[1], float(item[2])
                draw_interaction_arc(ax, s, e, region, color=color,
                                     strength=strength, max_height=max_height)
                heights.append(strength)
            top = max_height * max(heights, default=1.0)
            ax.set_xlim(region.start, region.end)
            ax.set_ylim(-0.03, top * 1.12 + 0.03)
            ax.set_yticks([])
            _tlabel(ax, label)

        self.tracks.append(Track(weight=weight, kind="arc", draw=_draw))
        return self

    def add_track(self, callback, weight: float = 1.0) -> "GenomeView":
        """Add a fully custom track drawn by a user callback.

        ``callback(ax, region)`` is called with the target axis and the
        ``Region``; draw anything with matplotlib on ``ax``.
        """
        def _draw(ax, region):
            callback(ax, region)

        self.tracks.append(Track(weight=weight, kind="custom", draw=_draw))
        return self

    def add_mod_fraction(
        self,
        sites,
        color: str = SASHIMI,
        ymax: float = 1.0,
        weight: float = 1.0,
        label: str = "mod%",
    ) -> "GenomeView":
        """Draw a per-site base-modification (stoichiometry) bar track.

        ``sites`` maps a 0-based position to a fraction (0-1), or to
        ``(strand, label, fraction)`` / ``(strand, label, fraction, color)``.
        Each site is drawn as a bar of height = fraction, IGV-modification style.
        """
        import matplotlib.patches as mpatches

        parsed = self._parse_mod_fraction_entries(sites, default_color=color)

        def _draw(ax, region):
            for pos, (frac, site_color) in parsed.items():
                if not region.overlaps(pos, pos + 1):
                    continue
                frac = max(0.0, min(float(ymax), frac))
                ax.add_patch(
                    mpatches.Rectangle(
                        (pos + 0.15, 0), 0.7, frac,
                        facecolor=site_color, edgecolor="none", alpha=0.9, zorder=2,
                    )
                )
            ax.set_xlim(region.start, region.end)
            ax.set_ylim(0, float(ymax) * 1.08)
            ax.set_yticks([])
            _range_badge(ax, 0.0, float(ymax))
            _tlabel(ax, label)

        self.tracks.append(Track(weight=weight, kind="mod_fraction", draw=_draw))
        return self

    def add_variant_fraction(
        self,
        bam_path: str,
        reference: Optional[Union[str, Reference]] = None,
        min_mapq: int = 0,
        color: str = "#e0492f",
        weight: float = 1.0,
        label: str = "VAF",
    ) -> "GenomeView":
        """Draw a per-base variant-allele-fraction (0-1) track from a BAM.

        For each base the fraction of reads whose base differs from the
        reference (mismatch pileup / depth) is drawn as a stepped area — useful
        for SNP/allelic-imbalance hotspots.
        """
        region = self.region
        ref = reference or self._reference
        depths, mism = compute_coverage(bam_path, region, reference=ref, min_mapq=min_mapq)
        frac = np.zeros(region.length, dtype=float)
        if mism is not None:
            np.divide(mism, depths, out=frac, where=depths > 0)

        def _draw(ax, region):
            edges = np.arange(region.start, region.end + 1, dtype=float)
            if frac.size:
                y_step = np.append(frac, frac[-1])
                ax.fill_between(edges, y_step, step="post", color=color, alpha=0.85, lw=0, zorder=2)
                ax.step(edges, y_step, where="post", color=color, lw=1.1, zorder=3)
            ax.set_xlim(region.start, region.end)
            top = float(frac.max()) if frac.size else 1.0
            ylim_top = max(top, 1e-6) * 1.1
            ax.set_ylim(0, ylim_top)
            ax.set_yticks([])
            _range_badge(ax, 0.0, max(top, 0.0))
            _tlabel(ax, label)

        self.tracks.append(Track(weight=weight, kind="variant_fraction", draw=_draw))
        return self

    def add_conversion_fraction(
        self,
        bam_path: str,
        reference: Optional[Union[str, Reference]] = None,
        min_mapq: int = 0,
        color: str = "#e63946",
        weight: float = 1.0,
        max_reads: Optional[int] = None,
        label: str = "conversion",
        sample_seed: Optional[int] = None,
    ) -> "GenomeView":
        """Draw a per-base conversion-ratio track from a BAM.

        For each position the fraction of aligned reads whose base differs from
        the reference (mismatch pile-up / depth) is drawn as a stepped area —
        the "conversion ratio" of a bisulfite-style / GLORI experiment, where a
        modified base is protected (0%) and unmodified bases are converted
        (high). Computed per-read (strand-aware) so it is consistent with the
        per-base mismatch letters drawn in the read track.
        """
        region = self.region
        ref = reference or self._reference
        reads = fetch_reads(
            bam_path, region, reference=ref, min_mapq=min_mapq,
            max_reads=max_reads, sample_seed=sample_seed,
        )
        n = region.length
        depth = np.zeros(n, dtype=float)
        conv = np.zeros(n, dtype=float)
        for r in reads:
            s = max(region.start, r.aleft)
            e = min(region.end, r.aright)
            if e <= s:
                continue
            # Count aligned exon blocks only (exclude CIGAR 'N' introns and deletions)
            for bs, be in _read_exon_blocks(r, s, e):
                depth[bs - region.start : be - region.start] += 1
            for ds, de in r.deletions:
                ds_c = max(ds, s)
                de_c = min(de, e)
                if de_c > ds_c:
                    depth[ds_c - region.start : de_c - region.start] -= 1
            for p in r.mismatches:
                if region.start <= p < region.end:
                    conv[p - region.start] += 1
        depth = np.clip(depth, 0.0, None)
        frac = np.divide(conv, depth, out=np.zeros_like(conv), where=depth > 0)

        def _draw(ax, region):
            edges = np.arange(region.start, region.end + 1, dtype=float)
            if frac.size:
                y_step = np.append(frac, frac[-1])
                ax.fill_between(edges, y_step, step="post", color=color, alpha=0.85, lw=0, zorder=2)
                ax.step(edges, y_step, where="post", color=color, lw=1.1, zorder=3)
            ax.set_xlim(region.start, region.end)
            top = float(frac.max()) if frac.size else 1.0
            ax.set_ylim(0, max(top, 1e-6) * 1.1)
            ax.set_yticks([])
            _range_badge(ax, 0.0, max(top, 0.0))
            _tlabel(ax, label)

        self.tracks.append(Track(weight=weight, kind="conversion_fraction", draw=_draw))
        return self

    def add_motifs(
        self,
        motif: str,
        reference: Optional[Union[str, Reference]] = None,
        color: str = "#8e7cc3",
        weight: float = 0.7,
        label: str = "motif",
        max_hits: int = 500,
    ) -> "GenomeView":
        """Mark occurrences of a motif in the reference (IUPAC-enabled).

        ``motif`` may contain IUPAC codes (e.g. ``DRACH`` for the m6A context);
        each occurrence is drawn as a small bar spanning the motif length.
        """
        import re as _re

        region = self.region
        ref = reference or self._reference
        if ref is None:
            raise ValueError("add_motifs requires a reference fasta")
        opened = not isinstance(ref, Reference)
        r = ref if isinstance(ref, Reference) else Reference(ref)
        seq = r.get(region.chrom, region.start, region.end)
        if opened:
            r.close()
        pattern = _re.compile(_iupac_to_regex(motif), _re.I)
        hits = []
        for m in _re.finditer(pattern, seq):
            ln = len(m.group(0) or motif)
            hits.append((region.start + m.start(), ln))
            if len(hits) >= max_hits:
                break

        def _draw(ax, region):
            import matplotlib.patches as mpatches
            for pos, ln in hits:
                ax.add_patch(
                    mpatches.Rectangle(
                        (pos, 0.05), ln, 0.55,
                        facecolor=color, edgecolor="none", alpha=0.9, zorder=2,
                    )
                )
            ax.set_xlim(region.start, region.end)
            ax.set_ylim(-0.1, 0.7)
            ax.set_yticks([])
            _tlabel(ax, label)

        self.tracks.append(Track(weight=weight, kind="motifs", draw=_draw))
        return self

    @staticmethod
    def _parse_mod_fraction_entries(
        sites, default_color: str = SASHIMI
    ) -> Dict[int, Tuple[float, str]]:
        """Normalise a mod-fraction spec to ``{0-based pos: (fraction, color)}``.

        Accepts:
        - ``{pos: fraction}``
        - ``{pos: (strand, label, fraction)}``
        - ``{pos: (strand, label, fraction, color)}``
        - iterable of ``(pos, fraction)``, ``(pos, strand, label, fraction)``,
          or ``(pos, strand, label, fraction, color)``.
        """
        out: Dict[int, Tuple[float, str]] = {}
        if hasattr(sites, "items"):
            for pos, vals in sites.items():
                site_color = default_color
                if isinstance(vals, (tuple, list)):
                    if len(vals) >= 4:
                        frac = float(vals[2])
                        site_color = str(vals[3])
                    elif len(vals) == 3:
                        frac = float(vals[2])
                    elif len(vals) == 2:
                        frac = float(vals[1])
                    else:
                        frac = float(vals[0])
                else:
                    frac = float(vals)
                out[int(pos)] = (max(0.0, min(1.0, frac)), site_color)
        else:
            for item in sites:
                site_color = default_color
                if len(item) >= 5:
                    pos, frac, site_color = item[0], float(item[3]), str(item[4])
                elif len(item) == 4:
                    pos, frac = item[0], float(item[3])
                elif len(item) >= 2:
                    pos, frac = item[0], float(item[-1])
                else:
                    raise ValueError(f"Unrecognised mod-fraction entry: {item!r}")
                out[int(pos)] = (max(0.0, min(1.0, frac)), site_color)
        return out

    @staticmethod
    def _parse_mod_fraction(sites) -> Dict[int, float]:
        """Normalise a mod-fraction spec to ``{0-based pos: fraction}``."""
        return {
            pos: frac
            for pos, (frac, _c) in GenomeView._parse_mod_fraction_entries(sites).items()
        }

    def add_reads(
        self,
        bam_path: Optional[str] = None,
        reads: Optional[List[Read]] = None,
        reference: Optional[Union[str, Reference]] = None,
        min_mapq: int = 0,
        max_reads: Optional[int] = None,
        keep_duplicates: bool = False,
        keep_secondary: bool = False,
        paint_base_letters: bool = True,
        base_fontsize: float = 11.0,
        color_by: str = "strand",
        colormap: str = "viridis",
        link_mates: bool = False,
        group_by: str = "none",
        show_soft_clips: bool = False,
        display_mode: str = "expanded",
        view_as_pairs: bool = False,
        highlight: Optional[set] = None,
        highlight_color: str = "#e67e22",
        sampling_window: int = 0,
        max_per_window: int = 0,
        show_all_bases: Optional[bool] = None,
        sort_by: str = "start",
        show_insertion_text: bool = False,
        show_deletion_text: bool = False,
        basemod_sites=None,
        sort_base_pos: Optional[int] = None,
        tag_keys: Optional[List[str]] = None,
        weight: float = 3.5,
        mismatch_colors: Optional[Dict[str, str]] = None,
        sample_seed: Optional[int] = None,
    ) -> "GenomeView":
        """Add an IGV-style aligned-reads pileup track.

        ``color_by`` may be 'strand', 'firstOfPairStrand', 'pairOrientation',
        'mapq', 'insert'/'tlen', 'unexpectedPair', 'readgroup', 'proper',
        'mate' or 'none'. ``group_by`` clusters reads vertically by the same
        set of attributes. ``link_mates`` draws connectors between the two
        mates of a paired read when both are present. ``show_soft_clips``
        draws soft-clipped ends as thin bars. ``display_mode`` is 'expanded' or
        'squished'. ``highlight`` names get a coloured outline.
        ``sampling_window``/``max_per_window`` enable IGV-style downsampling.
        ``show_all_bases`` renders every read base as a letter (base
        resolution, IGV "show all bases"); defaults to automatic for small
        regions. ``color_by``/``group_by`` also accept ``"tag:NAME"`` to
        colour/cluster reads by an auxiliary BAM tag (e.g. ``"tag:CB"`` for
        single-cell barcodes); simple scalar tags are auto-collected, or list
        them explicitly via ``tag_keys``.
        """
        region = self.region
        if show_all_bases is None:
            show_all_bases = region.length <= self.auto_base_threshold
        collect_bases = bool(show_all_bases)

        if reads is None:
            if bam_path is None:
                raise ValueError("add_reads needs bam_path or a list of reads")
            reads = fetch_reads(
                bam_path,
                region,
                reference=reference or self._reference,
                min_mapq=min_mapq,
                max_reads=max_reads,
                keep_duplicates=keep_duplicates,
                keep_secondary=keep_secondary,
                sampling_window=sampling_window,
                max_per_window=max_per_window,
                collect_bases=collect_bases,
                tag_keys=tag_keys,
                sample_seed=sample_seed,
            )

        def _draw(ax, region):
            draw_read_track(
                ax,
                reads,
                region=region,
                paint_base_letters=paint_base_letters,
                base_fontsize=base_fontsize,
                color_by=color_by,
                colormap=colormap,
                link_mates=link_mates,
                group_by=group_by,
                show_soft_clips=show_soft_clips,
                display_mode=display_mode,
                view_as_pairs=view_as_pairs,
                highlight=highlight,
                highlight_color=highlight_color,
                show_all_bases=show_all_bases,
                sort_by=sort_by,
                show_insertion_text=show_insertion_text,
                show_deletion_text=show_deletion_text,
                basemod_sites=basemod_sites or self._base_mods,
                sort_base_pos=sort_base_pos,
                mismatch_colors=mismatch_colors,
                reference=reference or self._reference,
            )

        self.tracks.append(Track(weight=weight, kind="reads", draw=_draw))
        if self._show_legend:
            items = build_legend_items(color_by, reads, group_by, basemod_sites or self._base_mods)
            if items:
                self.add_legend_items(items)
            elif color_by == "mapq":
                self._continuous_legend = ("MAPQ", colormap, 0.0, 60.0)
        return self

    def add_sashimi(
        self,
        bam_path: Optional[str] = None,
        reads: Optional[List[Read]] = None,
        min_counts: int = 1,
        arc_color: str = SASHIMI,
        weight: float = 1.2,
    ) -> "GenomeView":
        """Add a splice-junction (sashimi) track above the reads.

        Junctions are counted from CIGAR 'N' (intron-skipped) operations in
        the aligned reads via :func:`igvplot.reads.junction_counts`.
        """
        region = self.region
        if reads is None:
            if bam_path is None:
                raise ValueError("add_sashimi needs bam_path or a list of reads")
            reads = fetch_reads(bam_path, region, reference=self._reference)
        counts = junction_counts(reads, region, min_counts=min_counts)

        def _draw(ax, region):
            draw_sashimi_track(ax, counts, region=region, arc_color=arc_color)

        self.tracks.append(Track(weight=weight, kind="sashimi", draw=_draw))
        return self

    def add_sequence(
        self,
        reference: Union[str, Reference],
        weight: float = 0.5,
    ) -> "GenomeView":
        """Add a reference-base sequence row (requires the reference fasta)."""
        region = self.region
        opened = not isinstance(reference, Reference)
        ref = reference if isinstance(reference, Reference) else Reference(reference)
        seq = ref.get(region.chrom, region.start, region.end)
        if opened:
            ref.close()

        def _draw(ax, region):
            draw_sequence_track(ax, seq, region=region)

        self.tracks.append(Track(weight=weight, kind="sequence", draw=_draw))
        return self

    def bam(
        self,
        bam_path: str,
        reference: Optional[Union[str, Reference]] = None,
        coverage: bool = True,
        reads: bool = True,
        **read_kwargs,
    ) -> "GenomeView":
        """Convenience: add alignment coverage and read pile-up from one BAM."""
        ref = reference or getattr(self, "_reference", None)
        if coverage:
            self.add_coverage(bam_path, reference=ref)
        if reads:
            self.add_reads(bam_path, reference=ref, **read_kwargs)
        return self

    @property
    def figure(self):
        """Build and return the matplotlib Figure."""
        return self.render()

    def add_sites(self, sites: Dict[int, str]) -> "GenomeView":
        """Add vertical site markers across every track: ``{0-based pos: label}``."""
        self.sites.update(sites)
        return self

    def add_blank(self, weight: float = 0.3, label: Optional[str] = None) -> "GenomeView":
        """Add an empty spacer track (vertical gap) of the given height weight."""
        def _draw(ax, region):
            ax.set_xlim(region.start, region.end)
            ax.set_yticks([])
            ax.tick_params(axis="x", which="both", bottom=False, labelbottom=False)
            if label:
                _tlabel(ax, label)

        self.tracks.append(Track(weight=weight, kind="spacer", draw=_draw))
        return self

    def plot(self, fig: Optional[Figure] = None) -> Figure:
        """Alias for :meth:`render`."""
        return self.render(fig=fig)

    def __enter__(self) -> "GenomeView":
        return self

    def __exit__(self, *exc) -> None:
        self.close()

    # ------------------------------------------------------------------ #
    # rendering
    # ------------------------------------------------------------------ #
    def render(self, fig: Optional[Figure] = None) -> Figure:
        if not self.tracks:
            raise ValueError("GenomeView has no tracks to render")
        if self.region.length <= 0:
            raise ValueError(f"Cannot render an empty region: {self.region!r}")

        prev_theme = get_theme()
        active_theme = self.theme if self.theme is not None else prev_theme
        set_theme(active_theme)
        try:
            return self._render_with_theme(fig=fig, theme=active_theme)
        finally:
            if self.theme is not None:
                set_theme(prev_theme)

    def _render_with_theme(self, fig: Optional[Figure], theme: Theme) -> Figure:
        region = self.region
        n = len(self.tracks)
        is_subfig = fig is not None and not isinstance(fig, Figure)
        fig = fig or plt.figure(figsize=self.figsize, dpi=self.dpi, facecolor=theme.facecolor)
        if hasattr(fig, "patch"):
            fig.patch.set_facecolor(theme.facecolor)
        elif hasattr(fig, "set_facecolor"):
            fig.set_facecolor(theme.facecolor)
        # clamp track weights to a small positive so a 0/negative weight can't
        # produce a zero-height (or degenerate) subplot
        heights = [max(float(t.weight), 1e-3) for t in self.tracks]
        # reserve a slim top band for the alignment legend / site labels so
        # nothing overlaps the first track or title
        top = 0.96
        if self.sites:
            top = min(top, 0.92)
        will_legend = bool(self._show_legend and self._legend_items)
        will_cbar = bool(self._show_legend and not will_legend and self._continuous_legend)
        if will_legend or will_cbar:
            top = min(top, 0.92)
        if self._title:
            top = min(top, 0.87)  # extra head-room for the title + site labels + legend
        has_heatmap_cbar = any(t.kind == "heatmap" for t in self.tracks)
        gs = GridSpec(
            n,
            1,
            figure=fig,
            height_ratios=heights,
            hspace=self.track_spacing,
            left=0.09,
            right=0.955 if has_heatmap_cbar else 0.99,
            bottom=0.08,
            top=top,
        )

        axes: List = []
        shared_axes: List = []
        shared_anchor = None
        for i, track in enumerate(self.tracks):
            if track.shared_x:
                ax = fig.add_subplot(gs[i], sharex=shared_anchor)
                if shared_anchor is None:
                    shared_anchor = ax
                shared_axes.append(ax)
            else:
                ax = fig.add_subplot(gs[i])
            ax.set_facecolor(theme.axes_facecolor)
            axes.append(ax)
            track.render(ax, region)

        # Site markers & highlight regions across all genomic (shared-x) tracks.
        if self.sites and shared_axes:
            draw_sites(shared_axes, region, self.sites, site_colors=self._site_colors)

        if self._highlight_regions and shared_axes:
            for start, end, hcolor, halpha in self._highlight_regions:
                start = max(start, region.start)
                end = min(end, region.end)
                if end <= start:
                    continue
                for ax in shared_axes:
                    ax.axvspan(start, end, color=hcolor, alpha=halpha, zorder=0)

        # Finalize shared-x axes: single shared x range, 1-based genomic ruler on bottom.
        if shared_axes:
            bottom = shared_axes[-1]
            for ax in shared_axes[:-1]:
                ax.tick_params(axis="x", which="both", bottom=False, labelbottom=False, length=0)
                ax.spines["top"].set_visible(False)
                ax.spines["bottom"].set_visible(False)
                ax.spines["right"].set_visible(False)
                ax.spines["left"].set_visible(True)
                ax.spines["left"].set_color(theme.spine)
                ax.set_xlim(region.start, region.end)
                if self.show_grid:
                    ax.xaxis.grid(True, color=theme.grid, lw=0.6, zorder=0)

            # Ensure bottom axis is visible even if dna_features_viewer turned off its frame.
            bottom.set_axis_on()
            for sp in ("top", "right"):
                bottom.spines[sp].set_visible(False)
            bottom.spines["left"].set_visible(True)
            bottom.spines["bottom"].set_visible(True)
            bottom.spines["left"].set_color(theme.spine)
            bottom.spines["bottom"].set_color(theme.spine)

            bottom.set_xlim(region.start, region.end)
            bottom.xaxis.set_major_locator(_OneBasedLocator(nbins=8, integer=True))
            fmt = mticker.FuncFormatter(lambda x, p: f"{int(round(x)) + 1:,}")
            bottom.xaxis.set_major_formatter(fmt)
            bottom.tick_params(
                axis="x", which="both", bottom=True, labelbottom=True, length=3.5, colors=theme.tick
            )
            if self.show_grid:
                bottom.xaxis.grid(True, color=theme.grid, lw=0.6, zorder=0)
            bottom.set_xlabel(
                f"{region.chrom} position (1-based)", fontsize=_fs(12), color=theme.text_soft
            )

        fig.align_ylabels(axes)
        if will_legend:
            from matplotlib.patches import Patch

            seen_labels = set()
            deduped = []
            for label, color in self._legend_items:
                if label not in seen_labels:
                    seen_labels.add(label)
                    deduped.append((label, color))
            handles = [
                Patch(facecolor=color, edgecolor="none", label=label)
                for label, color in deduped
            ]
            leg_target = fig if not is_subfig else shared_axes[0]
            if not is_subfig:
                leg_target.legend(
                    handles=handles,
                    loc="lower right",
                    bbox_to_anchor=(0.955 if has_heatmap_cbar else 0.99, top + 0.012),
                    frameon=False,
                    fontsize=_fs(8.5),
                    labelcolor=theme.text_soft,
                    handlelength=1.1,
                    handleheight=0.75,
                    handletextpad=0.45,
                    columnspacing=1.0,
                    borderaxespad=0,
                    ncol=min(len(handles), 6),
                )
            elif shared_axes:
                leg_target.legend(
                    handles=handles,
                    loc="lower right",
                    bbox_to_anchor=(1.0, 1.04),
                    frameon=False,
                    fontsize=_fs(8.0),
                    labelcolor=theme.text_soft,
                    handlelength=1.0,
                    handleheight=0.7,
                    handletextpad=0.4,
                    columnspacing=0.8,
                    borderaxespad=0,
                    ncol=min(len(handles), 6),
                )
        elif will_cbar and self._continuous_legend is not None:
            import matplotlib as mpl
            import matplotlib.colors as mcolors

            cbar_label, cmap_name, vmin, vmax = self._continuous_legend
            cax = fig.add_axes([0.84, top + 0.022, 0.145, 0.014])
            norm = mcolors.Normalize(vmin=vmin, vmax=vmax)
            sm = mpl.cm.ScalarMappable(norm=norm, cmap=mpl.colormaps[cmap_name])
            cb = fig.colorbar(sm, cax=cax, orientation="horizontal")
            cb.outline.set_edgecolor(theme.spine)
            cb.outline.set_linewidth(0.6)
            cb.set_ticks([vmin, vmax])
            cb.ax.tick_params(labelsize=_fs(7.5), length=2, pad=1.5, colors=theme.text_soft)
            cax.text(
                -0.06,
                0.5,
                cbar_label,
                transform=cax.transAxes,
                ha="right",
                va="center",
                fontsize=_fs(8.0),
                color=theme.text_soft,
            )
        if self._title:
            if hasattr(fig, "suptitle"):
                fig.suptitle(self._title, fontsize=_fs(15.5), y=0.975, color=theme.text)
        if self.panel_label:
            fig.text(
                0.012,
                0.982,
                str(self.panel_label),
                ha="left",
                va="top",
                fontsize=_fs(16.0),
                weight="bold",
                color=theme.text,
            )
        if self.show_coord_header and not any(t.kind == "ideogram" for t in self.tracks):
            coord_txt = (
                f"{region.chrom}:{region.start + 1:,}-{region.end:,}  ({_human_bp(region.length)})"
            )
            fig.text(
                0.09,
                top + 0.014,
                coord_txt,
                ha="left",
                va="bottom",
                fontsize=_fs(8.8),
                color=theme.text_soft,
            )
        return fig

    def savefig(self, out_path: str, dpi: Optional[int] = None, **kwargs) -> None:
        fig = self.render()
        kwargs.setdefault("facecolor", fig.get_facecolor())
        fig.savefig(out_path, dpi=dpi or self.dpi, bbox_inches="tight", **kwargs)
        plt.close(fig)
        self.close()

    def savefig_all(
        self,
        prefix: str,
        formats: Tuple[str, ...] = ("png", "svg", "pdf"),
        dpi: Optional[int] = None,
        **kwargs,
    ) -> List[str]:
        """Render once and save to multiple formats (e.g. PNG + editable vector
        SVG & PDF for manuscript submission). Returns the list of written paths."""
        fig = self.render()
        kwargs.setdefault("facecolor", fig.get_facecolor())
        written: List[str] = []
        try:
            for fmt in formats:
                ext = str(fmt).lstrip(".")
                path = f"{prefix}.{ext}"
                fig.savefig(path, dpi=dpi or self.dpi, bbox_inches="tight", **kwargs)
                written.append(path)
        finally:
            plt.close(fig)
            self.close()
        return written

    def close(self) -> None:
        """Release any :class:`Reference` held open by this view."""
        if self._reference is not None:
            obj, self._reference = self._reference, None
            close = getattr(obj, "close", None)
            if callable(close):
                close()

    def show(self) -> None:
        self.render()
        plt.show()

    def __repr__(self) -> str:
        return (
            f"{type(self).__name__}(region={self.region!r}, "
            f"tracks={len(self.tracks)}, dpi={self.dpi})"
        )


# Friendly aliases for the single builder class. ``IGV`` and ``AlignmentView``
# are the same object as ``GenomeView``; pick whichever reads best.
IGV = AlignmentView = GenomeView


class MultiPanel:
    """Arrange multiple :class:`GenomeView` objects onto a single publication
    figure grid (side-by-side or multi-row) using matplotlib SubFigures."""

    def __init__(
        self,
        views: List[GenomeView],
        ncols: int = 2,
        figsize: Optional[Tuple[float, float]] = None,
        dpi: int = 130,
        title: Optional[str] = None,
        theme: Optional[Union[str, Theme]] = None,
        panel_labels: Union[bool, List[str]] = True,
        wspace: float = 0.08,
        hspace: float = 0.08,
    ):
        if not views:
            raise ValueError("compose / MultiPanel requires at least one GenomeView")
        self.views = list(views)
        self.ncols = max(1, min(int(ncols), len(self.views)))
        self.nrows = (len(self.views) + self.ncols - 1) // self.ncols
        self.figsize = figsize or (9.0 * self.ncols, 6.2 * self.nrows)
        self.dpi = dpi
        self.title = title
        self.theme: Optional[Theme] = get_theme(theme) if theme is not None else None
        self.panel_labels = panel_labels
        self.wspace = wspace
        self.hspace = hspace

    def render(self) -> Figure:
        prev_theme = get_theme()
        active_theme = self.theme if self.theme is not None else (self.views[0].theme or prev_theme)
        set_theme(active_theme)
        try:
            fig = plt.figure(figsize=self.figsize, dpi=self.dpi, facecolor=active_theme.facecolor)
            subfigs = fig.subfigures(
                self.nrows,
                self.ncols,
                wspace=self.wspace,
                hspace=self.hspace,
            )
            flat = list(np.atleast_1d(subfigs).ravel())
            auto_labels = [chr(ord("A") + i) for i in range(len(self.views))]
            for idx, (view, sf) in enumerate(zip(self.views, flat)):
                sf.set_facecolor(active_theme.facecolor)
                orig_panel = view.panel_label
                orig_theme = view.theme
                if view.theme is None:
                    view.theme = active_theme
                if view.panel_label is None:
                    if self.panel_labels is True:
                        view.panel_label = auto_labels[idx]
                    elif isinstance(self.panel_labels, (list, tuple)) and idx < len(self.panel_labels):
                        view.panel_label = str(self.panel_labels[idx])
                try:
                    view.render(fig=sf)
                finally:
                    view.panel_label = orig_panel
                    view.theme = orig_theme
            # Hide any unused grid cells
            for sf in flat[len(self.views) :]:
                sf.set_facecolor(active_theme.facecolor)
            if self.title:
                fig.suptitle(self.title, fontsize=_fs(17.0), y=0.995, color=active_theme.text)
            return fig
        finally:
            set_theme(prev_theme)

    def savefig(self, out_path: str, dpi: Optional[int] = None, **kwargs) -> None:
        fig = self.render()
        kwargs.setdefault("facecolor", fig.get_facecolor())
        fig.savefig(out_path, dpi=dpi or self.dpi, bbox_inches="tight", **kwargs)
        plt.close(fig)

    def savefig_all(
        self,
        prefix: str,
        formats: Tuple[str, ...] = ("png", "svg", "pdf"),
        dpi: Optional[int] = None,
        **kwargs,
    ) -> List[str]:
        fig = self.render()
        kwargs.setdefault("facecolor", fig.get_facecolor())
        written: List[str] = []
        try:
            for fmt in formats:
                ext = str(fmt).lstrip(".")
                path = f"{prefix}.{ext}"
                fig.savefig(path, dpi=dpi or self.dpi, bbox_inches="tight", **kwargs)
                written.append(path)
        finally:
            plt.close(fig)
        return written


def compose(
    views: List[GenomeView],
    ncols: int = 2,
    figsize: Optional[Tuple[float, float]] = None,
    dpi: int = 130,
    title: Optional[str] = None,
    theme: Optional[Union[str, Theme]] = None,
    panel_labels: Union[bool, List[str]] = True,
    wspace: float = 0.08,
    hspace: float = 0.08,
) -> MultiPanel:
    """Compose multiple :class:`GenomeView` objects into one multi-panel figure."""
    return MultiPanel(
        views=views,
        ncols=ncols,
        figsize=figsize,
        dpi=dpi,
        title=title,
        theme=theme,
        panel_labels=panel_labels,
        wspace=wspace,
        hspace=hspace,
    )


def plot_view(
    bam_path: Optional[str] = None,
    region=None,
    out_path: Optional[str] = None,
    features=None,
    reference: Optional[str] = None,
    sites: Optional[Dict[int, str]] = None,
    min_mapq: int = 0,
    max_reads: Optional[int] = None,
    paint_base_letters: bool = True,
    show_coverage: bool = True,
    show_sequence: bool = False,
    sashimi: bool = False,
    sashimi_min_counts: int = 1,
    color_by: str = "strand",
    colormap: str = "viridis",
    link_mates: bool = False,
    group_by: str = "none",
    show_soft_clips: bool = False,
    display_mode: str = "expanded",
    view_as_pairs: bool = False,
    highlight: Optional[set] = None,
    show_legend: bool = True,
    sampling_window: int = 0,
    max_per_window: int = 0,
    show_all_bases: Optional[bool] = None,
    sort_by: str = "start",
    show_insertion_text: bool = False,
    show_deletion_text: bool = False,
    highlight_regions=None,
    basemod=None,
    sort_base_pos: Optional[int] = None,
    title: Optional[str] = None,
    bigwig: Optional[str] = None,
    coverage_ymax: Optional[float] = None,
    figsize: Tuple[float, float] = (14, 8),
    dpi: int = 150,
    feature_types: Optional[set] = None,
    min_feature_length: int = 0,
    coverage_strand: bool = False,
    coverage_log: bool = False,
    variants=None,
    gc: bool = False,
    mismatch_colors: Optional[Dict[str, str]] = None,
    sample_seed: Optional[int] = None,
    theme: Optional[Union[str, Theme]] = None,
    **kwargs,
) -> GenomeView:
    """One-call convenience to build and (optionally) save a full view.

    Parameters
    ----------
    bam_path:
        Sorted, indexed BAM/CRAM file (required unless only features are used).
    region:
        Anything acceptable to :meth:`Region.from_any`.
    out_path:
        If given, save the figure here.
    features:
        Annotation source for the gene track (see :func:`load_features`).
    reference:
        Reference fasta path; enables mismatch detection and the sequence row.
    sites:
        ``{0-based position: label}`` vertical markers across all tracks.
    min_mapq / max_reads / paint_base_letters:
        Read-track options.
    show_coverage / show_sequence:
        Toggle the coverage and reference-sequence rows.
    sashimi / sashimi_min_counts:
        Add a splice-junction (sashimi) track and its minimum read support.
    color_by / colormap / link_mates / group_by / show_soft_clips /
    display_mode:
        Read colouring mode, colormap for continuous modes, mate linking,
        vertical read clustering, soft-clip display and display mode
        ('expanded' / 'squished').
    highlight:
        Set of read names to outline in a highlighted colour.
    show_legend:
        Draw an auto-generated alignment legend.
    sampling_window / max_per_window:
        IGV-style downsampling for very deep/large files.
    show_all_bases:
        Render every read base as a letter (base resolution). Defaults to
        automatic for small regions and forces the reference-sequence row.
    sort_by / show_insertion_text / show_deletion_text:
        Read ordering attribute and inline indel size labels.
    highlight_regions:
        Iterable of ``(start, end)`` or ``(start, end, color, alpha)`` to
        shade across all tracks.
    basemod:
        Base-modification (methylation) sites, e.g. ``{pos: "m6A"}`` or
        ``[(pos, strand, label), ...]``. Also enables ``color_by="basemod"``.
    bigwig:
        Optional BigWig file for coverage (avoids pileup on huge BAMs).
    coverage_ymax:
        Optional fixed maximum for the coverage y-axis.
    """
    if region is None:
        raise ValueError("region is required")
    region = Region.from_any(region)
    view = GenomeView(region=region, figsize=figsize, dpi=dpi, theme=theme)
    view.set_legend(show_legend)

    # Automatic base-resolution: at single-base zoom, show all read bases and
    # the reference row so mutations can be read position by position.
    if show_all_bases is None:
        show_all_bases = region.length <= view.auto_base_threshold
    if show_all_bases and reference is not None:
        show_sequence = True

    ok_to_add = False

    if sashimi and bam_path is not None:
        view.add_sashimi(bam_path, min_counts=sashimi_min_counts)
        ok_to_add = True

    if features is not None:
        view.add_features(
            features,
            feature_types=feature_types,
            min_feature_length=min_feature_length,
        )
        ok_to_add = True

    if show_coverage:
        if coverage_strand and bam_path is not None:
            view.add_coverage_strands(bam_path)
            ok_to_add = True
        elif bigwig is not None:
            view.add_coverage(bigwig=bigwig, ymax=coverage_ymax, log=coverage_log)
            ok_to_add = True
        elif bam_path is not None:
            view.add_coverage(
                bam_path,
                reference=reference,
                min_mapq=min_mapq,
                ymax=coverage_ymax,
                log=coverage_log,
            )
            ok_to_add = True

    if variants is not None:
        view.add_variants(variants)
        ok_to_add = True

    if gc and reference is not None:
        view.add_gc(reference)
        ok_to_add = True

    if basemod is not None:
        view.add_base_mods(basemod)
        ok_to_add = True

    if bam_path is not None:
        view.add_reads(
            bam_path,
            reference=reference,
            min_mapq=min_mapq,
            max_reads=max_reads,
            paint_base_letters=paint_base_letters,
            color_by=color_by,
            colormap=colormap,
            link_mates=link_mates,
            group_by=group_by,
            show_soft_clips=show_soft_clips,
            display_mode=display_mode,
            view_as_pairs=view_as_pairs,
            highlight=highlight,
            sampling_window=sampling_window,
            max_per_window=max_per_window,
            show_all_bases=show_all_bases,
            sort_by=sort_by,
            show_insertion_text=show_insertion_text,
            show_deletion_text=show_deletion_text,
            sort_base_pos=sort_base_pos,
            mismatch_colors=mismatch_colors,
            sample_seed=sample_seed,
        )
        ok_to_add = True

    if highlight_regions:
        view.add_highlight_regions(highlight_regions)

    if title:
        view.set_title(title)

    if show_sequence and reference is not None:
        view.add_sequence(reference)

    if sites:
        view.add_sites(sites)

    if not ok_to_add:
        raise ValueError("nothing to plot: provide bam_path and/or features")

    if out_path:
        view.savefig(out_path, dpi=dpi)
    return view


def summary(
    bam_path: str,
    region,
    reference: Optional[Union[str, Reference]] = None,
    min_mapq: int = 0,
) -> dict:
    """Return QC-style statistics for a BAM region.

    Returns a dict with read counts, per-base depth stats, variant/indel and
    junction counts and the insert-size distribution.
    """
    from .reads import (
        compute_coverage,
        compute_insert_sizes,
        fetch_reads,
        junction_counts,
    )

    region = Region.from_any(region)
    reads = fetch_reads(bam_path, region, reference=reference, min_mapq=min_mapq)
    depths, mism = compute_coverage(bam_path, region, reference=reference, min_mapq=min_mapq)
    sizes = compute_insert_sizes(bam_path, region, min_mapq=min_mapq)
    juncs = junction_counts(reads, region)
    n = depths.size
    return {
        "region": region,
        "n_reads": len(reads),
        "n_reverse": sum(1 for r in reads if r.is_reverse),
        "n_mismatches": sum(len(r.mismatches) for r in reads),
        "n_insertions": sum(len(r.insertions) for r in reads),
        "n_deletions": sum(len(r.deletions) for r in reads),
        "n_junctions": sum(juncs.values()),
        "mean_depth": float(depths.mean()) if n else 0.0,
        "max_depth": int(depths.max()) if n else 0,
        "n_variant_positions": int(np.count_nonzero(mism)) if mism is not None else 0,
        "insert_median": float(np.median(sizes)) if sizes.size else 0.0,
        "insert_mean": float(sizes.mean()) if sizes.size else 0.0,
    }
