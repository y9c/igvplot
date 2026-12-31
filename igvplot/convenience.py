"""High-level one-call convenience helpers: :func:`plot_view` and :func:`summary`."""
from __future__ import annotations

from typing import Dict, Optional, Tuple, Union

import numpy as np

from .reads import (
    Reference,
    compute_coverage,
    compute_insert_sizes,
    fetch_reads,
    junction_counts,
)
from .region import Region
from .theme import Theme

__all__ = ["plot_view", "summary"]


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
    figsize: Tuple[float, float] = (7.2, 4.4),
    dpi: int = 200,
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
):
    """One-call convenience to build and (optionally) save a full view."""
    from .view import GenomeView

    if region is None:
        raise ValueError("region is required")
    region = Region.from_any(region)
    view = GenomeView(region=region, figsize=figsize, dpi=dpi, theme=theme)
    view.set_legend(show_legend)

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
    """Return QC-style statistics for a BAM region."""
    region = Region.from_any(region)
    reads = fetch_reads(bam_path, region, reference=reference, min_mapq=min_mapq)
    depths, mism = compute_coverage(bam_path, region, reference=reference, min_mapq=min_mapq)
    sizes = compute_insert_sizes(
        bam_path, region, min_mapq=min_mapq, reference=reference
    )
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
