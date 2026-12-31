"""Command-line interface for igvplot: ``igvplot BAM REGION [-o OUT] ...``."""
from __future__ import annotations

import argparse
import sys

from . import __version__
from .parsers import _contig_matches, _open_text
from .region import Region


def _parse_sites(bed_path: str, chrom_filter: str | None = None) -> dict:
    """Parse a BED3/4 file (plain or ``.gz``): 0-based start, optional name -> {pos: label}."""
    sites = {}
    with _open_text(bed_path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#") or line.startswith(("track", "browser")):
                continue
            parts = line.split("\t")
            try:
                chrom, start, _ = parts[0], int(parts[1]), int(parts[2])
            except (ValueError, IndexError):
                continue
            if chrom_filter is not None and not _contig_matches(chrom, chrom_filter):
                continue
            label = parts[3] if len(parts) > 3 else f"{chrom}:{start}"
            sites[start] = label
    return sites


def _parse_highlight(bed_path: str, chrom_filter: str | None = None) -> list:
    """Parse a BED3+ file (plain or ``.gz``) of regions -> list of (start, end) 0-based intervals."""
    regions = []
    with _open_text(bed_path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#") or line.startswith(("track", "browser")):
                continue
            parts = line.split("\t")
            try:
                chrom = parts[0]
                s, e = int(parts[1]), int(parts[2])
            except (ValueError, IndexError):
                continue
            if chrom_filter is not None and not _contig_matches(chrom, chrom_filter):
                continue
            regions.append((s, e))
    return regions


def _parse_variants(vcf_path: str = None, bed_path: str = None) -> list:
    """Parse a VCF or BED (plain or ``.gz``) of variant sites -> list of (chrom, pos_1based, ref, alt)."""
    variants = []
    if vcf_path:
        with _open_text(vcf_path) as fh:
            for line in fh:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                parts = line.split("\t")
                if len(parts) < 5:
                    continue
                try:
                    variants.append((parts[0], int(parts[1]), parts[3], parts[4].split(",")[0]))
                except (ValueError, IndexError):
                    continue
    elif bed_path:
        with _open_text(bed_path) as fh:
            for line in fh:
                line = line.strip()
                if not line or line.startswith("#") or line.startswith(("track", "browser")):
                    continue
                parts = line.split("\t")
                if len(parts) < 3:
                    continue
                try:
                    start = int(parts[1])
                except ValueError:
                    continue
                ref = parts[3] if len(parts) > 3 else "."
                alt = parts[4] if len(parts) > 4 else "."
                variants.append((parts[0], start + 1, ref, alt))
    return variants


def _parse_basemod(bed_path: str, chrom_filter: str | None = None) -> dict:
    """Parse a BED file (plain or ``.gz``) of base-modification sites -> {pos: (strand, label)}.
    Columns: chrom, start, end, [label], [score], [strand ('+'/'-')]."""
    mods = {}
    with _open_text(bed_path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#") or line.startswith(("track", "browser")):
                continue
            parts = line.split("\t")
            try:
                chrom, start = parts[0], int(parts[1])
            except (ValueError, IndexError):
                continue
            if chrom_filter is not None and not _contig_matches(chrom, chrom_filter):
                continue
            label = parts[3] if len(parts) > 3 else "mod"
            strand = 1
            if len(parts) > 5 and parts[5] in ("+", "-"):
                strand = 1 if parts[5] == "+" else -1
            elif len(parts) > 4 and parts[4] in ("+", "-"):
                strand = 1 if parts[4] == "+" else -1
            mods[start] = (strand, label)
    return mods


_COLOR_BY_MODES = {
    "strand", "firstOfPairStrand", "pairOrientation", "mapq", "insert",
    "tlen", "unexpectedPair", "readgroup", "proper", "mate", "basemod", "none",
}
_GROUP_BY_MODES = {
    "none", "strand", "readgroup", "proper", "mate",
    "firstOfPairStrand", "pairOrientation", "insert",
}


def _color_by_type(value: str) -> str:
    if value in _COLOR_BY_MODES or (value.lower().startswith("tag:") and value.split(":", 1)[1].strip()):
        return value
    raise argparse.ArgumentTypeError(
        f"invalid color-by mode {value!r}; choose from {', '.join(sorted(_COLOR_BY_MODES))} or 'tag:NAME'"
    )


def _group_by_type(value: str) -> str:
    if value in _GROUP_BY_MODES or (value.lower().startswith("tag:") and value.split(":", 1)[1].strip()):
        return value
    raise argparse.ArgumentTypeError(
        f"invalid group-by mode {value!r}; choose from {', '.join(sorted(_GROUP_BY_MODES))} or 'tag:NAME'"
    )


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="igvplot",
        description="IGV-style BAM read pileup, coverage and gene-feature "
        "plots in matplotlib (dna_features_viewer for the gene track).",
    )
    p.add_argument("bam", nargs="?", default=None, help="Sorted, indexed BAM/CRAM file (optional with --config)")
    p.add_argument("region", nargs="?", default=None,
                   help="Region, e.g. 'chr1:1,000-2,000' (1-based inclusive) or 'chr1:1000' (centered, with --window)")
    p.add_argument("-o", "--out", default=None, help="Output image path (e.g. locus.png)")
    p.add_argument("--config", default=None, help="Declarative .toml or .json track configuration file")
    p.add_argument("--vcf", default=None, help="VCF of sites: batch-plot one centered figure per variant")
    p.add_argument("--bed", default=None, help="BED of sites: batch-plot one centered figure per variant")
    p.add_argument("--window", type=int, default=100, help="Flanking window for centered variant plots")
    p.add_argument("--prefix", default="igvplot", help="Output prefix for batch/single plots")
    p.add_argument("--out-format", default=None, help="Output format for batch plots (png/pdf/svg)")
    p.add_argument("--sort-by-variant", action="store_true", help="Sort reads by the variant base at each site")
    p.add_argument("--vaf", action="store_true", help="Annotate the variant allele fraction in the title")
    p.add_argument("--features", default=None, help="Gene/feature annotation (.gb, .gff, .gtf) for the gene track")
    p.add_argument("--reference", "-r", default=None, help="Reference fasta (enables mismatch detection)")
    p.add_argument("--sites", default=None, help="BED file of sites to mark across all tracks")
    p.add_argument("--min-mapq", type=int, default=0, help="Drop reads below this mapping quality")
    p.add_argument("--max-reads", type=int, default=None, help="Cap the number of reads drawn")
    p.add_argument("--no-base-letters", action="store_true", help="Do not paint mismatch base letters")
    p.add_argument("--no-coverage", action="store_true", help="Omit the coverage track")
    p.add_argument("--show-sequence", action="store_true", help="Add a reference sequence row")
    p.add_argument("--bigwig", default=None, help="Use a BigWig file for coverage (avoids pileup on huge BAMs)")
    p.add_argument("--color-by", default="strand", type=_color_by_type, help="How to colour reads (including 'tag:NAME', e.g. 'tag:CB')")
    p.add_argument("--colormap", default="viridis", help="Matplotlib colormap for continuous colour modes (mapq/insert)")
    p.add_argument("--group-by", default="none", type=_group_by_type, help="Cluster reads vertically by attribute (including 'tag:NAME')")
    p.add_argument("--link-mates", action="store_true", help="Draw connectors between paired reads")
    p.add_argument("--show-soft-clips", action="store_true", help="Draw soft-clipped ends as thin bars")
    p.add_argument("--sort-by", default="start", choices=["start", "strand", "mapq", "insert", "mate_start", "name"], help="Order reads within the view")
    p.add_argument("--display-mode", default="expanded", choices=["expanded", "squished", "full"], help="Read display mode")
    p.add_argument("--view-as-pairs", action="store_true", help="Place each paired fragment on one row (IGV 'view as pairs')")
    p.add_argument("--show-insertion-text", action="store_true", help="Show inserted-base counts inline")
    p.add_argument("--show-deletion-text", action="store_true", help="Show deletion lengths inline")
    p.add_argument("--highlight-regions", default=None, help="BED file of (start,end) regions to shade across tracks")
    p.add_argument("--basemod", default=None, help="BED file of base-modification sites (col4=label, col6=strand)")
    p.add_argument("--sashimi", action="store_true", help="Add an RNA-seq splice-junction (sashimi) track")
    p.add_argument("--sashimi-min-counts", type=int, default=1, help="Minimum junction support for the sashimi track")
    p.add_argument("--figsize", type=float, nargs=2, default=(7.2, 4.4), metavar=("W", "H"), help="Figure size in inches (default: 7.2 x 4.4, Nature double-column width)")
    p.add_argument("--dpi", type=int, default=None, help="Output resolution (default: 200, or config value with --config)")
    p.add_argument("--font-size", "--fontSize", dest="font_size", type=float, default=None,
                   help="Globally scale all label fonts (points; 7 = default Nature design size)")
    p.add_argument("-V", "--version", action="version", version=f"igvplot {__version__}")
    p.add_argument("--coverage-strand", action="store_true", help="Strand-specific (sense/antisense) coverage")
    p.add_argument("--log-coverage", action="store_true", help="Plot log1p-scaled coverage")
    p.add_argument("--variants", default=None, help="VCF/BED of variants to mark (REF>ALT)")
    p.add_argument("--gc", action="store_true", help="Add a GC-content track (needs --reference)")
    p.add_argument("--title", default=None, help="Figure title")
    p.add_argument("--theme", default=None, help="Visual theme preset (editorial/nature/dark/minimal) or path to a .json theme file")
    p.add_argument("--sample-seed", type=int, default=None, help="Deterministic seed when --max-reads samples reads")
    p.add_argument("--min-feature-length", type=int, default=0, help="Drop gene features shorter than this many bp")
    return p


def _region_from_arg(region_str, window):
    """Accept 'chr:start-end' or a centered 'chr:pos' (with ``window``)."""
    if region_str is None:
        return None
    return Region.from_string(region_str, window=window)


def _centered(chrom, pos1, window):

    return Region.centered(chrom, pos1, window)


def sites_from_args(args, chrom_filter: str | None = None):
    if not args.sites:
        return None
    cache = getattr(args, "_sites_cache", None)
    if cache is None:
        cache = {}
        args._sites_cache = cache
    if chrom_filter not in cache:
        try:
            cache[chrom_filter] = _parse_sites(args.sites, chrom_filter=chrom_filter)
        except OSError as exc:
            raise SystemExit(f"igvplot: could not read sites file {args.sites!r}: {exc}")
    return cache[chrom_filter]


def _common_kwargs(args, region, out_path, title=None, sites=None, sort_base_pos=None, sort_by=None):
    """Build shared plot_view kwargs for single and batch modes."""
    chrom = region.chrom if isinstance(region, Region) else None
    return dict(
        bam_path=args.bam,
        region=region,
        out_path=out_path,
        features=args.features,
        reference=args.reference,
        sites=sites if sites is not None else sites_from_args(args, chrom_filter=chrom),
        min_mapq=args.min_mapq,
        max_reads=args.max_reads,
        paint_base_letters=not args.no_base_letters,
        show_coverage=not args.no_coverage,
        show_sequence=args.show_sequence,
        bigwig=args.bigwig,
        sashimi=args.sashimi,
        sashimi_min_counts=args.sashimi_min_counts,
        color_by=args.color_by,
        colormap=args.colormap,
        link_mates=args.link_mates,
        group_by=args.group_by,
        show_soft_clips=args.show_soft_clips,
        display_mode=args.display_mode,
        view_as_pairs=args.view_as_pairs,
        sort_by=sort_by or args.sort_by,
        sort_base_pos=sort_base_pos,
        show_insertion_text=args.show_insertion_text,
        show_deletion_text=args.show_deletion_text,
        highlight_regions=(
            _parse_highlight(args.highlight_regions, chrom_filter=chrom)
            if args.highlight_regions
            else None
        ),
        basemod=basemod_from_args(args, chrom_filter=chrom),
        coverage_strand=args.coverage_strand,
        coverage_log=args.log_coverage,
        variants=args.variants,
        gc=args.gc,
        min_feature_length=args.min_feature_length,
        sample_seed=args.sample_seed,
        theme=args.theme,
        title=title if title is not None else args.title,
        figsize=tuple(args.figsize),
        dpi=args.dpi if args.dpi is not None else 150,
    )


def basemod_from_args(args, chrom_filter: str | None = None):
    if not args.basemod:
        return None
    cache = getattr(args, "_basemod_cache", None)
    if cache is None:
        cache = {}
        args._basemod_cache = cache
    if chrom_filter not in cache:
        cache[chrom_filter] = _parse_basemod(args.basemod, chrom_filter=chrom_filter)
    return cache[chrom_filter]


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    if getattr(args, "font_size", None):
        from .plot import set_font_size

        set_font_size(args.font_size)

    # --- declarative TOML / JSON config mode -----------------------------
    if args.config:
        from .config import from_config

        try:
            view = from_config(args.config)
            if args.theme:
                view.set_theme(args.theme)
            if args.out:
                view.savefig(args.out, dpi=args.dpi)
                print(f"wrote {args.out}")
            else:
                view.show()
            return 0
        except Exception as exc:
            print(f"igvplot error: {exc}", file=sys.stderr)
            return 1

    if not args.bam:
        print("igvplot: a BAM/CRAM path (or --config) is required", file=sys.stderr)
        build_parser().print_help()
        return 2

    out_fmt = args.out_format or "png"

    # --- variant / region batch mode -------------------------------------
    if args.vcf or args.bed:
        variants = _parse_variants(args.vcf, args.bed)
        if not variants:
            print("igvplot: no variants parsed from input", file=sys.stderr)
            return 2
        from .reads import variant_allele_fraction
        from .view import plot_view

        for chrom, pos, ref, alt in variants:
            region = _centered(chrom, pos, args.window)
            site_label = f"{ref}> {alt}".replace("> ", ">") if ref and alt else "variant"
            title = f"{chrom}:{pos} {ref}>{alt}" if ref and alt else f"{chrom}:{pos}"
            if args.vaf:
                vaf, depth, altc = variant_allele_fraction(
                    args.bam, chrom, pos - 1, reference=args.reference, min_mapq=args.min_mapq
                )
                title += f"  VAF={vaf:.2f} ({altc}/{depth})"
            out = f"{args.prefix}_{chrom}_{pos}.{out_fmt}"
            merged_sites = dict(sites_from_args(args, chrom_filter=chrom) or {})
            merged_sites[pos - 1] = site_label
            plot_view(
                **_common_kwargs(
                    args,
                    region,
                    out,
                    title=title,
                    sites=merged_sites,
                    sort_base_pos=(pos - 1) if args.sort_by_variant else None,
                    sort_by="base" if args.sort_by_variant else None,
                )
            )
            print(f"wrote {out}")
        return 0

    # --- single region ----------------------------------------------------
    if args.region is None:
        print("igvplot: a region (or --vcf/--bed) is required", file=sys.stderr)
        build_parser().print_help()
        return 2

    try:
        region = _region_from_arg(args.region, args.window) if args.region else args.region
        kwargs = _common_kwargs(args, region, args.out)
        from .view import plot_view

        view = plot_view(**kwargs)
    except Exception as exc:  # keep CLI errors user-friendly
        print(f"igvplot error: {exc}", file=sys.stderr)
        return 1

    if args.out:
        print(f"wrote {args.out}")
    else:
        view.show()
    return 0


if __name__ == "__main__":
    sys.exit(main())
