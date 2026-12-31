#!/usr/bin/env python3
"""Build the flat, fast static HTML documentation site + ``llms.txt`` for igvplot.

All 18 gallery figures are batch-generated & compressed by
``examples/generate_gallery.py``, synced into ``docs/assets/img/`` alongside
lightweight thumbnails in ``docs/assets/img/thumb/`` for instant page loads.

Usage::

    python scripts/build_docs.py                 # build HTML + llms.txt + thumbnails
    python scripts/build_docs.py --with-figures  # regenerate ALL 18 figures first
"""
from __future__ import annotations

import argparse
import html
import json
import shutil
import subprocess
import sys
from pathlib import Path
from typing import List, Tuple

from PIL import Image

REPO = Path(__file__).resolve().parent.parent
DOCS = REPO / "docs"
EXAMPLES = REPO / "examples"
IMG_OUT = DOCS / "assets" / "img"
THUMB_OUT = IMG_OUT / "thumb"

sys.path.insert(0, str(REPO))
import igvplot  # noqa: E402
from igvplot.theme import THEMES  # noqa: E402

VERSION = igvplot.__version__

# Flat 3-page navigation (minimal depth, maximum information density)
NAV_ITEMS = [
    ("index.html", "Overview", '<path d="m3 10.5 9-7 9 7V20a1 1 0 0 1-1 1h-5v-6H9v6H4a1 1 0 0 1-1-1z"/>'),
    ("gallery.html", "Gallery (18)", '<rect x="3" y="3" width="18" height="18" rx="2"/><circle cx="9" cy="9" r="2"/><path d="m21 15-5-5L5 21"/>'),
    ("reference.html", "Reference", '<path d="M4 6h16M4 12h16M4 18h10"/>'),
]

GALLERY_META = [
    ("gallery_hero.png", "Default Locus View", "alignment", True,
     "Sashimi splice arcs, SnapGene-flat gene features, gradient coverage with variant pileup, paired & spliced reads, and reference row."),
    ("gallery_base_level.png", "Base-Resolution Zoom", "alignment", False,
     "Every aligned read base rendered letter-by-letter against the reference row; SNPs, insertions (+), and deletions (−)."),
    ("gallery_color_pair.png", "Pair Orientation & Strand", "alignment", False,
     "Reads coloured by mate orientation (FF/FR/RF/RR), clustered by strand with mate connectors and soft clips."),
    ("gallery_color_readgroup.png", "Read Group Clustering", "alignment", False,
     "Row-isolated vertical bands by read group or single-cell BAM tag (tag:CB)."),
    ("gallery_color_mapq.png", "Continuous MAPQ Colorbar", "alignment", False,
     "Reads shaded continuously by mapping quality (0–60) with a compact horizontal colorbar."),
    ("gallery_basemod.png", "m6A GLORI Conversion Overview", "epitranscriptomics", True,
     "Negative-method GLORI view: unmodified A→G / T→C conversions show as crisp 1-bp red bars while protected m6A sites dip to ~0%."),
    ("gallery_basemod_zoom.png", "m6A GLORI Intron Zoom", "epitranscriptomics", False,
     "Base-level zoom across a spliced intron showing exon-block separation and single-base protection at m6A sites."),
    ("gallery_epigenetics.png", "m5C Stoichiometry & Bisulfite", "epitranscriptomics", False,
     "Per-site modification stoichiometry bars (add_mod_fraction) aligned above bisulfite C→T reads."),
    ("gallery_overlay.png", "Multi-Sample Coverage Overlay", "comparison", False,
     "Multiple replicate coverage profiles overlaid on one shared axis with highlight intervals."),
    ("gallery_compare.png", "Splicing & Strand Comparison", "comparison", False,
     "Sense/antisense strand coverage, stacked multi-sample sashimi arcs, and overlaid read alignments."),
    ("gallery_gwas_multiomics.png", "GWAS & Multi-Omics Locus", "multiomics", True,
     "Ideogram, LocusZoom regional Manhattan with LD r², collision-aware lollipops, 6-cell-type heatmap, and isoforms (theme='nature')."),
    ("gallery_cancer_epigenome.png", "Cancer Epigenome & CNV", "multiomics", True,
     "CNV log2 segments + bin scatter, Tumor vs Normal smoothed CpG β, bidirectional PhyloP, cCRE capsules, and isoforms."),
    ("gallery_multipanel.png", "Multi-Panel Publication Layout", "multiomics", True,
     "Two independent GenomeView panels composed via igvplot.compose() with automatic a/b panel letters."),
    ("gallery_base_composition.png", "Per-Base A/C/G/T Composition", "alignment", False,
     "Batched PolyCollection A/C/G/T stacked bars aligned to base-resolution read pileups."),
    ("gallery_theme_dark.png", "Dark Theme Showcase", "themes", True,
     "Built-in theme='dark' harmonising ideogram, sashimi, isoforms, coverage, and categorical reads."),
    ("gallery_hic.png", "Hi-C Contact Map & TADs", "chromatin", False,
     "Scale bar, Hi-C contact heatmap, TAD boundary triangles, genes, coverage, and reads."),
    ("gallery_variants.png", "Variant-Centred VAF & Base Mods", "epitranscriptomics", False,
     "Variant-centred locus with VAF summary in title and strand-aware modification markers."),
    ("gallery_tracks.png", "GC%, Signals, Loops & VCF", "chromatin", False,
     "GC% profile, numeric signal, chromatin interaction loops (add_arc), VCF markers, coverage, and reads."),
]

HERO_TABS = [
    ("m6A GLORI", "gallery_basemod.png",
     "GLORI negative-method epitranscriptomics: A→G / T→C conversion ratio + 1-bp mismatch bars showing protected m6A gaps across opposite-strand spliced genes."),
    ("Default Locus", "gallery_hero.png",
     "Sashimi arcs + SnapGene-flat genes + gradient coverage + 301 zero-moire reads + precision 1-based ruler (7.2 in, Arial 5–7 pt)."),
    ("GWAS Multi-Omics", "gallery_gwas_multiomics.png",
     "Ideogram + LocusZoom LD Manhattan + collision-aware lollipops + 6-cell-type heatmap + GENCODE isoforms (theme='nature')."),
    ("Cancer Epigenome", "gallery_cancer_epigenome.png",
     "CNV log2 segments + Tumor vs Normal Gaussian-smoothed CpG β + PhyloP conservation + cCREs + isoforms."),
    ("Multi-Panel", "gallery_multipanel.png",
     "Side-by-side igvplot.compose([v1, v2], ncols=2) with automatic a/b panel labels, BAF/LOH, and differential coverage."),
    ("Dark Theme", "gallery_theme_dark.png",
     "Built-in theme='dark' with obsidian studio panels, luminous sashimi arcs, isoforms, coverage, and grouped reads."),
]


def _esc(text: str) -> str:
    return html.escape(str(text), quote=True)


def code_block(code: str) -> str:
    return (
        '<div class="code-wrap">'
        '<button class="copy-btn" type="button">Copy</button>'
        f"<pre><code>{_esc(code.strip())}</code></pre>"
        "</div>"
    )


def build_llms_txt() -> str:
    """Generate the concise, complete single-file Markdown guide for AI agents."""
    return f"""# igvplot v{VERSION} — AI Agent Guide

> Publication-grade IGV-style genomic visualization in matplotlib.
> Default 1:1 Nature double-column scale (`figsize=(7.2, 4.4)` inches = 183 mm, `dpi=200`, Arial 5.5–7.0 pt regular, bold only on title / panel letters / lead SNP).
> Docs: https://yech.xyz/igvplot/ | PyPI: https://pypi.org/project/igvplot/ | Repo: https://github.com/y9c/igvplot

## Install

```bash
pip install igvplot                 # Python >= 3.9; BAM/CRAM + GFF3/GTF/GenBank built-in
pip install "igvplot[bigwig]"       # optional pyBigWig (fallback: UCSC bigWigToBedGraph)
```

## Critical Coordinate Rules

- **Region strings** (`"chr1:1,000-2,000"`, `"chr1:1,000"`) are **1-based inclusive** (human/IGV convention).
- **Tuples, `Region(chrom, start, end)`, `sites={{pos: label}}`, BED intervals, and numpy arrays** are **0-based half-open** (`[start, end)`), matching `pysam`.
- Contig aliases (`chr1` <-> `1`, `chrM` <-> `MT`) are resolved automatically across BAM/CRAM, FASTA, GFF3/GTF, BigWig, BED, and VCF.

## 1. Fluent Python API (`IGV == GenomeView == AlignmentView`)

Use `with IGV(...)` so the FASTA `Reference` handle closes cleanly. Call order = top-to-bottom track order.

```python
from igvplot import IGV

with IGV("chr1:1,000-2,000", reference="genome.fa", theme="editorial", dpi=200) as igv:
    (
        igv
        .add_ideogram(chrom_length=248_956_422)
        .add_sashimi("rna.bam", min_counts=2)
        .add_transcripts("gencode.gtf.gz")
        .add_coverage("rna.bam")                  # inherits view reference automatically
        .add_reads(
            "rna.bam",
            color_by="strand",                    # or "pairOrientation", "readgroup", "mapq", "tag:CB"
            group_by="strand",                    # row-isolated vertical bands; also accepts "tag:CB"
            view_as_pairs=True,
            link_mates=True,
            max_reads=120,
            sample_seed=42,
            mismatch_colors={{"A>G": "#e04f5f", "T>C": "#e04f5f"}},
        )
        .add_sequence()                           # inherits view reference automatically
        .add_sites({{1050: "m6A"}})                 # 0-based position
        .savefig_all("locus", formats=("png", "svg", "pdf"))
    )
```

## 2. One-Call Convenience & QC

```python
import igvplot

igvplot.plot_view(
    bam_path="sample.bam", region="chr1:1,000-2,000",
    features="ann.gff3", reference="genome.fa",
    sites={{1050: "SNP"}}, sashimi=True, theme="nature", out_path="locus.png",
)

stats = igvplot.summary("sample.bam", "chr1:1,000-2,000", reference="genome.fa")
# keys: region, n_reads, n_reverse, n_mismatches, n_insertions, n_deletions,
#       n_junctions, mean_depth, max_depth, n_variant_positions, insert_median, insert_mean
```

## 3. All Track Methods (`GenomeView.add_*`)

### Alignment & Coverage
- `add_reads(bam_path=None, reads=None, reference=None, min_mapq=0, max_reads=None, color_by="strand", group_by="none", sort_by="start", sort_base_pos=None, display_mode="expanded", view_as_pairs=False, link_mates=False, show_soft_clips=False, show_all_bases=None, mismatch_colors=None, sample_seed=None, weight=3.5)`
  - `color_by`: `"strand"`, `"firstOfPairStrand"`, `"pairOrientation"`, `"readgroup"`, `"mapq"`, `"insert"`, `"unexpectedPair"`, `"proper"`, `"mate"`, `"basemod"`, `"tag:NAME"`, `"none"`.
  - `group_by`: `"none"`, `"strand"`, `"readgroup"`, `"proper"`, `"mate"`, `"firstOfPairStrand"`, `"pairOrientation"`, `"insert"`, `"tag:NAME"`.
  - `sort_by`: `"start"`, `"strand"`, `"mapq"`, `"insert"`, `"mate_start"`, `"name"`, `"base"`.
- `add_coverage(bam_path=None, bigwig=None, depths=None, reference=None, min_mapq=0, strand=None, ymax=None, log=False, ylabel="depth", weight=1.0)`
- `add_coverage_strands(bam_path, reference=None, min_mapq=0, ymax=None, ylabel="depth", weight=1.4)`
- `add_coverage_overlay(samples=[(bam, color, label), ...], ymax=None, label="coverage", weight=1.2)`
- `add_coverage_diff(bam_a=None, bam_b=None, depths_a=None, depths_b=None, normalize=False, labels=("A", "B"), ylabel="Δdepth", weight=1.3)`
- `add_reads_overlay(samples=[(bam, color, label), ...], max_reads=None, weight=3.0)`
- `add_sashimi(bam_path=None, reads=None, min_counts=1, weight=1.2)`
- `add_sashimi_overlay(samples=[(bam, color, label), ...], min_counts=1, weight=1.6)`
- `add_junctions_bed(bed_path, label="junction", weight=1.2)` — accepts junction BED or STAR `SJ.out.tab`.
- `add_base_composition(bam_path=None, counts=None, normalize=True, min_depth=1, ylabel="bases", weight=1.2)`
- `add_sequence(reference=None, weight=0.5)`

### Epitranscriptomics
- `add_conversion_fraction(bam_path, reference=None, min_mapq=0, max_reads=None, label="conversion", weight=1.0)`
- `add_base_mods(sites={{pos: (strand, label[, color])}}, weight=0.5)`
- `add_mod_fraction(sites={{pos: frac}} | {{pos: (strand, label, frac[, color])}}, ymax=1.0, label="mod%", weight=1.0)`
- `add_variant_fraction(bam_path, reference=None, min_mapq=0, label="VAF", weight=1.0)`
- `add_motifs(motif="DRACH", reference=None, label="motif", weight=0.7)`

### Multi-Omics, GWAS & Cancer
- `add_ideogram(chrom_length=None, bands=None, centromere=None, show_coords=True, weight=0.48)`
- `add_manhattan(positions, values, is_pvalue=False, ld=None, threshold=None, lead_pos=None, lead_label=None, ylabel="-log10(P)", weight=1.8)`
- `add_lollipop(sites={{pos: (val, label[, color])}}, baseline=0.0, ylabel="score", weight=1.3)` — automatic collision staggering.
- `add_heatmap(matrix, row_labels=None, cmap=None, vmin=None, vmax=None, show_colorbar=True, weight=2.0)`
- `add_methylation(positions=None, beta=None, coverage=None, series=None, smooth=True, bandwidth=None, ylabel="methylation", weight=1.5)`
- `add_cnv(segments=[(s, e, log2), ...], bin_positions=None, bin_values=None, gain_threshold=0.25, loss_threshold=-0.25, weight=1.4)`
- `add_baf(positions, baf, het_band=0.15, ylabel="BAF", weight=1.2)`
- `add_conservation(scores, ylabel="PhyloP", weight=1.1)`
- `add_domains(domains=[(s, e, label[, color]), ...], ylabel="elements", weight=0.85)` — auto inside-or-above labels.
- `add_transcripts(source, show_labels=True, ylabel="isoforms", weight=1.3)` — list of dicts or GTF/GFF3 path.

### Chromatin, Annotations & Utilities
- `add_hic(matrix, cmap="Reds", weight=3.0)` / `add_tads(boundaries, label="TAD")`
- `add_arc(pairs=[(s, e[, strength]), ...], label="interaction", weight=2.0)` / `add_bedpe(bedpe_path, min_score=0.0)`
- `add_features(source, feature_types=None, min_feature_length=0, ylabel="genes", weight=0.9)` — `.gb`/`.gff3`/`.gtf`/`.gz`/`SeqRecord`.
- `add_bed_features(bed_path, feature_type="annotation", weight=1.0)`
- `add_gc(reference=None, window=50, step=10, weight=0.8)` / `add_signal(values, ylabel="signal", log=False, weight=1.0)`
- `add_sites(sites={{pos: label}})` / `add_variants(vcf_or_bed_path)` / `add_highlight_regions([(s, e[, color, alpha])])`
- `add_scale_bar(window_bp=None)` / `add_blank(weight=0.3)` / `add_track(callback, weight=1.0)`

## 4. Themes, Layout, Multi-Panel & Custom Plugins

```python
import igvplot

# Built-in JSON themes: "editorial", "nature", "dark", "minimal" (or "./my_theme.json")
igvplot.set_theme("nature")
custom = igvplot.get_theme("editorial").with_overrides(primary="#1d4ed8")
custom.to_json("lab.json")
igvplot.register_theme("lab", "lab.json")

# Fine layout control
view.set_layout(left=0.12, track_spacing=0.14, show_grid=True, show_coord_header=True)

# Multi-panel composition
igvplot.compose([view_a, view_b], ncols=2, panel_labels=["a", "b"]).savefig_all("fig1")

# Custom plugin track (works in Python view.add(...) AND TOML/JSON configs)
@igvplot.register_track("footprints", default_weight=1.0)
def draw_footprints(ax, region, positions, scores):
    ax.stem(positions, scores, basefmt=" ")
    ax.set_yticks([])
```

## 5. Declarative TOML / JSON & CLI

```toml
# locus.toml
region = "chr1:1,000-2,000"
reference = "genome.fa"
theme = "nature"
figsize = [7.2, 4.4]
dpi = 200

[layout]
show_grid = true
track_spacing = 0.14

[[tracks]]
type = "coverage"
bam_path = "sample.bam"

[[tracks]]
type = "reads"
bam_path = "sample.bam"
color_by = "strand"
```

```bash
igvplot --config locus.toml -o locus.png
igvplot sample.bam chr1:1,000-2,000 -o locus.png --features ann.gff3 -r genome.fa --sashimi --theme editorial
igvplot sample.bam --vcf variants.vcf -r genome.fa --window 100 --prefix var --sort-by-variant --vaf
```
"""


def build_search_index() -> List[dict]:
    items = [
        {"title": "Overview & Quick Start", "section": "Overview", "url": "index.html", "keywords": "igvplot install bam coverage reads matplotlib llms.txt"},
        {"title": "Install & Quick Start", "section": "Overview", "url": "index.html#quickstart", "keywords": "pip install plot_view IGV toml cli"},
        {"title": "AI Agent Guide (llms.txt)", "section": "AI Agents", "url": "llms.txt", "keywords": "ai agent llms.txt markdown claude cursor codex"},
        {"title": "Visual Gallery (18 Figures)", "section": "Gallery", "url": "gallery.html", "keywords": "gallery figures examples hero dark gwas hic basemod"},
        {"title": "Alignment & Coverage Tracks", "section": "Reference", "url": "reference.html#alignment", "keywords": "add_reads add_coverage add_sashimi add_base_composition add_sequence tag:CB"},
        {"title": "Epitranscriptomics Tracks", "section": "Reference", "url": "reference.html#epitranscriptomics", "keywords": "m6A GLORI m5C bisulfite add_conversion_fraction add_base_mods add_mod_fraction add_motifs DRACH"},
        {"title": "Multi-Omics, GWAS & Cancer", "section": "Reference", "url": "reference.html#multiomics", "keywords": "add_ideogram add_manhattan add_lollipop add_heatmap add_methylation add_cnv add_baf add_coverage_diff add_conservation add_domains add_transcripts"},
        {"title": "Chromatin, Hi-C & Utilities", "section": "Reference", "url": "reference.html#chromatin", "keywords": "add_hic add_tads add_arc add_bedpe add_gc add_signal add_bed_features add_scale_bar"},
        {"title": "Custom Track Plugins (@register_track)", "section": "Reference", "url": "reference.html#plugins", "keywords": "register_track TrackRegistry view.add custom plugin"},
        {"title": "Themes, Layout & compose()", "section": "Reference", "url": "reference.html#themes", "keywords": "editorial nature dark minimal theme.json LayoutConfig MultiPanel compose savefig_all svg pdf"},
        {"title": "CLI & Declarative Config", "section": "Reference", "url": "reference.html#cli", "keywords": "igvplot cli --config --theme --vcf --vaf --color-by --group-by"},
    ]
    for fname, title, cat, _, desc in GALLERY_META:
        items.append({
            "title": title,
            "section": f"Gallery · {cat}",
            "url": f"gallery.html#{fname.replace('.png', '')}",
            "keywords": f"{title} {cat} {desc} {fname}",
        })
    return items


def render_page(
    *,
    filename: str,
    title: str,
    description: str,
    body_html: str,
    toc: List[Tuple[str, str]],
    search_index_json: str,
    wide: bool = False,
) -> str:
    nav_li = []
    for href, label, svg_path in NAV_ITEMS:
        cls = "nav-item active" if href == filename else "nav-item"
        aria = ' aria-current="page"' if href == filename else ""
        nav_li.append(
            f'<li class="{cls}"><a{aria} href="{href}">'
            f'<svg width="16" height="16" viewBox="0 0 24 24" fill="none" stroke="currentColor" '
            f'stroke-width="2" stroke-linecap="round" stroke-linejoin="round">{svg_path}</svg>'
            f"{_esc(label)}</a></li>"
        )

    toc_html = ""
    if toc and not wide:
        links = "".join(
            f'<li><a href="#{_esc(anchor)}">{_esc(lbl)}</a></li>'
            for anchor, lbl in toc
        )
        toc_html = (
            '<aside class="site-toc" aria-label="On this page">'
            '<div class="toc-title">On this page</div>'
            f'<ul class="toc-list">{links}</ul>'
            "</aside>"
        )

    main_cls = "site-main wide" if wide else "site-main"
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{_esc(title)} — igvplot</title>
<meta name="description" content="{_esc(description)}">
<script>try{{var t=localStorage.getItem('igvplot-theme');if(t==='light'||t==='dark')document.documentElement.setAttribute('data-theme',t);}}catch(e){{}}</script>
<link rel="stylesheet" href="assets/css/site.css?v={_esc(VERSION)}">
</head>
<body>
<header class="site-header">
  <div class="header-left">
    <button id="nav-toggle" class="icon-btn nav-toggle" type="button" aria-label="Toggle navigation" aria-expanded="false">
      <svg width="18" height="18" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round"><path d="M4 6h16M4 12h16M4 18h16"/></svg>
    </button>
    <a class="brand-link" href="index.html">
      <img class="brand-mark brand-mark-light" src="logo.svg" alt="igvplot">
      <img class="brand-mark brand-mark-dark" src="logo-dark.svg" alt="igvplot">
    </a>
    <span class="version-tag">v{_esc(VERSION)}</span>
  </div>
  <div class="header-right">
    <button class="copy-ai-btn" type="button" data-copy-ai title="Copy full Markdown guide for AI coding agents">
      <svg width="14" height="14" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round"><rect x="9" y="9" width="13" height="13" rx="2"/><path d="M5 15H4a2 2 0 0 1-2-2V4a2 2 0 0 1 2-2h9a2 2 0 0 1 2 2v1"/></svg>
      <span>Copy for AI (.md)</span>
    </button>
    <a class="header-link" href="llms.txt" target="_blank" rel="noopener"><span>llms.txt</span></a>
    <button id="theme-toggle" class="icon-btn" type="button" aria-label="Toggle theme"></button>
    <a class="header-link" href="https://pypi.org/project/igvplot/" target="_blank" rel="noopener"><span>PyPI</span></a>
    <a class="header-link" href="https://github.com/y9c/igvplot" target="_blank" rel="noopener">
      <svg width="16" height="16" viewBox="0 0 24 24" fill="currentColor" aria-hidden="true"><path d="M12 .5C5.65.5.5 5.65.5 12c0 5.08 3.29 9.39 7.86 10.91.57.1.78-.25.78-.55v-2.1c-3.2.7-3.87-1.36-3.87-1.36-.52-1.33-1.28-1.69-1.28-1.69-1.05-.72.08-.7.08-.7 1.16.08 1.77 1.19 1.77 1.19 1.03 1.76 2.7 1.25 3.36.96.1-.75.4-1.25.73-1.54-2.55-.29-5.24-1.28-5.24-5.68 0-1.26.45-2.28 1.19-3.09-.12-.29-.52-1.46.11-3.04 0 0 .97-.31 3.18 1.18a11.05 11.05 0 0 1 5.8 0c2.2-1.49 3.17-1.18 3.17-1.18.63 1.58.23 2.75.11 3.04.74.81 1.19 1.83 1.19 3.09 0 4.41-2.69 5.39-5.26 5.67.41.35.78 1.05.78 2.12v3.14c0 .31.21.66.79.55A11.51 11.51 0 0 0 23.5 12C23.5 5.65 18.35.5 12 .5z"/></svg>
      <span>GitHub</span>
    </a>
  </div>
  <div id="read-progress" class="read-progress" aria-hidden="true"></div>
</header>

<div class="site-shell">
  <nav class="site-nav" aria-label="Main">
    <div class="search-box">
      <svg class="search-icon" width="15" height="15" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round"><circle cx="11" cy="11" r="7"/><path d="m20 20-3.5-3.5"/></svg>
      <input id="site-search" class="site-search-input" type="search" placeholder="Search docs&hellip;" autocomplete="off">
      <span class="search-kbd">/</span>
      <div id="site-search-results" class="site-search-results" role="listbox" hidden></div>
    </div>
    <div>
      <div class="nav-section-label">Navigation</div>
      <ul class="nav-list">{"".join(nav_li)}</ul>
    </div>
    <div class="nav-install">
      <strong>Install</strong>
      Python &ge; 3.9 &middot; 1:1 Nature 7.2 in
      <code>pip install igvplot</code>
    </div>
  </nav>

  <div class="{main_cls}">
    <main class="site-content" id="content">
      {body_html}
      <footer class="site-footer">
        <span>igvplot v{_esc(VERSION)} &middot; MIT License</span>
        <span><a href="llms.txt">llms.txt</a> &middot; <a href="gallery.html">18 Figures</a> &middot; <a href="https://github.com/y9c/igvplot">y9c/igvplot</a></span>
      </footer>
    </main>
    {toc_html}
  </div>
</div>

<div id="lightbox" class="lightbox" hidden role="dialog" aria-modal="true" aria-label="Image preview">
  <img id="lightbox-img" src="" alt="">
  <div id="lightbox-caption" class="lightbox-caption"></div>
</div>

<script>window.IGVPLOT_SEARCH_INDEX = {search_index_json};</script>
<script src="assets/js/site.js?v={_esc(VERSION)}"></script>
</body>
</html>
"""


def page_index() -> Tuple[str, List[Tuple[str, str]]]:
    tabs_html = []
    for i, (label, fname, cap) in enumerate(HERO_TABS):
        active = " active" if i == 0 else ""
        sel = "true" if i == 0 else "false"
        tabs_html.append(
            f'<button class="showcase-tab{active}" type="button" role="tab" aria-selected="{sel}" '
            f'data-src="assets/img/{_esc(fname)}" data-cap="{_esc(cap)}" data-file="examples/{_esc(fname)}">'
            f"{_esc(label)}</button>"
        )
    first_lbl, first_fn, first_cap = HERO_TABS[0]

    py_code = '''from igvplot import IGV

with IGV("chr1:1,000-2,000", reference="genome.fa", theme="editorial") as igv:
    (
        igv
        .add_sashimi("rna.bam")
        .add_features("annotation.gff3")
        .add_coverage("rna.bam")
        .add_reads("rna.bam", color_by="strand", group_by="strand", view_as_pairs=True)
        .add_sequence()
        .add_sites({1050: "m6A"})
        .savefig_all("locus", formats=("png", "svg", "pdf"))
    )'''

    toml_code = '''# locus.toml — run with: igvplot --config locus.toml -o locus.png
region = "chrTest:6,930-7,200"
reference = "data/genome.fa"
theme = "nature"
figsize = [7.2, 4.4]

[layout]
show_grid = true

[[tracks]]
type = "sashimi"
bam_path = "data/sample.bam"

[[tracks]]
type = "coverage"
bam_path = "data/sample.bam"

[[tracks]]
type = "reads"
bam_path = "data/sample.bam"
color_by = "strand"
view_as_pairs = true'''

    cli_code = (
        "igvplot sample.bam chr1:1,000-2,000 -o locus.png \\\n"
        "    --features ann.gff3 -r genome.fa --sashimi --theme nature\n\n"
        "# Batch variant snapshots with VAF:\n"
        "igvplot sample.bam --vcf variants.vcf -r genome.fa --window 100 --vaf"
    )

    install_code = (
        "pip install igvplot                 # BAM/CRAM + GFF3/GTF/GenBank built-in\n"
        "pip install 'igvplot[bigwig]'       # optional pyBigWig"
    )
    body = f"""
<h1 id="overview">Publication-grade IGV tracks in matplotlib</h1>
<p class="lead">Stack aligned BAM/CRAM reads, coverage, isoforms, sashimi arcs, epitranscriptomics, GWAS Manhattan, CNV, and Hi-C onto shared <code>[p, p+1)</code> axes — calibrated to <strong>1:1 Nature double-column scale</strong> (7.2 in &middot; Arial 5–7 pt).</p>

<div class="cta-row">
  <a class="btn btn-primary" href="#quickstart">Quick Start</a>
  <a class="btn" href="gallery.html">All 18 Figures</a>
  <a class="btn" href="reference.html">API &amp; Track Reference</a>
  <button class="btn" type="button" data-copy-ai><span>Copy for AI (.md)</span></button>
</div>

<div class="showcase-box">
  <div class="showcase-tabs" role="tablist" aria-label="Interactive figure showcase">
    {"".join(tabs_html)}
  </div>
  <div class="showcase-stage">
    <img id="showcase-img" src="assets/img/{_esc(first_fn)}" data-full="assets/img/{_esc(first_fn)}"
         alt="{_esc(first_lbl)}" data-zoomable data-caption="{_esc(first_cap)}" fetchpriority="high">
  </div>
  <div class="showcase-bar">
    <span id="showcase-cap">{_esc(first_cap)}</span>
    <code id="showcase-file">examples/{_esc(first_fn)}</code>
  </div>
</div>

<div class="metrics-strip">
  <div class="metric-cell"><div class="metric-val">35+</div><div class="metric-lbl">Built-in tracks</div></div>
  <div class="metric-cell"><div class="metric-val">7.2 in</div><div class="metric-lbl">1:1 Nature width · Arial</div></div>
  <div class="metric-cell"><div class="metric-val">136 ms</div><div class="metric-lbl">Batched Collection SVG</div></div>
  <div class="metric-cell"><div class="metric-val">llms.txt</div><div class="metric-lbl">AI-agent ready</div></div>
</div>

<h2 id="quickstart">Install &amp; Quick Start</h2>
{code_block(install_code)}

<div class="code-tabs" data-group="qs">
  <button class="code-tab active" type="button" data-tab="py">Python (IGV)</button>
  <button class="code-tab" type="button" data-tab="toml">Declarative TOML</button>
  <button class="code-tab" type="button" data-tab="cli">CLI</button>
</div>
<div class="code-panel" data-group="qs" data-tab="py">{code_block(py_code)}</div>
<div class="code-panel" data-group="qs" data-tab="toml" hidden>{code_block(toml_code)}</div>
<div class="code-panel" data-group="qs" data-tab="cli" hidden>{code_block(cli_code)}</div>

<h2 id="ai-agents">For AI Coding Agents</h2>
<p>Give Claude Code, Cursor, Antigravity, or Codex the complete single-file Markdown specification (<a href="llms.txt"><code>llms.txt</code></a>) or click <strong>Copy for AI (.md)</strong> in the header:</p>
{code_block("curl -fsSL https://yech.xyz/igvplot/llms.txt")}
"""
    return body, []


def page_gallery() -> Tuple[str, List[Tuple[str, str]]]:
    cards = []
    for fname, title, cat, featured, desc in GALLERY_META:
        anchor = fname.replace(".png", "")
        cls = "gallery-item featured" if featured else "gallery-item"
        thumb_src = f"assets/img/{fname}" if featured else f"assets/img/thumb/{fname}"
        cards.append(
            f'<figure class="{cls}" id="{_esc(anchor)}" data-cat="{_esc(cat)}">'
            '<div class="gallery-thumb">'
            f'<img src="{_esc(thumb_src)}" data-full="assets/img/{_esc(fname)}" alt="{_esc(title)}" '
            f'data-zoomable data-caption="{_esc(title)} — {_esc(desc)}" loading="lazy">'
            "</div>"
            '<figcaption class="gallery-meta">'
            f'<div class="gallery-title">{_esc(title)}</div>'
            f'<p class="gallery-desc">{_esc(desc)}</p>'
            f'<div class="gallery-cat">{_esc(cat)} &middot; examples/{_esc(fname)}</div>'
            "</figcaption>"
            "</figure>"
        )

    body = f"""
<h1>Visual Gallery (18 Figures)</h1>
<p class="lead">Batch-generated at 1:1 Nature scale and palette-compressed by <code>make docs</code>. Click any figure for full-resolution preview.</p>

<div class="filter-bar" role="tablist" aria-label="Filter gallery by category">
  <button class="filter-btn active" type="button" data-cat="all">All (18)</button>
  <button class="filter-btn" type="button" data-cat="alignment">Alignment</button>
  <button class="filter-btn" type="button" data-cat="epitranscriptomics">Epitranscriptomics</button>
  <button class="filter-btn" type="button" data-cat="multiomics">Multi-Omics &amp; Cancer</button>
  <button class="filter-btn" type="button" data-cat="comparison">Comparison</button>
  <button class="filter-btn" type="button" data-cat="chromatin">Hi-C &amp; Utilities</button>
  <button class="filter-btn" type="button" data-cat="themes">Themes</button>
</div>

<div class="gallery-grid">{"".join(cards)}</div>
"""
    return body, []


def page_reference() -> Tuple[str, List[Tuple[str, str]]]:
    toc = [
        ("alignment", "Alignment & Coverage"),
        ("epitranscriptomics", "Epitranscriptomics"),
        ("multiomics", "Multi-Omics & Cancer"),
        ("chromatin", "Chromatin & Utilities"),
        ("plugins", "Custom Plugins"),
        ("themes", "Themes & Layout"),
        ("cli", "CLI Reference"),
    ]
    theme_cards = []
    for key in ("editorial", "nature", "dark", "minimal"):
        t = THEMES[key]
        swatches = [
            ("facecolor", t.facecolor),
            ("surface", t.surface),
            ("primary", t.primary),
            ("accent", t.accent),
            ("teal", t.teal),
            ("amber", t.amber),
            ("plum", t.plum),
            ("strand_reverse", t.strand_reverse),
        ]
        sw_html = "".join(
            f'<span class="swatch" style="background:{_esc(hex_col)}" title="{_esc(name)}: {_esc(hex_col)}"></span>'
            for name, hex_col in swatches
        )
        theme_cards.append(
            '<div class="theme-card">'
            f'<div class="theme-card-head"><h3>{_esc(t.name)}</h3>'
            f'<code>igvplot/themes/{_esc(key)}.json</code></div>'
            f'<div class="swatch-row">{sw_html}</div>'
            "</div>"
        )

    cmd_single = (
        "igvplot sample.bam chr1:1,000-2,000 -o locus.png \\\n"
        "    --features ann.gff3 -r genome.fa --sashimi --link-mates --view-as-pairs \\\n"
        "    --color-by tag:CB --group-by tag:CB --theme nature"
    )
    cmd_batch = (
        "igvplot sample.bam --vcf variants.vcf -r genome.fa \\\n"
        "    --window 100 --prefix var --sort-by-variant --vaf"
    )

    body = f"""
<h1>Reference</h1>
<p class="lead">All 35+ tracks, JSON themes, <code>LayoutConfig</code>, <code>@register_track</code> plugins, and CLI options on one searchable page (press <code>/</code> to search, or copy <a href="llms.txt"><code>llms.txt</code></a> for AI agents).</p>

<h2 id="alignment">Alignment &amp; Coverage</h2>
<div class="table-wrap"><table>
  <thead><tr><th>Method</th><th>Purpose</th></tr></thead>
  <tbody>
    <tr><td><code>add_reads(...)</code></td><td>IGV pileup with zoom-aware 1-bp mismatch bars, <code>mismatch_colors</code>, indels, spliced blocks, soft clips, mate links, <code>view_as_pairs</code>, <code>color_by</code> (incl. <code>tag:CB</code>), row-isolated <code>group_by</code>.</td></tr>
    <tr><td><code>add_coverage(...)</code></td><td>Stepped gradient coverage from BAM/CRAM, BigWig, or arrays + variant pileup ticks + <code>log=True</code>.</td></tr>
    <tr><td><code>add_coverage_strands(...)</code></td><td>Mirrored sense (+ above) / antisense (&minus; below) RNA-seq coverage.</td></tr>
    <tr><td><code>add_coverage_overlay(...)</code> / <code>add_coverage_diff(...)</code></td><td>Multi-sample overlay or bidirectional differential coverage (<code>A &minus; B</code>).</td></tr>
    <tr><td><code>add_reads_overlay(...)</code></td><td>Overlay raw reads from multiple BAMs on one track.</td></tr>
    <tr><td><code>add_sashimi(...)</code> / <code>add_sashimi_overlay(...)</code> / <code>add_junctions_bed(...)</code></td><td>Splice-junction arcs from BAM, multi-sample comparison, junction BED, or STAR <code>SJ.out.tab</code>.</td></tr>
    <tr><td><code>add_base_composition(...)</code> / <code>add_sequence(...)</code></td><td>Per-base stacked A/C/G/T composition bars and reference sequence strip.</td></tr>
  </tbody>
</table></div>

<h2 id="epitranscriptomics">Epitranscriptomics</h2>
<div class="table-wrap"><table>
  <thead><tr><th>Method</th><th>Purpose</th></tr></thead>
  <tbody>
    <tr><td><code>add_conversion_fraction(...)</code></td><td>Per-base conversion ratio (GLORI A&rarr;G / T&rarr;C or bisulfite C&rarr;T), excluding introns &amp; deletions.</td></tr>
    <tr><td><code>add_base_mods(...)</code> / <code>add_mod_fraction(...)</code></td><td>Strand-aware modification markers and 0–1 stoichiometry bars.</td></tr>
    <tr><td><code>add_variant_fraction(...)</code> / <code>add_motifs(...)</code></td><td>Per-base VAF profile and IUPAC motif scan (e.g. <code>DRACH</code>).</td></tr>
  </tbody>
</table></div>

<h2 id="multiomics">Multi-Omics, GWAS &amp; Cancer</h2>
<div class="table-wrap"><table>
  <thead><tr><th>Method</th><th>Purpose</th></tr></thead>
  <tbody>
    <tr><td><code>add_ideogram(...)</code></td><td>Chromosome G-band ideogram with centromere pinch and viewport box.</td></tr>
    <tr><td><code>add_manhattan(...)</code></td><td>LocusZoom regional association scatter with LD <em>r</em>&sup2;, threshold line, and lead diamond.</td></tr>
    <tr><td><code>add_lollipop(...)</code></td><td>Directional needle plot with automatic 2D collision-aware label staggering.</td></tr>
    <tr><td><code>add_heatmap(...)</code></td><td>Multi-row signal heatmap with compact colorbar.</td></tr>
    <tr><td><code>add_methylation(...)</code></td><td>Single- or multi-sample CpG &beta; scatter + coverage-weighted Gaussian smoothing.</td></tr>
    <tr><td><code>add_cnv(...)</code> / <code>add_baf(...)</code></td><td>Copy-number log2 segments + bin scatter and B-allele frequency (LOH).</td></tr>
    <tr><td><code>add_conservation(...)</code> / <code>add_domains(...)</code></td><td>Bidirectional PhyloP/PhastCons and cCRE/domain capsules with auto inside-or-above labels.</td></tr>
    <tr><td><code>add_transcripts(...)</code></td><td>GENCODE/IGV isoforms (CDS + UTR + intron arrows) from dicts or GTF/GFF3.</td></tr>
  </tbody>
</table></div>

<h2 id="chromatin">Chromatin, Hi-C &amp; Utilities</h2>
<div class="table-wrap"><table>
  <thead><tr><th>Method</th><th>Purpose</th></tr></thead>
  <tbody>
    <tr><td><code>add_hic(...)</code> / <code>add_tads(...)</code></td><td>Hi-C contact heatmap and batched TAD boundary markers.</td></tr>
    <tr><td><code>add_arc(...)</code> / <code>add_bedpe(...)</code></td><td>Interaction/loop arcs from tuples or BEDPE files.</td></tr>
    <tr><td><code>add_features(...)</code> / <code>add_bed_features(...)</code></td><td>SnapGene-flat GenBank/GFF3/GTF (`.gz`-capable) and BED/narrowPeak tracks.</td></tr>
    <tr><td><code>add_gc(...)</code> / <code>add_signal(...)</code> / <code>add_track(fn)</code></td><td>Reference GC%, generic 1-D numpy/pandas signal, or arbitrary matplotlib callback.</td></tr>
    <tr><td><code>add_sites(...)</code> / <code>add_variants(...)</code> / <code>add_highlight_regions(...)</code></td><td>Stacked vertical callout pins (dict or VCF/BED) and background shading.</td></tr>
  </tbody>
</table></div>

<h2 id="plugins">Custom Track Plugins</h2>
{code_block('''import igvplot

@igvplot.register_track("atac_footprints", default_weight=1.1)
def draw_footprints(ax, region, positions, scores):
    ax.stem(positions, scores, basefmt=" ")
    ax.set_yticks([])

igvplot.IGV("chr1:1,000-2,000").add("atac_footprints", positions=[1120, 1450], scores=[2.4, 4.1])''')}

<h2 id="themes">Themes, Layout &amp; Multi-Panel</h2>
<div class="theme-grid">{"".join(theme_cards)}</div>
{code_block('''# Custom JSON themes, LayoutConfig, and multi-panel compose()
igvplot.get_theme("nature").to_json("lab.json")
igvplot.register_theme("lab", "lab.json")
view.set_layout(track_spacing=0.14, show_grid=True, show_coord_header=True)
igvplot.compose([v1, v2], ncols=2, panel_labels=["a", "b"]).savefig_all("fig1", ("png", "svg", "pdf"))''')}

<h2 id="cli">CLI Reference</h2>
{code_block(cmd_single)}
{code_block("igvplot --config locus.toml -o locus.png --theme dark")}
{code_block(cmd_batch)}
"""
    return body, toc


def _write_redirect(filename: str, target: str) -> None:
    (DOCS / filename).write_text(
        f'<!DOCTYPE html><meta charset="utf-8"><meta http-equiv="refresh" content="0; url={target}">'
        f'<link rel="canonical" href="{target}"><a href="{target}">Redirecting…</a>\n',
        encoding="utf-8",
    )


def sync_gallery_images() -> int:
    IMG_OUT.mkdir(parents=True, exist_ok=True)
    THUMB_OUT.mkdir(parents=True, exist_ok=True)
    count = 0
    missing = []
    for fname, *_ in GALLERY_META:
        src = EXAMPLES / fname
        if not src.is_file():
            missing.append(fname)
            continue
        dst = IMG_OUT / fname
        shutil.copy2(src, dst)
        # Generate compact 760px thumbnail for instant gallery grid load
        with Image.open(src) as im:
            rgb = im.convert("RGB")
            if rgb.width > 760:
                nh = max(1, int(round(rgb.height * (760 / rgb.width))))
                rgb = rgb.resize((760, nh), Image.Resampling.LANCZOS)
            pal = rgb.quantize(colors=256, method=Image.Quantize.FASTOCTREE, dither=Image.Dither.NONE)
            pal.save(THUMB_OUT / fname, format="PNG", optimize=True, compress_level=9)
        count += 1
    if missing:
        raise RuntimeError(
            f"Missing gallery PNG(s) in examples/: {missing}. "
            "Run with --with-figures or 'make gallery' first."
        )
    return count


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="Build the igvplot HTML documentation site.")
    parser.add_argument(
        "--with-figures",
        action="store_true",
        help="Run examples/generate_gallery.py --check-readme before building HTML.",
    )
    args = parser.parse_args(argv)

    if args.with_figures:
        subprocess.run(
            [sys.executable, str(EXAMPLES / "generate_gallery.py"), "--check-readme"],
            check=True,
        )

    n_imgs = sync_gallery_images()
    (DOCS / "llms.txt").write_text(build_llms_txt(), encoding="utf-8")
    search_json = json.dumps(build_search_index(), ensure_ascii=False)

    pages = [
        ("index.html", "Overview", "Publication-grade IGV tracks in matplotlib (1:1 Nature scale).", *page_index(), True),
        ("gallery.html", "Visual Gallery", "18 batch-generated genomic visualisations from igvplot.", *page_gallery(), True),
        ("reference.html", "Reference", "All 35+ igvplot tracks, themes, LayoutConfig, plugins, and CLI.", *page_reference(), False),
    ]

    for fname, title, desc, body, toc, wide in pages:
        out_html = render_page(
            filename=fname,
            title=title,
            description=desc,
            body_html=body,
            toc=toc,
            search_index_json=search_json,
            wide=wide,
        )
        (DOCS / fname).write_text(out_html, encoding="utf-8")

    # Backward-compatible redirects for earlier multi-page URLs
    _write_redirect("quickstart.html", "index.html#quickstart")
    _write_redirect("tracks.html", "reference.html#alignment")
    _write_redirect("themes.html", "reference.html#themes")
    _write_redirect("cli.html", "reference.html#cli")

    (DOCS / ".nojekyll").write_text("", encoding="utf-8")
    print(f"built {len(pages)} pages + llms.txt + {n_imgs} figures & thumbnails into docs/")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
