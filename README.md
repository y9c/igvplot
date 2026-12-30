<div align="center">

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/y9c/igvplot/main/docs/logo-dark.svg">
  <source media="(prefers-color-scheme: light)" srcset="https://raw.githubusercontent.com/y9c/igvplot/main/docs/logo.svg">
  <img alt="igvplot — Publication-grade IGV tracks in matplotlib" src="https://raw.githubusercontent.com/y9c/igvplot/main/docs/logo.svg" width="420">
</picture>

<p>
  <strong>IGV-style BAM read pileup, coverage, gene features, sashimi junctions, epitranscriptomics, and Hi-C tracks in matplotlib</strong><br>
  Built on <a href="https://github.com/pysam-developers/pysam">pysam</a> and <a href="https://github.com/Edinburgh-Genome-Foundry/DnaFeaturesViewer">dna_features_viewer</a>.
</p>

<p>
  <a href="https://pypi.org/project/igvplot/"><img src="https://img.shields.io/pypi/v/igvplot?color=4a7db5&label=PyPI" alt="PyPI version"></a>
  <a href="https://pypi.org/project/igvplot/"><img src="https://img.shields.io/pypi/pyversions/igvplot?color=2a9d8f" alt="Python versions"></a>
  <a href="https://github.com/y9c/igvplot/actions/workflows/ci.yml"><img src="https://github.com/y9c/igvplot/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
  <a href="https://github.com/y9c/igvplot/blob/main/LICENSE"><img src="https://img.shields.io/badge/license-MIT-64748b" alt="License: MIT"></a>
  <a href="https://docs.astral.sh/ruff/"><img src="https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/ruff/main/assets/badge/v2.json" alt="Ruff"></a>
</p>

<p>
  <a href="#install">Install</a> ·
  <a href="#quick-start">Quick start</a> ·
  <a href="#gallery">Gallery</a> ·
  <a href="#python-api">Python API</a> ·
  <a href="#command-line">CLI</a> ·
  <a href="#reference">Reference</a> ·
  <a href="https://github.com/y9c/igvplot/blob/main/docs/api.md">API Docs</a> ·
  <a href="https://github.com/y9c/igvplot/blob/main/CHANGELOG.md">Changelog</a>
</p>

</div>

---

**igvplot** stacks aligned reads, per-base coverage, gene annotations, splice junctions, base modifications, Hi-C contact maps, and custom quantitative signals onto **shared, exact `[p, p+1)` genomic axes** — ready for manuscripts, slide decks, and automated QC pipelines without launching a desktop browser.

### Highlights

- **Exact coordinate alignment** — reads, stepped coverage, variant pileup ticks, reference sequence, and site markers line up to the single base on a clean 1-based genomic ruler.
- **Full IGV read detail** — per-base mismatches (including substitution-specific `mismatch_colors` like `A>G` / `T>C`), insertions (`+`), deletions (`−`), spliced exon blocks (CIGAR `N`), soft clips, mate linking, `view_as_pairs`, and strict row-isolated `group_by` clustering with group dividers.
- **Epitranscriptomics ready** — GLORI / bisulfite per-base conversion ratio (`add_conversion_fraction`), strand-aware modification markers (`add_base_mods`), stoichiometry bars (`add_mod_fraction`), VAF (`add_variant_fraction`), and IUPAC motif scans (`DRACH`).
- **Multi-omics, cancer & GWAS** — chromosome ideogram (`add_ideogram`), LocusZoom regional Manhattan with LD colouring (`add_manhattan`), directional lollipop (`add_lollipop`), multi-sample heatmaps (`add_heatmap`), WGBS/Nanopore smoothed methylation (`add_methylation`), CNV log2 segments (`add_cnv`), B-allele frequency / LOH (`add_baf`), differential coverage (`add_coverage_diff`), bidirectional PhyloP conservation (`add_conservation`), editorial cCRE/domain capsules (`add_domains`), per-base A/C/G/T composition (`add_base_composition`), and GENCODE multi-isoform transcripts (`add_transcripts`).
- **Unified design tokens, multi-panel & declarative configs** — harmonised semantic `Theme` presets (`editorial`, `nature`, `dark`, `minimal`/`mono`), side-by-side figure composition (`igvplot.compose([view_a, view_b])`), TOML/JSON declarative recipes (`from_config("locus.toml")` / `igvplot --config locus.toml`), editable TrueType SVG/PDF text, and `.savefig_all(prefix, ("png", "svg", "pdf"))`.
- **Fast & scriptable** — O(window) CIGAR-stepping read extraction (fast on PacBio/ONT long reads), native CRAM & `.gz` support, automatic `chr1` ↔ `1` contig resolution, zero-dependency GFF3/GTF parsing, batch `PatchCollection` / `LineCollection` rendering, 4 kb chunked FASTA caching, fluent Python builder (`IGV`), and a full CLI.

---

## Install

```bash
pip install igvplot
```

Optional extras:

```bash
pip install "igvplot[bigwig]"   # BigWig coverage via pyBigWig (fallback: UCSC bigWigToBedGraph)
```

GFF3 / GTF / GenBank annotations (plain or `.gz`) work out of the box with no extra dependencies.

From source (editable + dev tools):

```bash
git clone https://github.com/y9c/igvplot.git
cd igvplot
pip install -e ".[dev]"
```

Requires Python ≥ 3.9, `pysam`, `matplotlib`, `numpy`, `dna-features-viewer`, and `biopython`.

---

## Quick start

One-call convenience:

```python
import igvplot

view = igvplot.plot_view(
    bam_path="sample.bam",
    region="chr1:1,000-2,000",        # 1-based inclusive
    features="annotation.gb",
    reference="genome.fa",
    sites={1050: "m6A"},
    sashimi=True,
    out_path="locus.png",             # omit out_path and call view.render() to keep Figure
)
```

Or compose tracks fluently with the `IGV` builder (`IGV == GenomeView == AlignmentView`):

```python
from igvplot import IGV

with IGV("chr1:1,000-2,000", reference="genome.fa", dpi=150) as igv:
    (
        igv
        .add_sashimi("rna.bam")
        .add_features("annotation.gb")
        .add_coverage("rna.bam")
        .add_reads(
            "rna.bam",
            color_by="pairOrientation",
            group_by="strand",
            link_mates=True,
            view_as_pairs=True,
            show_soft_clips=True,
        )
        .add_sequence("genome.fa")
        .add_sites({1050: "m6A"})
        .add_base_mods({1050: (1, "m6A")})
        .add_highlight_regions([(1050, 1080)])
        .savefig("locus.png")
    )
```

---

## Gallery

Every figure below is generated reproducibly by [`examples/generate_gallery.py`](https://github.com/y9c/igvplot/blob/main/examples/generate_gallery.py) from the synthetic datasets in [`data/`](https://github.com/y9c/igvplot/tree/main/data).

### Default locus view

Sashimi splice arcs → type-coloured gene features → gradient coverage (+ variant pileup) → paired & spliced reads → colour-coded reference sequence.

![Default locus view](https://raw.githubusercontent.com/y9c/igvplot/main/examples/gallery_hero.png)

### Alignment, base resolution & colouring

**Base-level zoom** — every aligned base rendered as a letter with adaptive font sizing against the reference row, so SNPs, insertions (`+`), and deletions (`−`) read position by position.

![Base-level zoom](https://raw.githubusercontent.com/y9c/igvplot/main/examples/gallery_base_level.png)

Colour and vertically cluster reads by attribute via `color_by` / `group_by` (including single-cell BAM tags such as `tag:CB` and continuous `mapq` colorbars):

| Pair orientation + strand | Read group (isolated bands) | Mapping quality (`MAPQ` colorbar) |
| :---: | :---: | :---: |
| ![Pair orientation](https://raw.githubusercontent.com/y9c/igvplot/main/examples/gallery_color_pair.png) | ![Read group](https://raw.githubusercontent.com/y9c/igvplot/main/examples/gallery_color_readgroup.png) | ![MAPQ colorbar](https://raw.githubusercontent.com/y9c/igvplot/main/examples/gallery_color_mapq.png) |

### Epitranscriptomics (m6A GLORI & m5C bisulfite)

In **GLORI** (a *negative* m6A assay), unmodified A converts to G (reverse-strand T→C), while m6A protects its base. The per-base **conversion** track dips to ~0% exactly at the m6A sites, while converted bases are highlighted in red via `mismatch_colors={"A>G": "#e63946", "T>C": "#e63946"}`:

![m6A GLORI overview](https://raw.githubusercontent.com/y9c/igvplot/main/examples/gallery_basemod.png)

Base-resolution zoom across a spliced forward-gene intron — converted bases read letter-by-letter while protected m6A sites retain their reference base:

![m6A GLORI base-level zoom](https://raw.githubusercontent.com/y9c/igvplot/main/examples/gallery_basemod_zoom.png)

Per-site modification stoichiometry (`add_mod_fraction`) paired with bisulfite C→T conversion reads and structural gene tracks:

![m5C stoichiometry and bisulfite reads](https://raw.githubusercontent.com/y9c/igvplot/main/examples/gallery_epigenetics.png)

### Multi-sample comparison

Overlay coverage (`add_coverage_overlay`), strand-specific sense/antisense coverage (`add_coverage_strands`), comparison sashimi (`add_sashimi_overlay`), and multi-BAM reads (`add_reads_overlay`) with shaded highlight regions:

![Multi-sample coverage overlay](https://raw.githubusercontent.com/y9c/igvplot/main/examples/gallery_overlay.png)

![Multi-sample comparison](https://raw.githubusercontent.com/y9c/igvplot/main/examples/gallery_compare.png)

### Multi-omics, GWAS & multi-isoform transcripts

Chromosome **ideogram** (`add_ideogram`) + **LocusZoom regional Manhattan** with LD $r^2$ colouring (`add_manhattan`) + directional **lollipop** effects (`add_lollipop`) + multi-cell-type **heatmap** (`add_heatmap`) + GENCODE-style **transcript isoforms** (`add_transcripts`), rendered with `theme="nature"`, `panel_label="A"`, and `show_grid=True`:

![Multi-omics and GWAS regional locus view](https://raw.githubusercontent.com/y9c/igvplot/main/examples/gallery_gwas_multiomics.png)

### Cancer epigenome, CNV, conservation & regulatory elements

Copy-number log2 segments (`add_cnv`) + Tumor vs Normal Gaussian-smoothed DNA methylation (`add_methylation`) + bidirectional PhyloP conservation (`add_conservation`) + auto-packed cCRE / domain capsules (`add_domains`) + transcript isoforms:

![Cancer epigenome, CNV, conservation and elements](https://raw.githubusercontent.com/y9c/igvplot/main/examples/gallery_cancer_epigenome.png)

### Multi-panel publication layout (`igvplot.compose`)

Compose multiple independent `GenomeView` panels into one unified figure with automatic `A` / `B` panel labels — here pairing CNV + B-allele frequency (`add_baf`) + differential coverage (`add_coverage_diff`) with splicing and read pileups:

![Multi-panel publication layout](https://raw.githubusercontent.com/y9c/igvplot/main/examples/gallery_multipanel.png)

### Per-base A/C/G/T allele composition

Stacked nucleotide composition bars (`add_base_composition`) aligned to base-resolution reads and the reference row:

![Per-base A/C/G/T allele composition](https://raw.githubusercontent.com/y9c/igvplot/main/examples/gallery_base_composition.png)

### Built-in themes (`editorial` · `nature` · `dark` · `minimal`)

Switch visual language per figure (`GenomeView(..., theme="dark")`), via CLI (`--theme dark`), or globally (`igvplot.set_theme("nature")`):

![Dark theme showcase](https://raw.githubusercontent.com/y9c/igvplot/main/examples/gallery_theme_dark.png)

### Hi-C & chromatin domains

Scale bar + Hi-C contact heatmap + TAD boundaries + gene features + coverage + reads:

![Hi-C multi-track](https://raw.githubusercontent.com/y9c/igvplot/main/examples/gallery_hic.png)

### Variants & utility tracks

Variant-centred view with **variant allele fraction (VAF)** in the title and strand-aware base-modification markers:

![Variant VAF view](https://raw.githubusercontent.com/y9c/igvplot/main/examples/gallery_variants.png)

GC content (`add_gc`), generic numeric signals (`add_signal`), interaction loops (`add_arc` / `add_bedpe`), VCF markers (`add_variants`), and arbitrary custom matplotlib callbacks (`add_track`):

![Utility tracks](https://raw.githubusercontent.com/y9c/igvplot/main/examples/gallery_tracks.png)

---

## Python API

- `plot_view(...)` — one-call convenience wrapper.
- `IGV` / `GenomeView` / `AlignmentView` — fluent builder (`with IGV(...) as igv:`); every `add_*` returns `self`, and call order defines top-to-bottom track order.
- `summary(bam, region, reference)` — region QC statistics (read/depth/mismatch/indel/junction/insert-size metrics).
- `set_font_size(n)` / `apply_theme()` — global typography scaling and theme defaults.

Full signature reference: **[docs/api.md](https://github.com/y9c/igvplot/blob/main/docs/api.md)**.

---

## Command line

Single-locus plot:

```bash
igvplot sample.bam chr1:1,000-2,000 -o locus.png \
    --features annotation.gb -r genome.fa \
    --sites sites.bed --sashimi --link-mates --view-as-pairs \
    --color-by pairOrientation --group-by strand --show-sequence \
    --coverage-strand --variants variants.vcf --gc
```

Single-cell BAM tag colouring and deterministic downsampling:

```bash
igvplot sc.bam chr1:1,000-2,000 -o sc.png \
    --color-by tag:CB --group-by tag:CB --max-reads 120 --sample-seed 42 --log-coverage
```

Declarative TOML / JSON config (no Python script required):

```bash
igvplot --config locus.toml -o locus.png --theme editorial
```

Batch variant snapshots (one centred figure per VCF/BED record, with VAF):

```bash
igvplot sample.bam --vcf variants.vcf -r genome.fa --window 100 \
    --prefix variant --sort-by-variant --vaf
```

---

## Reference

| Category | Options & Methods |
| --- | --- |
| **Region** | `chr1:1,000-2,000` (1-based inclusive), `chr1:1,000` (centred), `(chrom, start, end)` tuple, or `Region`. Preserves contig names with `_`, `.`, `-` (e.g. `NC_000001.11`, `HLA-A`). Internal coords are **0-based, half-open**. |
| **Read colouring** | `color_by`: `strand` · `firstOfPairStrand` · `pairOrientation` · `readgroup` · `mapq` · `insert`/`tlen` · `unexpectedPair` · `proper` · `mate` · `basemod` · `tag:NAME` (e.g. `tag:CB`) · `none`. |
| **Grouping & sorting** | `group_by`: `none` · `strand` · `readgroup` · `proper` · `mate` · `firstOfPairStrand` · `pairOrientation` · `insert` · `tag:NAME`. `sort_by`: `start` · `strand` · `mapq` · `insert` · `mate_start` · `name` · `base`. |
| **Read display** | `display_mode`: `expanded` · `squished` · `full`; `show_all_bases`, `show_soft_clips`, `link_mates`, `view_as_pairs`, `mismatch_colors`, `highlight`, `sample_seed`. |
| **Tracks** | `.add_ideogram` · `.add_manhattan` · `.add_lollipop` · `.add_heatmap` · `.add_methylation` · `.add_cnv` · `.add_baf` · `.add_coverage_diff` · `.add_conservation` · `.add_domains` · `.add_base_composition` · `.add_transcripts` · `.add_reads` · `.add_reads_overlay` · `.add_coverage` · `.add_coverage_strands` · `.add_coverage_overlay` · `.add_sashimi` · `.add_sashimi_overlay` · `.add_junctions_bed` (BED or STAR `SJ.out.tab`) · `.add_bedpe` · `.add_signal` · `.add_gc` · `.add_variants` · `.add_variant_fraction` · `.add_conversion_fraction` · `.add_mod_fraction` · `.add_motifs` · `.add_arc` · `.add_track` · `.add_features` · `.add_sequence` · `.add_bed_features` · `.add_hic` · `.add_tads` · `.add_scale_bar` · `.add_sites` · `.add_base_mods` · `.add_highlight_regions` · `.add_blank` |
| **QC stats** | `igvplot.summary(bam, region, reference)` → read count, mean/max depth, mismatch/indel/junction counts, insert-size mean & median. |
| **Styling & themes** | `Theme` / `set_theme("editorial" \| "nature" \| "dark" \| "minimal")` / `--theme`; `panel_label`, `show_grid`, `track_spacing`, `set_font_size(n)` / `--fontSize n`, `set_title`, `set_legend`, `figsize`, `dpi`. |

---

## Development & Links

- **Repository**: [github.com/y9c/igvplot](https://github.com/y9c/igvplot)
- **PyPI**: [pypi.org/project/igvplot](https://pypi.org/project/igvplot/)
- **Issues & Bug Reports**: [github.com/y9c/igvplot/issues](https://github.com/y9c/igvplot/issues)
- **Releases**: [github.com/y9c/igvplot/releases](https://github.com/y9c/igvplot/releases)
- **Documentation**: [API Reference](https://github.com/y9c/igvplot/blob/main/docs/api.md) · [Changelog](https://github.com/y9c/igvplot/blob/main/CHANGELOG.md) · [Contributing](https://github.com/y9c/igvplot/blob/main/CONTRIBUTING.md)

```bash
make test      # pytest (warnings-as-errors)
make lint      # ruff check
make gallery   # regenerate all README gallery images
make build     # build wheel + sdist
```

### Releases

```bash
python scripts/bump_version.py --minor --tag   # bump version, commit, and tag v0.1.0
git push && git push --tags                    # triggers GitHub Release + PyPI publish
```

MIT License — see [LICENSE](https://github.com/y9c/igvplot/blob/main/LICENSE).
