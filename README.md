<div align="center">

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/y9c/igvplot/main/docs/logo-dark.svg">
  <source media="(prefers-color-scheme: light)" srcset="https://raw.githubusercontent.com/y9c/igvplot/main/docs/logo.svg">
  <img alt="igvplot" src="https://raw.githubusercontent.com/y9c/igvplot/main/docs/logo.svg" width="320">
</picture>

<p><strong>Publication-grade IGV tracks in matplotlib</strong> — 1:1 Nature double-column scale (7.2 in · Arial 5–7 pt).</p>

<p>
  <a href="https://pypi.org/project/igvplot/"><img src="https://img.shields.io/pypi/v/igvplot?color=3366a0&label=PyPI" alt="PyPI"></a>
  <a href="https://pypi.org/project/igvplot/"><img src="https://img.shields.io/pypi/pyversions/igvplot?color=1d9a8a" alt="Python"></a>
  <a href="https://github.com/y9c/igvplot/actions/workflows/ci.yml"><img src="https://github.com/y9c/igvplot/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
  <a href="https://github.com/y9c/igvplot/blob/main/LICENSE"><img src="https://img.shields.io/badge/license-MIT-64748b" alt="MIT"></a>
</p>

<p>
  <a href="https://yech.xyz/igvplot/"><strong>Docs</strong></a> ·
  <a href="https://yech.xyz/igvplot/gallery.html"><strong>Gallery (18 Figures)</strong></a> ·
  <a href="https://yech.xyz/igvplot/reference.html">Reference</a> ·
  <a href="https://yech.xyz/igvplot/llms.txt"><strong>AI Agent Guide (llms.txt)</strong></a> ·
  <a href="https://github.com/y9c/igvplot/blob/main/CHANGELOG.md">Changelog</a>
</p>

</div>

![m6A GLORI epitranscriptomic view](https://raw.githubusercontent.com/y9c/igvplot/main/examples/gallery_basemod.png)

## Install

```bash
pip install igvplot                 # Python >= 3.9 (BAM/CRAM, GFF3/GTF/GenBank built-in)
pip install "igvplot[bigwig]"       # optional pyBigWig support
```

## Quick start

```python
from igvplot import IGV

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
    )
```

One-call shortcut: `igvplot.plot_view(bam_path="sample.bam", region="chr1:1,000-2,000", features="ann.gb", reference="ref.fa", sashimi=True, out_path="locus.png")`.

CLI & declarative TOML/JSON:

```bash
igvplot sample.bam chr1:1,000-2,000 -o locus.png --features ann.gff3 -r ref.fa --sashimi
igvplot --config locus.toml -o locus.png --theme dark
```

## Showcase

| Multi-omics & GWAS (`theme="nature"`) | Cancer epigenome, CNV & cCREs |
| :---: | :---: |
| ![GWAS](https://raw.githubusercontent.com/y9c/igvplot/main/examples/gallery_gwas_multiomics.png) | ![Cancer](https://raw.githubusercontent.com/y9c/igvplot/main/examples/gallery_cancer_epigenome.png) |

| Default locus (sashimi + reads) | Multi-panel `compose()` layout |
| :---: | :---: |
| ![Hero](https://raw.githubusercontent.com/y9c/igvplot/main/examples/gallery_hero.png) | ![MultiPanel](https://raw.githubusercontent.com/y9c/igvplot/main/examples/gallery_multipanel.png) |

| Dark theme (`theme="dark"`) | Hi-C contact map & TADs |
| :---: | :---: |
| ![Dark](https://raw.githubusercontent.com/y9c/igvplot/main/examples/gallery_theme_dark.png) | ![Hi-C](https://raw.githubusercontent.com/y9c/igvplot/main/examples/gallery_hic.png) |

Browse all 18 batch-generated figures in the **[Interactive Gallery](https://yech.xyz/igvplot/gallery.html)**.

## Tracks & Features

| Domain | Methods |
| --- | --- |
| **Alignment** | `add_reads`, `add_reads_overlay`, `add_coverage`, `add_coverage_strands`, `add_coverage_overlay`, `add_coverage_diff`, `add_sashimi`, `add_sashimi_overlay`, `add_junctions_bed` (BED / STAR `SJ.out.tab`), `add_base_composition`, `add_sequence` |
| **Epitranscriptomics** | `add_conversion_fraction`, `add_base_mods`, `add_mod_fraction`, `add_variant_fraction`, `add_motifs` (IUPAC `DRACH`) |
| **Multi-omics & Cancer** | `add_ideogram`, `add_manhattan`, `add_lollipop`, `add_heatmap`, `add_methylation`, `add_cnv`, `add_baf`, `add_conservation`, `add_domains`, `add_transcripts` |
| **Chromatin & Utilities** | `add_hic`, `add_tads`, `add_arc`, `add_bedpe`, `add_features` (GenBank/GFF3/GTF), `add_bed_features`, `add_gc`, `add_signal`, `add_sites`, `add_variants`, `add_highlight_regions`, `add_scale_bar`, `add_track` |
| **Extensibility & Export** | `@register_track`, JSON `Theme` presets (`editorial`, `nature`, `dark`, `minimal`), `LayoutConfig`, `compose()`, `from_config()`, editable SVG/PDF (`savefig_all`), `summary()` |

## For AI Agents

Give your coding agent (Claude Code, Cursor, Antigravity, Codex) the single-file Markdown guide:

```bash
curl -fsSL https://yech.xyz/igvplot/llms.txt
```

Or click **Copy for AI (.md)** in the header of [yech.xyz/igvplot](https://yech.xyz/igvplot/).

---

MIT License · [Docs](https://yech.xyz/igvplot/) · [PyPI](https://pypi.org/project/igvplot/) · [GitHub](https://github.com/y9c/igvplot)
