#!/usr/bin/env python3
"""Generate the example images used in README.md.

Each call below renders one figure from the synthetic data in ``data/`` and
writes it to ``examples/``. Run from the repo root::

    python examples/generate_gallery.py

The output images are referenced by ``README.md`` as a visual gallery.
"""
from __future__ import annotations

import argparse
import os
import re
import sys

import matplotlib

matplotlib.use("Agg")  # headless

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, REPO)

import numpy as np  # noqa: E402

import igvplot  # noqa: E402
from igvplot import GenomeView, Region  # noqa: E402

DATA = os.path.join(REPO, "data")
BAM = os.path.join(DATA, "sample.bam")
REF = os.path.join(DATA, "genome.fa")
GB = os.path.join(DATA, "annotation.gb")
SITES = os.path.join(DATA, "sites.bed")
BASEMOD = os.path.join(DATA, "basemods.bed")
VCF = os.path.join(DATA, "variants.vcf")

# m6A GLORI synthetic data (two genes on opposite strands)
M6A_BAM = os.path.join(DATA, "m6a", "m6a_reads.bam")
M6A_REF = os.path.join(DATA, "m6a", "m6a_genome.fa")
M6A_GB = os.path.join(DATA, "m6a", "m6a_annotation.gb")

# m6A sites: forward gene (A, +) and reverse gene (T, -)
M6A_SITES = {
    250: "m6A", 350: "m6A", 550: "m6A", 650: "m6A",   # forward gene (A→G)
    800: "m6A", 850: "m6A", 1020: "m6A", 1070: "m6A",  # reverse gene (T→C)
}

HERO_REGION = "chrTest:6,930-7,200"

# show structural gene features only (drops the tiny point 'variation' features,
# which are still annotatable via the dedicated site-marker track)
STRUCTURAL = {"gene", "CDS", "mRNA", "exon", "transcript", "protein", "repeat_region"}

HIGH = "#ffe0a3"
HIGH2 = "#a8d8c8"


def _optimize_png(path: str, max_width: int = 1320) -> None:
    """Losslessly/palette-compress a matplotlib PNG for fast web & PyPI loads."""
    from PIL import Image

    with Image.open(path) as img:
        im = img.convert("RGBA")
        if im.width > max_width:
            new_h = max(1, int(round(im.height * (max_width / im.width))))
            im = im.resize((max_width, new_h), Image.Resampling.LANCZOS)
        # Flatten onto the image's own corner background (opaque) for compact
        # 256-colour indexed PNG without dithering noise on flat vector shapes.
        bg_px = im.getpixel((0, 0))
        rgb = Image.new("RGB", im.size, bg_px[:3])
        rgb.paste(im, mask=im.split()[3])
        pal = rgb.quantize(
            colors=256,
            method=Image.Quantize.FASTOCTREE,
            dither=Image.Dither.NONE,
        )
        pal.save(path, format="PNG", optimize=True, compress_level=9)


def save(view, name, dpi=200):
    out = os.path.join(HERE, name)
    view.savefig(out, dpi=dpi)
    _optimize_png(out)
    return out


def hero():
    """The default view: sashimi + feature + coverage + reads + sequence + sites."""
    view = igvplot.plot_view(
        bam_path=BAM,
        region=HERO_REGION,
        features=GB,
        reference=REF,
        sites={7000: "C>T", 7010: "A>G", 7020: "Δ3bp", 7030: "+CC"},
        sashimi=True,
        link_mates=True,
        view_as_pairs=True,
        color_by="strand",
        show_sequence=True,
        min_feature_length=3,
        figsize=(7.2, 4.4),
    )
    save(view, "gallery_hero.png")
def base_level():
    """Zoomed base-resolution: every read base + colour-coded reference row."""
    view = igvplot.plot_view(
        bam_path=BAM,
        region="chrTest:6,995-7,030",
        reference=REF,
        sites={7000: "C>T", 7010: "A>G", 7020: "Δ3bp"},
        show_all_bases=True,
        show_sequence=True,
        color_by="strand",
        max_reads=70,
        figsize=(7.2, 3.6),
    )
    save(view, "gallery_base_level.png")


def color_pair():
    view = igvplot.plot_view(
        bam_path=BAM,
        region=HERO_REGION,
        reference=REF,
        features=GB,
        color_by="pairOrientation",
        group_by="strand",
        link_mates=True,
        view_as_pairs=True,
        show_soft_clips=True,
        min_feature_length=3,
        figsize=(7.2, 3.6),
    )
    save(view, "gallery_color_pair.png")


def color_readgroup():
    view = igvplot.plot_view(
        bam_path=BAM,
        region=HERO_REGION,
        reference=REF,
        features=GB,
        color_by="readgroup",
        group_by="readgroup",
        min_feature_length=3,
        figsize=(7.2, 3.6),
    )
    save(view, "gallery_color_readgroup.png")


def color_mapq():
    view = igvplot.plot_view(
        bam_path=BAM,
        region=HERO_REGION,
        reference=REF,
        color_by="mapq",
        colormap="Blues",
        group_by="strand",
        figsize=(7.2, 3.6),
    )
    save(view, "gallery_color_mapq.png")


def basemod():
    """Rich 8-track m6A GLORI epitranscriptomics hero figure:
    ideogram + sashimi + strand coverage + GLORI conversion + m6A lollipop
    + DRACH motif + paired/spliced reads + opposite-strand genes + sequence."""
    t_ed = igvplot.get_theme("editorial")
    m6a_lollipop = {
        250: (0.92, "92%", t_ed.accent),
        350: (0.88, "88%", t_ed.accent),
        550: (0.85, "85%", t_ed.accent),
        650: (0.90, "90%", t_ed.accent),
        800: (-0.86, "86%", t_ed.primary),
        850: (-0.91, "91%", t_ed.primary),
        1020: (-0.84, "84%", t_ed.primary),
        1070: (-0.89, "89%", t_ed.primary),
    }
    view = (
        GenomeView(
            region="chrM6A:150-1150",
            reference=M6A_REF,
            figsize=(7.2, 5.8),
            title="m6A GLORI — Multi-Track Epitranscriptomic Locus View",
        )
        .add_ideogram(chrom_length=12000, weight=0.45)
        .add_blank(weight=0.28)
        .add_sashimi(M6A_BAM, weight=1.0)
        .add_coverage_strands(M6A_BAM, ylabel="strand cov", weight=1.1)
        .add_conversion_fraction(M6A_BAM, reference=M6A_REF, label="A→G / T→C", weight=1.0)
        .add_lollipop(m6a_lollipop, ylabel="m6A level", weight=1.15)
        .add_motifs("DRACH", reference=M6A_REF, label="DRACH", weight=0.42)
        .add_reads(
            M6A_BAM,
            reference=M6A_REF,
            color_by="strand",
            group_by="strand",
            max_reads=110,
            show_all_bases=False,
            base_fontsize=5.5,
            weight=4.6,
            link_mates=True,
            view_as_pairs=True,
            sample_seed=7,
            mismatch_colors={"A>G": "#e04f5f", "T>C": "#e04f5f"},
        )
        .add_features(M6A_GB, min_feature_length=3, weight=0.85)
        .add_sequence(M6A_REF, weight=0.35)
        .add_sites(M6A_SITES)
    )
    save(view, "gallery_basemod.png")


def basemod_zoom():
    """Base-resolution zoom spanning the forward-gene intron.

    Every read base is drawn, so the A→G conversions (red) are readable
    letter-by-letter while the m6A sites (chrM6A:350, 550) keep their A and are
    left grey — the protected signal. Reads that span the intron (CIGAR ``N``)
    are drawn as separate exon blocks so the splice junction is visible.
    """
    view = (
        GenomeView(
            region="chrM6A:350-550",
            reference=M6A_REF,
            figsize=(7.2, 3.6),
            title="Zoom — A→G conversions & splice junction (chrM6A:350-550)",
        )
        .add_reads(M6A_BAM, reference=M6A_REF, color_by="strand", group_by="strand",
                   max_reads=45, show_all_bases=True, base_fontsize=5.5, weight=5.5,
                   link_mates=True, view_as_pairs=True, sample_seed=7,
                   mismatch_colors={"A>G": "#e63946", "T>C": "#e63946"})
        .add_features(M6A_GB, min_feature_length=3)
        .add_sequence(M6A_REF)
        .add_sites({350: "m6A", 550: "m6A"})
    )
    save(view, "gallery_basemod_zoom.png")


def overlay():
    """Multi-sample coverage overlay + shaded highlight regions."""
    view = GenomeView(region=HERO_REGION, reference=REF, figsize=(7.2, 3.6))
    view.add_coverage_overlay(
        [(BAM, "#4C86C6", "replicate A"), (BAM, "#E8883A", "replicate B")]
    )
    view.add_highlight_regions([(6960, 6990, HIGH, 0.35), (7040, 7070, HIGH2, 0.35)])
    view.add_reads(BAM, reference=REF, color_by="strand", max_reads=80)
    view.add_features(GB, min_feature_length=3)
    save(view, "gallery_overlay.png")


def hic():
    """pyGenomeTracks-style multi-track: scale + Hi-C + TAD + genes + reads."""
    region = Region.from_any(HERO_REGION)

    def make_hic(region, n_bins=48, tads=((6950, 7060), (7060, 7160), (7160, 7230))):
        edges = np.linspace(region.start, region.end, n_bins + 1)
        centers = (edges[:-1] + edges[1:]) / 2

        def tad_of(x):
            for i, (a, b) in enumerate(tads):
                if a <= x < b:
                    return i
            return 0

        mat = np.zeros((n_bins, n_bins))
        rng = np.random.default_rng(3)
        for i in range(n_bins):
            for j in range(n_bins):
                dist = abs(i - j)
                decay = np.exp(-dist / 6.0)
                same = 1.0 if tad_of(centers[i]) == tad_of(centers[j]) else 0.12
                mat[i, j] = decay * (8.0 * same) + rng.uniform(0, 0.4)
        return mat

    gv = GenomeView(region=HERO_REGION, figsize=(7.2, 4.6), dpi=220)
    gv.add_scale_bar(window_bp=100)
    gv.add_hic(make_hic(region), cmap="Reds")
    gv.add_tads([7060, 7160])
    gv.add_features(GB, min_feature_length=3)
    gv.add_coverage(BAM, reference=REF)
    gv.add_reads(BAM, reference=REF, color_by="readgroup", group_by="pairOrientation")
    save(gv, "gallery_hic.png")


def compare():
    """Multi-sample comparison: strand coverage + sashimi overlay + reads overlay."""
    view = (
        GenomeView(region=HERO_REGION, reference=REF, figsize=(7.2, 4.4))
        .add_coverage_strands(BAM, weight=1.6)
        .add_sashimi_overlay([(BAM, "#e63946", "isoform1"), (BAM, "#457b9d", "isoform2")], weight=1.6)
        .add_reads_overlay(
            [(BAM, "#4c86c6", "replicate A"), (BAM, "#e8883a", "replicate B")],
            max_reads=50,
            weight=3.0,
        )
        .add_features(GB, min_feature_length=3)
    )
    save(view, "gallery_compare.png")


def new_tracks():
    """Signal, GC-content, interaction arcs, variants and a custom track."""
    region = Region.from_any(HERO_REGION)
    n = region.length
    gv = (
        GenomeView(region=HERO_REGION, reference=REF, figsize=(7.2, 4.8))
        .add_gc(window=60, weight=0.9)
        .add_signal((np.sin(np.linspace(0, 6, n)) * 0.5 + 0.5) * 9, ylabel="motif score", color="#9b5de5", weight=1.0)
        .add_arc([(6930, 7060, 3.0), (6970, 7140, 2.0), (7060, 7200, 1.0)], label="loop", weight=1.8)
        .add_variants(VCF)
        .add_coverage(BAM, reference=REF)
        .add_reads(BAM, reference=REF, color_by="readgroup", group_by="pairOrientation", max_reads=40)
        .add_features(GB, min_feature_length=3)
    )
    save(gv, "gallery_tracks.png")


def epi():
    """Per-base m5C stoichiometry with bisulfite C→T mutations."""
    M5C_BAM = os.path.join(REPO, "data", "m5c", "m5c_reads.bam")
    M5C_REF = os.path.join(REPO, "data", "m5c", "m5c_genome.fa")
    M5C_GB = os.path.join(REPO, "data", "m5c", "m5c_annotation.gb")
    gv = (
        GenomeView(region="chrM5C:120-380", reference=M5C_REF, figsize=(7.2, 4.2))
        .add_mod_fraction(
            {150: (1, "m5C", 0.90), 250: (1, "m5C", 0.75), 350: (1, "m5C", 0.60)},
            label="m5C %",
            weight=1.0,
        )
        .add_reads(M5C_BAM, reference=M5C_REF, color_by="strand", max_reads=80)
        .add_features(M5C_GB, min_feature_length=3)
        .add_sites({150: "m5C", 250: "m5C", 350: "m5C"})
    )
    save(gv, "gallery_epigenetics.png")


def variants():
    """A single variant-centred plot with the variant allele fraction in the title."""
    vaf, depth, alt = igvplot.variant_allele_fraction(BAM, "chrTest", 7000, reference=REF)
    view = igvplot.plot_view(
        bam_path=BAM,
        region="chrTest:6,930-7,100",
        reference=REF,
        features=GB,
        sites={7000: "C>T"},
        color_by="strand",
        show_sequence=True,
        show_all_bases=False,
        basemod={7000: (1, "m6A"), 7010: (-1, "m5C")},
        min_feature_length=3,
        figsize=(7.2, 3.8),
    )
    view.set_title(f"chrTest:7001 C>T    VAF={vaf:.2f} ({alt}/{depth})")
    save(view, "gallery_variants.png")


def gwas_multiomics():
    """Showcase new v0.2 tracks: ideogram, regional Manhattan (LD), lollipop,
    multi-sample heatmap, and GENCODE-style multi-isoform transcripts."""
    rng = np.random.default_rng(11)
    positions = np.arange(6935, 7198, 4)
    lead_pos = 7000
    dist = np.abs(positions - lead_pos)
    ld = np.clip(np.exp(-dist / 42.0) + rng.normal(0, 0.06, size=positions.size), 0.02, 1.0)
    mlogp = np.clip(1.0 + 9.2 * (ld ** 1.6) + rng.normal(0, 0.55, size=positions.size), 0.3, 12.0)
    lead_idx = int(np.argmin(dist))
    ld[lead_idx] = 1.0
    mlogp[lead_idx] = 11.4

    # 6 cell-type epigenomic signal heatmap (peaks aligned around 6960 & 7060)
    n_bins = 60
    bx = np.linspace(6930, 7200, n_bins)
    cell_types = ["CD4 T", "CD8 T", "B cell", "Monocyte", "NK cell", "Dendritic"]
    mat = np.zeros((len(cell_types), n_bins))
    peaks = [(6965, 18), (7005, 12), (7075, 22), (7155, 16)]
    weights = [
        [0.9, 1.0, 0.3, 0.2],
        [0.8, 0.9, 0.4, 0.2],
        [0.2, 0.4, 1.0, 0.8],
        [0.3, 0.2, 0.6, 1.0],
        [0.7, 0.8, 0.2, 0.3],
        [0.2, 0.3, 0.9, 0.9],
    ]
    for ri, w in enumerate(weights):
        for (mu, sd), amp in zip(peaks, w):
            mat[ri] += amp * 8.0 * np.exp(-0.5 * ((bx - mu) / sd) ** 2)
        mat[ri] += rng.uniform(0.1, 0.6, size=n_bins)

    t_nat = igvplot.get_theme("nature")
    transcripts = [
        {
            "name": "GENE-201 (canonical)",
            "strand": 1,
            "exons": [(6932, 6975), (7060, 7115), (7145, 7198)],
            "cds": (6948, 7180),
        },
        {
            "name": "GENE-202 (exon-skip)",
            "strand": 1,
            "exons": [(6932, 6975), (7145, 7198)],
            "cds": (6948, 7180),
            "color": t_nat.teal,
        },
        {
            "name": "GENE-AS1 (antisense)",
            "strand": -1,
            "exons": [(6955, 7010), (7085, 7165)],
            "cds": None,
            "color": t_nat.plum,
        },
    ]

    gv = (
        GenomeView(
            region=HERO_REGION,
            reference=REF,
            theme="nature",
            panel_label="a",
            show_grid=True,
            figsize=(7.2, 5.2),
            title="Multi-omics & GWAS Regional Locus View",
        )
        .add_ideogram(chrom_length=20000)
        .add_manhattan(
            positions,
            mlogp,
            ld=ld,
            threshold=7.3,
            lead_pos=lead_pos,
            lead_label="rs7001 (lead)",
            weight=2.0,
        )
        .add_lollipop(
            {
                6962: (0.78, "H3K27ac", t_nat.teal),
                7000: (0.94, "eQTL", t_nat.accent),
                7020: (-0.65, "Δ3bp", t_nat.primary),
                7078: (0.58, "m6A", t_nat.accent),
                7152: (-0.42, "m5C", t_nat.plum),
            },
            ylabel="effect",
            weight=1.4,
        )
        .add_heatmap(mat, row_labels=cell_types, weight=2.2)
        .add_transcripts(transcripts, weight=1.5)
    )
    save(gv, "gallery_gwas_multiomics.png")


def base_composition():
    """Per-base A/C/G/T stacked composition bar track aligned with reads."""
    gv = (
        GenomeView(
            region="chrTest:6,988-7,038",
            reference=REF,
            figsize=(7.2, 3.8),
            title="Per-base A/C/G/T Allele Composition & Pileup",
        )
        .add_base_composition(BAM, ylabel="ACGT %", weight=1.5)
        .add_reads(BAM, reference=REF, max_reads=55, show_all_bases=True, weight=4.0)
        .add_sequence(REF)
        .add_sites({7000: "C>A", 7010: "A>G", 7020: "Δ3bp"})
    )
    save(gv, "gallery_base_composition.png")


def theme_dark():
    """Dark theme showcase (theme='dark') with ideogram, sashimi, transcripts,
    coverage, and paired reads."""
    transcripts = [
        {
            "name": "GENE-201",
            "strand": 1,
            "exons": [(6932, 6970), (7060, 7090), (7140, 7198)],
            "cds": (6945, 7180),
        },
        {
            "name": "GENE-202",
            "strand": 1,
            "exons": [(6932, 6970), (7140, 7198)],
            "cds": (6945, 7180),
            "color": "#2dd4bf",
        },
    ]
    gv = (
        GenomeView(
            region=HERO_REGION,
            reference=REF,
            theme="dark",
            figsize=(7.2, 4.5),
            title="igvplot — Dark Theme (theme='dark')",
        )
        .add_ideogram(chrom_length=20000)
        .add_sashimi(BAM, weight=1.2)
        .add_transcripts(transcripts, weight=1.2)
        .add_coverage(BAM, reference=REF, weight=1.2)
        .add_reads(
            BAM,
            reference=REF,
            color_by="readgroup",
            group_by="readgroup",
            max_reads=90,
            sample_seed=7,
            weight=3.8,
        )
        .add_sequence(REF)
        .add_sites({7000: "C>A", 7010: "A>G", 7020: "Δ3bp"})
    )
    save(gv, "gallery_theme_dark.png")


def cancer_epigenome():
    """Showcase methylation (Tumor vs Normal), CNV log2 segments, PhyloP
    bidirectional conservation, and cis-regulatory element capsules."""
    rng = np.random.default_rng(23)
    region = Region.from_any(HERO_REGION)
    cpg_pos = np.arange(6934, 7198, 4)
    beta_norm = np.clip(
        0.84 - 0.72 * np.exp(-0.5 * ((cpg_pos - 7015) / 26.0) ** 2)
        + rng.normal(0, 0.045, cpg_pos.size),
        0.02, 0.98,
    )
    beta_tum = np.clip(
        0.38 + 0.48 * np.exp(-0.5 * ((cpg_pos - 7015) / 30.0) ** 2)
        - 0.22 * np.exp(-0.5 * ((cpg_pos - 7135) / 22.0) ** 2)
        + rng.normal(0, 0.055, cpg_pos.size),
        0.02, 0.98,
    )
    cov = rng.integers(15, 65, size=cpg_pos.size)

    bin_pos = np.arange(6932, 7199, 2)
    bin_val = np.where(
        bin_pos < 7025, 0.78, np.where(bin_pos < 7115, -0.62, 0.04)
    ) + rng.normal(0, 0.14, bin_pos.size)

    x_rel = np.linspace(0, 1, region.length)
    phylop = (
        3.6 * np.exp(-0.5 * ((x_rel - 0.15) / 0.06) ** 2)
        + 4.4 * np.exp(-0.5 * ((x_rel - 0.56) / 0.07) ** 2)
        + 3.2 * np.exp(-0.5 * ((x_rel - 0.86) / 0.06) ** 2)
        - 2.4 * np.exp(-0.5 * ((x_rel - 0.34) / 0.05) ** 2)
        - 1.9 * np.exp(-0.5 * ((x_rel - 0.72) / 0.04) ** 2)
        + rng.normal(0, 0.22, region.length)
    )

    t_ed = igvplot.get_theme("editorial")
    domains = [
        (6942, 7002, "Promoter (H3K4me3)", t_ed.teal),
        (6985, 7038, "CTCF", t_ed.amber),
        (7055, 7128, "Enhancer (H3K27ac)", t_ed.plum),
        (7148, 7194, "PolyA / 3'UTR", t_ed.accent),
    ]
    transcripts = [
        {
            "name": "ONCO-201",
            "strand": 1,
            "exons": [(6932, 6975), (7060, 7115), (7145, 7198)],
            "cds": (6948, 7180),
        },
        {
            "name": "ONCO-202",
            "strand": 1,
            "exons": [(6932, 6975), (7145, 7198)],
            "cds": (6948, 7180),
            "color": t_ed.teal,
        },
    ]

    gv = (
        GenomeView(
            region=HERO_REGION,
            reference=REF,
            theme="editorial",
            panel_label="b",
            show_grid=True,
            figsize=(7.2, 5.2),
            title="Tumor vs Normal — CNV, DNA Methylation, Conservation & Elements",
        )
        .add_ideogram(chrom_length=20000)
        .add_cnv(
            segments=[(6930, 7025, 0.78), (7025, 7115, -0.62), (7115, 7200, 0.04)],
            bin_positions=bin_pos,
            bin_values=bin_val,
            weight=1.5,
        )
        .add_methylation(
            series=[
                {"positions": cpg_pos, "beta": beta_norm, "coverage": cov, "label": "Normal", "color": t_ed.primary},
                {"positions": cpg_pos, "beta": beta_tum, "coverage": cov, "label": "Tumor", "color": t_ed.accent},
            ],
            ylabel="CpG β",
            weight=1.7,
        )
        .add_conservation(phylop, ylabel="PhyloP", weight=1.3)
        .add_domains(domains, ylabel="cCREs", weight=1.0)
        .add_transcripts(transcripts, weight=1.3)
    )
    save(gv, "gallery_cancer_epigenome.png")


def multipanel():
    """Side-by-side multi-panel figure composed via igvplot.compose():
    Panel a (CNV + BAF LOH + Differential coverage) vs Panel b (Reads + Splicing)."""
    rng = np.random.default_rng(31)
    region = Region.from_any(HERO_REGION)
    t_ed = igvplot.get_theme("editorial")

    baf_pos = np.arange(6934, 7198, 4)
    baf_vals = np.where(
        (baf_pos >= 7025) & (baf_pos < 7115),
        np.where(rng.random(baf_pos.size) > 0.5, 0.86, 0.14) + rng.normal(0, 0.04, baf_pos.size),
        0.5 + rng.normal(0, 0.055, baf_pos.size),
    )
    depths_a = 45.0 + 38.0 * np.exp(-0.5 * ((np.arange(region.length) - 70) / 25.0) ** 2)
    depths_b = 45.0 + 35.0 * np.exp(-0.5 * ((np.arange(region.length) - 185) / 28.0) ** 2)

    tx = [
        {"name": "GENE-201", "strand": 1, "exons": [(6932, 6975), (7060, 7115), (7145, 7198)], "cds": (6948, 7180)},
        {"name": "GENE-202", "strand": 1, "exons": [(6932, 6975), (7145, 7198)], "cds": (6948, 7180), "color": t_ed.teal},
    ]

    v1 = (
        GenomeView(region=HERO_REGION, reference=REF, show_grid=True, show_coord_header=True)
        .add_cnv(segments=[(6930, 7025, 0.65), (7025, 7115, -0.58), (7115, 7200, 0.02)], weight=1.4)
        .add_baf(baf_pos, np.clip(baf_vals, 0.02, 0.98), weight=1.3)
        .add_coverage_diff(depths_a=depths_a, depths_b=depths_b, labels=("Treated", "Control"), weight=1.4)
        .add_transcripts(tx, weight=1.2)
    )
    v2 = (
        GenomeView(region=HERO_REGION, reference=REF, show_grid=True, show_coord_header=True)
        .add_sashimi(BAM, weight=1.2)
        .add_coverage(BAM, reference=REF, weight=1.3)
        .add_reads(BAM, reference=REF, color_by="strand", max_reads=65, sample_seed=7, weight=3.2)
        .add_transcripts(tx, weight=1.2)
    )
    mp = igvplot.compose([v1, v2], ncols=2, figsize=(9.6, 4.2), theme="editorial", panel_labels=["a", "b"])
    out = os.path.join(HERE, "gallery_multipanel.png")
    mp.savefig(out, dpi=200)
    _optimize_png(out, max_width=1440)


# Canonical registry of every gallery figure embedded in README.md.
# Order matches README.md so `python examples/generate_gallery.py` regenerates
# all README figures in one deterministic batch.
GALLERY_REGISTRY = [
    ("hero", "gallery_hero.png", hero),
    ("base_level", "gallery_base_level.png", base_level),
    ("color_pair", "gallery_color_pair.png", color_pair),
    ("color_readgroup", "gallery_color_readgroup.png", color_readgroup),
    ("color_mapq", "gallery_color_mapq.png", color_mapq),
    ("basemod", "gallery_basemod.png", basemod),
    ("basemod_zoom", "gallery_basemod_zoom.png", basemod_zoom),
    ("epigenetics", "gallery_epigenetics.png", epi),
    ("overlay", "gallery_overlay.png", overlay),
    ("compare", "gallery_compare.png", compare),
    ("gwas_multiomics", "gallery_gwas_multiomics.png", gwas_multiomics),
    ("cancer_epigenome", "gallery_cancer_epigenome.png", cancer_epigenome),
    ("multipanel", "gallery_multipanel.png", multipanel),
    ("base_composition", "gallery_base_composition.png", base_composition),
    ("theme_dark", "gallery_theme_dark.png", theme_dark),
    ("hic", "gallery_hic.png", hic),
    ("variants", "gallery_variants.png", variants),
    ("tracks", "gallery_tracks.png", new_tracks),
]


def verify_readme_sync() -> None:
    """Assert that every examples/*.png referenced in README.md is generated
    by GALLERY_REGISTRY and exists on disk."""
    readme_path = os.path.join(REPO, "README.md")
    text = open(readme_path, encoding="utf-8").read()
    readme_imgs = set(re.findall(r"examples/(gallery_[A-Za-z0-9_]+\.png)", text))
    registry_imgs = {fname for _, fname, _ in GALLERY_REGISTRY}
    missing_from_script = sorted(readme_imgs - registry_imgs)
    missing_on_disk = sorted(
        fname for fname in registry_imgs if not os.path.isfile(os.path.join(HERE, fname))
    )
    if missing_from_script:
        raise RuntimeError(
            f"README.md references figures not in GALLERY_REGISTRY: {missing_from_script}"
        )
    if missing_on_disk:
        raise RuntimeError(
            f"Registered gallery figures missing on disk: {missing_on_disk}"
        )
    print(f"README sync OK: {len(readme_imgs)}/{len(registry_imgs)} figures verified.")


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Batch-generate all README gallery figures for igvplot."
    )
    parser.add_argument(
        "--only",
        nargs="+",
        metavar="NAME",
        help="Generate only the named figure(s) (see --list).",
    )
    parser.add_argument(
        "--list",
        action="store_true",
        help="List all registered gallery figure names and exit.",
    )
    parser.add_argument(
        "--check-readme",
        action="store_true",
        help="Verify that every gallery figure in README.md is generated and present.",
    )
    args = parser.parse_args(argv)

    if args.list:
        for name, fname, _ in GALLERY_REGISTRY:
            print(f"{name:20s} -> examples/{fname}")
        return 0

    by_name = {name: (name, fname, fn) for name, fname, fn in GALLERY_REGISTRY}
    if args.only:
        unknown = [n for n in args.only if n not in by_name]
        if unknown:
            raise SystemExit(
                f"Unknown figure(s): {', '.join(unknown)}. Valid: {', '.join(by_name)}"
            )
        selected = [by_name[n] for n in args.only]
    else:
        selected = GALLERY_REGISTRY

    total = len(selected)
    for idx, (name, fname, fn) in enumerate(selected, 1):
        fn()
        print(f"[{idx:02d}/{total:02d}] saved examples/{fname}")

    if args.check_readme:
        verify_readme_sync()
    print(f"done ({total} figures).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
