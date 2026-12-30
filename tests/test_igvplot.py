import os

import matplotlib

matplotlib.use("Agg")  # headless rendering for tests

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
DATA = os.path.join(REPO, "data")

import pytest  # noqa: E402

from igvplot import (  # noqa: E402
    GenomeView,
    Region,
    compute_coverage,
    coverage_from_bedgraph,
    fetch_reads,
    junction_counts,
    load_features,
    plot_view,
)


def _data(fname):
    path = os.path.join(DATA, fname)
    if not os.path.exists(path):
        pytest.skip(f"missing synthetic data: {path} (run make_synthetic_bam.py)")
    return path


def _m6a():
    """Return (bam, reference) for the m6A GLORI synthetic data."""
    bam = os.path.join(DATA, "m6a", "m6a_reads.bam")
    ref = os.path.join(DATA, "m6a", "m6a_genome.fa")
    if not os.path.exists(bam) or not os.path.exists(ref):
        pytest.skip("missing m6A GLORI data (run make_m6a_glori_bam.py)")
    return bam, ref


@pytest.fixture(autouse=True)
def _reset_global_font():
    """Reset the global font scale after every test so state never leaks."""
    yield
    from igvplot import set_font_size

    set_font_size(8)


# --------------------------------------------------------------------------- #
# Region
# --------------------------------------------------------------------------- #
def test_region_parse_string():
    r = Region.from_string("chr1:1,000-2,000")
    assert r.chrom == "chr1"
    assert r.start == 999  # 0-based inclusive
    assert r.end == 2000  # 0-based exclusive
    assert r.length == 1001


def test_region_coerce():
    r = Region.from_any(("chr1", 100, 200))
    assert (r.chrom, r.start, r.end) == ("chr1", 100, 200)
    assert Region.from_any(r) == r


def test_region_centered_string():
    # 'chr:pos' is a centred region (window bp each side), 1-based position
    r = Region.from_string("chr1:1000")
    assert r.chrom == "chr1"
    assert r.start == 899 and r.end == 1100  # window 100 each side
    assert r.length == 201


def test_region_invalid():
    with pytest.raises(ValueError):
        Region("chr1", 500, 100)
    with pytest.raises(ValueError):
        Region.from_string("no-tab-chrom")


# --------------------------------------------------------------------------- #
# Read fetching / mutations on synthetic data
# --------------------------------------------------------------------------- #
def test_fetch_reads_mutations_match_synthetic():
    bam = _data("sample.bam")
    ref = _data("genome.fa")
    region = Region("chrTest", 6900, 7250)
    reads = fetch_reads(bam, region, reference=ref)

    from collections import Counter

    mm, ins, dl = Counter(), Counter(), Counter()
    for r in reads:
        for p in r.mismatches:
            mm[p] += 1
        for p in r.insertions:
            ins[p] += 1
        for a, b in r.deletions:
            dl[a] += 1

    assert mm[7000] == 12  # SNP (12 reads)
    assert mm[7010] == 5  # SNP (5 reads)
    assert ins[7029] == 4  # CC insertion anchored at 7029
    assert dl[7020] == 6  # 3 bp deletion starting at 7020


def test_fetch_reads_has_both_strands():
    bam = _data("sample.bam")
    reads = fetch_reads(bam, Region("chrTest", 6900, 7250), reference=_data("genome.fa"))
    assert any(r.is_reverse for r in reads)
    assert any(not r.is_reverse for r in reads)


def test_fetch_reads_max_reads_samples_across_region():
    bam, ref = _m6a()
    reg = Region.from_any("chrM6A:150-1150")
    sampled = fetch_reads(bam, reg, reference=ref, max_reads=120, sample_seed=7)
    assert 0 < len(sampled) <= 120
    n = reg.length
    quart = lambda x: min(3, int((x - reg.start) / (n / 4)))  # noqa: E731
    # reads must be drawn from the whole region, not just its start
    assert {quart(r.aleft) for r in sampled} == {0, 1, 2, 3}


def test_fetch_reads_sample_keeps_paired_mates():
    bam, ref = _m6a()
    reg = Region.from_any("chrM6A:150-1150")
    sampled = fetch_reads(bam, reg, reference=ref, max_reads=120, sample_seed=7)
    names = {}
    for r in sampled:
        names.setdefault(r.name, []).append(r)
    # fragments that kept both mates must be on opposite strands (a real pair)
    for name, rs in names.items():
        if len(rs) == 2:
            assert rs[0].is_reverse != rs[1].is_reverse


def test_fetch_reads_sample_deterministic_with_seed():
    bam, ref = _m6a()
    reg = Region.from_any("chrM6A:150-1150")
    a = fetch_reads(bam, reg, reference=ref, max_reads=80, sample_seed=42)
    b = fetch_reads(bam, reg, reference=ref, max_reads=80, sample_seed=42)
    assert [r.name for r in a] == [r.name for r in b]


def test_spliced_read_exon_blocks():
    from igvplot.plot import _read_exon_blocks
    from igvplot.reads import Read

    r = Read(name="x", aleft=381, aright=501, is_reverse=False, mapq=60,
             junctions=[(400, 500)])
    # mirror draw_read_track's clipping, then split on the intron
    s, e = max(350, r.aleft), min(550, r.aright)
    assert _read_exon_blocks(r, s, e) == [(381, 400), (500, 501)]
    # an unspliced read is a single block
    r2 = Read(name="y", aleft=200, aright=300, is_reverse=False, mapq=60)
    assert _read_exon_blocks(r2, 200, 300) == [(200, 300)]


def test_conversion_fraction_track_renders(tmp_path):
    bam, ref = _m6a()
    view = GenomeView(region="chrM6A:150-1150", reference=ref, figsize=(12, 6))
    view.add_conversion_fraction(bam, reference=ref, label="A→G / T→C")
    view.add_reads(bam, reference=ref, max_reads=60, sample_seed=7)
    out = tmp_path / "conv.png"
    view.savefig(str(out), dpi=60)
    assert out.stat().st_size > 0


def test_compute_coverage_and_variant_pile():
    bam = _data("sample.bam")
    region = Region("chrTest", 6900, 7250)
    depths, mmc = compute_coverage(bam, region, reference=_data("genome.fa"))
    assert depths.shape == (region.length,)
    assert depths.min() > 0  # region is fully tiled
    assert mmc[7000 - region.start] == 12
    assert mmc[7010 - region.start] == 5


def test_print_n_skip_not_deletion():
    # RNA-seq N (intron-skip) ref positions must not be reported as deletions.
    region = Region("chrTest", 6900, 7250)
    reads = fetch_reads(_data("sample.bam"), region, reference=_data("genome.fa"))
    dl = sum(1 for r in reads for a, b in r.deletions if a == 7020)
    assert dl == 6  # only the 6 real 3bp-deletion reads


def test_deletions_merged_into_spans():
    # adjacent single-base deletions must merge into one contiguous span
    region = Region("chrTest", 6900, 7250)
    reads = fetch_reads(_data("sample.bam"), region, reference=_data("genome.fa"))
    three_bp = [r for r in reads if any(s == 7020 for s, _ in r.deletions)]
    assert three_bp
    # no per-base fragments: every 7020 span is the full 3 bp
    assert all(e - s == 3 for r in three_bp for s, e in r.deletions if s == 7020)
    # spans are stored as (start, end), end > start
    assert all(e > s for r in reads for s, e in r.deletions)


# --------------------------------------------------------------------------- #
# RNA-seq junctions / sashimi
# --------------------------------------------------------------------------- #
def test_junction_counts_and_mates():
    region = Region("chrTest", 6900, 7250)
    reads = fetch_reads(_data("sample.bam"), region, reference=_data("genome.fa"))
    juncs = junction_counts(reads, region)
    assert juncs[(6970, 7060)] == 25
    assert juncs[(7090, 7140)] == 12
    # mate metadata and read groups are populated
    assert any(r.paired and r.mate_start is not None for r in reads)
    groups = {r.read_group for r in reads if r.read_group}
    assert "isoform1" in groups and "isoform2" in groups
    assert any(r.insert_size > 0 for r in reads)


def test_sashimi_track_renders(tmp_path):
    out = tmp_path / "sashimi.png"
    plot_view(
        bam_path=_data("sample.bam"),
        region="chrTest:6,930-7,200",
        reference=_data("genome.fa"),
        sashimi=True,
        link_mates=True,
        out_path=str(out),
        dpi=80,
        figsize=(10, 6),
    )
    assert out.exists() and out.stat().st_size > 0


# --------------------------------------------------------------------------- #
# Colour modes
# --------------------------------------------------------------------------- #
def test_color_by_modes_render(tmp_path):
    bam = _data("sample.bam")
    region = "chrTest:6,930-7,200"
    for mode, cmap in [("mapq", "plasma"), ("readgroup", "viridis"), ("proper", "viridis"), ("mate", "viridis"), ("none", "viridis")]:
        out = tmp_path / f"color_{mode}.png"
        plot_view(
            bam_path=bam, region=region, color_by=mode, colormap=cmap,
            show_coverage=False, out_path=str(out), dpi=60, figsize=(8, 4),
        )
        assert out.exists() and out.stat().st_size > 0, f"color_by={mode} failed"


def test_color_by_invalid_raises(tmp_path):
    import pytest
    view = GenomeView(region="chrTest:6,930-7,200")
    view.add_reads(_data("sample.bam"), reference=_data("genome.fa"), color_by="bogus")
    with pytest.raises(ValueError):
        view.render()


def test_color_by_insert_uniform_sizes_renders(tmp_path):
    # degenerate insert sizes (vmin == vmax) must not raise / warn
    out = tmp_path / "insert_color.png"
    plot_view(
        bam_path=_data("sample.bam"), region="chrTest:6,950-7,140",
        color_by="insert", paint_base_letters=False, max_reads=60,
        out_path=str(out), dpi=60, figsize=(8, 4),
    )
    assert out.exists() and out.stat().st_size > 0


def test_downsampling_reduces_reads():
    region = Region("chrTest", 0, 20000)
    full = fetch_reads(_data("sample.bam"), region, reference=_data("genome.fa"))
    sampled = fetch_reads(
        _data("sample.bam"), region, reference=_data("genome.fa"),
        sampling_window=2000, max_per_window=10,
    )
    assert len(sampled) < len(full) // 2
    assert len(sampled) > 0


def test_legend_and_highlight_and_mode_render(tmp_path):
    from igvplot import build_legend_items
    region = "chrTest:6,930-7,200"
    bam = _data("sample.bam")
    # legend items present for categorical modes
    reads = fetch_reads(bam, Region.from_any(region), reference=_data("genome.fa"))
    for mode in ("strand", "readgroup", "pairOrientation"):
        assert build_legend_items(mode, reads), f"no legend for {mode}"
    # squished + highlight render
    out = tmp_path / "sq.png"
    plot_view(
        bam_path=bam, region=region, display_mode="squished",
        highlight={"read_00000"}, show_legend=True,
        out_path=str(out), dpi=60, figsize=(8, 4),
    )
    assert out.exists() and out.stat().st_size > 0


def test_legend_none_for_continuous():
    from igvplot import build_legend_items
    reads = fetch_reads(_data("sample.bam"), Region("chrTest", 6900, 7250),
                        reference=_data("genome.fa"))
    assert build_legend_items("mapq", reads) == []


def test_show_all_bases_collects_and_renders(tmp_path):
    # zoomed (small) region -> base-level view collects per-read bases
    region = Region("chrTest", 6990, 7010)
    reads = fetch_reads(_data("sample.bam"), region, reference=_data("genome.fa"),
                        collect_bases=True)
    assert reads and any(r.bases for r in reads)  # full bases collected
    out = tmp_path / "base.png"
    plot_view(bam_path=_data("sample.bam"), region="chrTest:6,990-7,010",
              reference=_data("genome.fa"), out_path=str(out),
              dpi=80, figsize=(9, 6))
    assert out.exists() and out.stat().st_size > 0


def test_full_mode_sort_and_indel_text(tmp_path):
    out = tmp_path / "full.png"
    plot_view(
        bam_path=_data("sample.bam"), region="chrTest:6,990-7,060",
        reference=_data("genome.fa"), display_mode="full", sort_by="mapq",
        show_insertion_text=True, show_deletion_text=True,
        out_path=str(out), dpi=80, figsize=(9, 6),
    )
    assert out.exists() and out.stat().st_size > 0


def test_coverage_overlay_and_highlight_regions(tmp_path):
    gv = GenomeView(region="chrTest:6,950-7,160", figsize=(10, 6))
    gv.add_coverage_overlay(
        [(_data("sample.bam"), "#1f77b4", "A"), (_data("sample.bam"), "#d62728", "B")]
    )
    gv.add_reads(_data("sample.bam"), reference=_data("genome.fa"))
    gv.add_highlight_regions([(6995, 7005), (7015, 7025, "#ef9a9a", 0.4)])
    out = tmp_path / "overlay.png"
    gv.savefig(str(out), dpi=80)
    assert out.exists() and out.stat().st_size > 0


def test_compare_tracks_render(tmp_path):
    # multi-sample reads overlay + sashimi overlay + strand-specific coverage
    from igvplot import GenomeView
    gv = GenomeView(region="chrTest:6,950-7,180", reference=_data("genome.fa"), figsize=(10, 8))
    gv.add_coverage_strands(_data("sample.bam"))
    gv.add_sashimi_overlay(
        [(_data("sample.bam"), "#e63946", "iso1"), (_data("sample.bam"), "#457b9d", "iso2")]
    )
    gv.add_reads_overlay(
        [(_data("sample.bam"), "#4c86c6", "rep A"), (_data("sample.bam"), "#e8883a", "rep B")],
        max_reads=40,
    )
    gv.add_features(_data("annotation.gb"), min_feature_length=3)
    out = tmp_path / "compare.png"
    gv.savefig(str(out), dpi=70)
    assert out.exists() and out.stat().st_size > 0


def test_add_junctions_bed(tmp_path):
    from igvplot import GenomeView
    bed = tmp_path / "junc.bed"
    bed.write_text(
        "chrTest\t6970\t7060\tJ1\t25\n"
        "chrTest\t7090\t7140\tJ2\t12\n"
        "chrTest\t7000\t7100\tJ3\t3\n"
    )
    gv = GenomeView(region="chrTest:6,950-7,180")
    gv.add_junctions_bed(str(bed))
    out = tmp_path / "junc.png"
    gv.savefig(str(out), dpi=70)
    assert out.exists() and out.stat().st_size > 0


def test_summary_returns_stats():
    from igvplot import summary
    s = summary(_data("sample.bam"), "chrTest:6,950-7,140", reference=_data("genome.fa"))
    for key in (
        "region", "n_reads", "mean_depth", "max_depth", "n_junctions",
        "n_mismatches", "insert_median",
    ):
        assert key in s, f"missing {key}"
    assert s["n_reads"] > 0 and s["max_depth"] > 0


def test_signal_gc_variants_arc_track(tmp_path):
    import numpy as np
    from igvplot import GenomeView
    out = tmp_path / "new.png"
    gv = GenomeView(region="chrTest:6,950-7,180", reference=_data("genome.fa"), figsize=(10, 8))
    n = gv.region.length
    gv.add_signal(np.linspace(0, 1, n), ylabel="score")
    gv.add_gc(window=60)
    gv.add_variants(_data("variants.vcf"))
    gv.add_arc([(6960, 7060, 2.0), (7000, 7140, 1.0)], label="loop")
    gv.add_track(lambda ax, region: ax.axhline(0.5, color="k", lw=0.8))
    gv.savefig(str(out), dpi=70)
    assert out.exists() and out.stat().st_size > 0


def test_signal_length_must_match_region():
    import numpy as np
    import pytest
    from igvplot import GenomeView
    gv = GenomeView(region="chrTest:6,950-7,180")
    with pytest.raises(ValueError):
        gv.add_signal(np.zeros(3))  # wrong length


def test_add_gc_requires_reference():
    import pytest
    from igvplot import GenomeView
    gv = GenomeView(region="chrTest:6,950-7,000")
    with pytest.raises(ValueError):
        gv.add_gc()


def test_mod_fraction_motifs_variant_fraction(tmp_path):
    from igvplot import GenomeView
    out = tmp_path / "epi.png"
    gv = GenomeView(region="chrTest:6,950-7,180", reference=_data("genome.fa"), figsize=(10, 8))
    gv.add_variant_fraction(_data("sample.bam"), reference=_data("genome.fa"))
    gv.add_mod_fraction({6960: (1, "m6A", 0.8), 7010: (-1, "m5C", 0.3, "#2c6fbb")})
    gv.add_motifs("DRACH")
    gv.add_reads(_data("sample.bam"), reference=_data("genome.fa"), max_reads=40)
    gv.savefig(str(out), dpi=70)
    assert out.exists() and out.stat().st_size > 0


def test_iupac_motif_regex_matches():
    from igvplot.view import _iupac_to_regex
    import re
    # DRACH = D R A C H  (D={AGT}, R={AG}, H={ACT}) — the canonical m6A context
    pat = re.compile(_iupac_to_regex("DRACH"), re.I)
    assert pat.match("GAACT") is not None  # D=G, R=A, A, C, H=T
    assert pat.match("TTTTT") is None


def test_cli_version_flag():
    from igvplot import cli
    with pytest.raises(SystemExit):
        cli.main(["--version"])


def test_all_tracks_render(tmp_path):
    """Every real track type must render (marker/highlight utilities are tested
    in combination, since they span existing tracks)."""
    import numpy as np

    from igvplot import GenomeView

    region = "chrTest:6,950-7,180"

    def new():
        return GenomeView(region=region, reference=_data("genome.fa"), figsize=(7, 5))

    def build(kind):
        g = new()
        if kind == "reads":
            g.add_reads(_data("sample.bam"), reference=_data("genome.fa"))
        elif kind == "reads_overlay":
            g.add_reads_overlay([(_data("sample.bam"), "#4c86c6", "A"), (_data("sample.bam"), "#e8883a", "B")], max_reads=30)
        elif kind == "coverage":
            g.add_coverage(_data("sample.bam"), reference=_data("genome.fa"))
        elif kind == "coverage_overlay":
            g.add_coverage_overlay([(_data("sample.bam"), "#4c86c6", "A"), (_data("sample.bam"), "#e8883a", "B")])
        elif kind == "coverage_strands":
            g.add_coverage_strands(_data("sample.bam"))
        elif kind == "sashimi":
            g.add_sashimi(_data("sample.bam"))
        elif kind == "sashimi_overlay":
            g.add_sashimi_overlay([(_data("sample.bam"), "#e63946", "a"), (_data("sample.bam"), "#457b9d", "b")])
        elif kind == "junctions_bed":
            bed = tmp_path / "j.bed"
            bed.write_text("chrTest\t6970\t7060\tJ1\t25\n")
            g.add_junctions_bed(str(bed))
        elif kind == "features":
            g.add_features(_data("annotation.gb"), min_feature_length=3)
        elif kind == "sequence":
            g.add_sequence(_data("genome.fa"))
        elif kind == "gc":
            g.add_gc()
        elif kind == "signal":
            g.add_signal(np.linspace(0, 1, g.region.length))
        elif kind == "variants":
            g.add_variants(_data("variants.vcf"))
        elif kind == "variant_fraction":
            g.add_variant_fraction(_data("sample.bam"), reference=_data("genome.fa"))
        elif kind == "mod_fraction":
            g.add_mod_fraction({6960: 0.8, 7000: (1, "m6A", 0.6)})
        elif kind == "motifs":
            g.add_motifs("DRACH")
        elif kind == "arc":
            g.add_arc([(6960, 7060, 2.0)])
        elif kind == "bed":
            bed = tmp_path / "p.bed"
            bed.write_text("chrTest\t7000\t7005\tpeakA\t800\n")
            g.add_bed_features(str(bed))
        elif kind == "hic":
            g.add_hic(np.random.default_rng(0).random((24, 24)) * 5)
        elif kind == "tads":
            g.add_tads([7060, 7160])
        elif kind == "scale":
            g.add_scale_bar(100)
        elif kind == "basemods":
            g.add_base_mods({7000: (1, "m6A")})
        elif kind == "track":
            g.add_track(lambda ax, region: ax.axhline(0.5))
        return g

    real_tracks = [
        "reads", "reads_overlay", "coverage", "coverage_overlay", "coverage_strands",
        "sashimi", "sashimi_overlay", "junctions_bed", "features", "sequence", "gc",
        "signal", "variant_fraction", "mod_fraction", "motifs", "arc",
        "bed", "hic", "tads", "scale", "basemods", "track",
    ]
    for kind in real_tracks:
        out = tmp_path / f"{kind}.png"
        build(kind).savefig(str(out), dpi=50)
        assert out.exists() and out.stat().st_size > 0, f"{kind} failed"

    # marker/highlight utilities render when combined with a base track
    g = new()
    g.add_sites({7000: "C>T"}).add_variants(_data("variants.vcf"))
    g.add_highlight_regions([(6960, 6990)]).add_reads(_data("sample.bam"), max_reads=20)
    out = tmp_path / "markers.png"
    g.savefig(str(out), dpi=50)
    assert out.exists() and out.stat().st_size > 0


def test_marker_only_utilities_need_a_track():
    # sites / variants / highlight span existing tracks; alone they raise
    import pytest
    from igvplot import GenomeView
    for build in (
        lambda g: g.add_sites({7000: "C>T"}),
        lambda g: g.add_variants("data/variants.vcf"),
        lambda g: g.add_highlight_regions([(6960, 6990)]),
    ):
        g = GenomeView(region="chrTest:6,950-7,180")
        build(g)
        with pytest.raises(ValueError):
            g.render()


def test_base_mod_track_and_coloring(tmp_path):
    from igvplot import GenomeView
    gv = GenomeView(region="chrTest:6,990-7,050", figsize=(10, 6))
    gv.add_base_mods({7000: (1, "m6A", "#c0392b"), 7010: (-1, "m5C", "#2c6fbb")})
    gv.add_reads(_data("sample.bam"), reference=_data("genome.fa"), color_by="basemod")
    out = tmp_path / "basemod.png"
    gv.savefig(str(out), dpi=80)
    assert out.exists() and out.stat().st_size > 0
    # mutation-site parsing from tuples and 4-tuples
    mods = GenomeView._parse_mod_sites([(7000, 1, "m6A"), (7010, -1, "m5C", "#00ff00")])
    assert len(mods) == 2
    assert mods[7010] == (-1, "m5C", "#00ff00")


def test_add_hic_requires_2d():
    import numpy as np
    import pytest
    from igvplot import GenomeView
    gv = GenomeView(region="chrTest:6,950-7,150")
    with pytest.raises(ValueError):
        gv.add_hic(np.zeros(10))  # 1-D is not a contact matrix


def test_feature_types_case_insensitive(tmp_path):
    # feature_types matching must be case-insensitive and never crash on
    # non-string feature types
    from igvplot import GenomeView
    out = tmp_path / "ft.png"
    gv = GenomeView(region="chrTest:6,940-7,190")
    gv.add_features(_data("annotation.gb"), feature_types={"cds", "gene"})
    gv.savefig(str(out), dpi=60)
    assert out.exists() and out.stat().st_size > 0
    import numpy as np
    from igvplot import GenomeView
    region = "chrTest:6,930-7,230"
    mat = np.random.default_rng(1).random((20, 20)) * 8
    bed = tmp_path / "feat.bed"
    bed.write_text("chrTest\t7000\t7005\tpeakA\t800\nchrTest\t7060\t7070\tpeakB\t300\n")
    gv = GenomeView(region=region, figsize=(10, 8))
    gv.add_scale_bar(window_bp=100)
    gv.add_hic(mat)
    gv.add_tads([7010, 7110])
    gv.add_bed_features(str(bed))
    out = tmp_path / "hic.png"
    gv.savefig(str(out), dpi=80)
    assert out.exists() and out.stat().st_size > 0


def test_igv_fluent_api(tmp_path):
    from igvplot import IGV, AlignmentView, GenomeView
    out = tmp_path / "igv.png"
    (
        IGV("chrTest:6,930-7,200", reference=_data("genome.fa"), dpi=80)
        .bam(_data("sample.bam"), color_by="readgroup", group_by="pairOrientation")
        .add_features(_data("annotation.gb"))
        .add_sashimi(_data("sample.bam"))
        .add_sites({7000: "SNP", 7010: "m5C"})
        .add_base_mods({7000: (1, "m6A"), 7010: (-1, "m5C")})
        .add_highlight_regions([(6995, 7005)])
        .savefig(str(out))
    )
    assert out.exists() and out.stat().st_size > 0
    # one class, three names
    assert IGV is GenomeView is AlignmentView


# --------------------------------------------------------------------------- #
# BigWig coverage fallback (bedGraph parser)
# --------------------------------------------------------------------------- #
def test_coverage_from_bedgraph():
    region = Region("chrX", 100, 110)
    text = "\n".join(
        [
            "# comment",
            "track name=x",
            "chrX\t100\t105\t7.5",
            "chrX\t107\t110\t3.0",
            "chr9\t100\t110\t99",  # wrong chrom -> ignored
        ]
    )
    depths = coverage_from_bedgraph(text, region, region.length)
    assert (depths[:5] == 7.5).all()
    assert depths[5] == 0.0 and depths[6] == 0.0
    assert (depths[7:] == 3.0).all()


def test_coverage_from_bedgraph_interval_tuples():
    # an iterable of (chrom, start, end, value) tuples must also be accepted
    region = Region("chrX", 100, 110)
    intervals = [
        ("chrX", 100, 105, 7.5),
        ("chrX", 107, 110, 3.0),
        ("chr9", 100, 110, 99),  # wrong chrom -> ignored
    ]
    depths = coverage_from_bedgraph(intervals, region, region.length)
    assert (depths[:5] == 7.5).all()
    assert depths[5] == 0.0 and depths[6] == 0.0
    assert (depths[7:] == 3.0).all()


# --------------------------------------------------------------------------- #
# Feature loading (dna_features_viewer integration)
# --------------------------------------------------------------------------- #
def test_load_features_crops_to_region():
    record = load_features(_data("annotation.gb"), region=Region("chrTest", 7000, 7100))
    assert record.first_index == 7000
    assert record.sequence_length == 100


# --------------------------------------------------------------------------- #
# Plotting
# --------------------------------------------------------------------------- #
def test_plot_view_saves_png(tmp_path):
    out = tmp_path / "locus.png"
    plot_view(
        bam_path=_data("sample.bam"),
        region="chrTest:6,950-7,140",
        features=_data("annotation.gb"),
        reference=_data("genome.fa"),
        sites={7000: "SNP C>A"},
        out_path=str(out),
        dpi=80,
        figsize=(10, 6),
    )
    assert out.exists()
    assert out.stat().st_size > 0


def test_genomeview_builds_figure():
    gv = GenomeView(region="chrTest:6,950-7,140", figsize=(8, 5))
    gv.add_coverage(_data("sample.bam"), reference=_data("genome.fa"))
    gv.add_reads(_data("sample.bam"), reference=_data("genome.fa"), max_reads=30)
    gv.add_features(_data("annotation.gb"))
    gv.add_sites({7000: "site"})
    fig = gv.render()
    assert fig is not None


# --------------------------------------------------------------------------- #
# Global font scaling
# --------------------------------------------------------------------------- #
def test_set_font_size_scales(tmp_path):
    from igvplot import set_font_size
    # the default (8) is a no-op; a larger base must still render cleanly
    out = tmp_path / "font12.png"
    set_font_size(12)
    plot_view(
        bam_path=_data("sample.bam"),
        region="chrTest:6,995-7,040",
        reference=_data("genome.fa"),
        sites={7000: "SNP"},
        out_path=str(out),
        dpi=60,
        figsize=(8, 5),
    )
    assert out.exists() and out.stat().st_size > 0


def test_cli_fontsize_flag(tmp_path):
    from igvplot import cli
    out = tmp_path / "cli.png"
    rc = cli.main(
        [
            _data("sample.bam"),
            "chrTest:6,995-7,040",
            "-o", str(out),
            "-r", _data("genome.fa"),
            "--fontSize", "12",
            "--dpi", "60",
            "--figsize", "8", "5",
        ]
    )
    assert rc == 0 and out.exists() and out.stat().st_size > 0


def test_feature_track_min_length_renders(tmp_path):
    # a clean structural gene track hides the 1bp point-variant features
    out = tmp_path / "feat.png"
    plot_view(
        bam_path=_data("sample.bam"),
        region="chrTest:6,940-7,180",
        features=_data("annotation.gb"),
        min_feature_length=3,
        out_path=str(out),
        dpi=60,
        figsize=(9, 5),
    )
    assert out.exists() and out.stat().st_size > 0


def test_apply_theme_is_safe():
    from igvplot import apply_theme
    apply_theme()  # idempotent, must not raise
    apply_theme()


def test_view_as_pairs_renders(tmp_path):
    # IGV "view as pairs": paired mates are joined on one row
    from igvplot import GenomeView
    out = tmp_path / "pairs.png"
    gv = GenomeView(region="chrTest:6,940-7,140", figsize=(10, 6))
    gv.add_reads(
        _data("sample.bam"),
        reference=_data("genome.fa"),
        link_mates=True,
        view_as_pairs=True,
        max_reads=120,
    )
    gv.savefig(str(out), dpi=70)
    assert out.exists() and out.stat().st_size > 0


def test_genomeview_close_releases_reference():
    # GenomeView.close() must release any Reference it opened
    from igvplot import IGV
    gv = IGV("chrTest:6,990-7,060", reference=_data("genome.fa"))
    assert gv._reference is not None
    gv.close()
    assert gv._reference is None
    gv.close()  # idempotent


def test_add_sequence_renders_and_owns_reference(tmp_path):
    # add_sequence must read the sequence and not leak the Reference it opens
    from igvplot import IGV
    out = tmp_path / "seq.png"
    gv = IGV("chrTest:6,995-7,040")
    gv.add_sequence(_data("genome.fa"))
    gv.add_reads(_data("sample.bam"), reference=_data("genome.fa"), max_reads=40)
    gv.savefig(str(out), dpi=70)
    assert out.exists() and out.stat().st_size > 0


def test_pathlib_paths_supported(tmp_path):
    # pathlib.Path should be accepted everywhere a file path is taken
    from pathlib import Path
    from igvplot import IGV
    out = tmp_path / "pl.png"
    gv = IGV("chrTest:6,990-7,060")
    gv.add_features(Path(_data("annotation.gb")), min_feature_length=3)
    gv.add_reads(Path(_data("sample.bam")), reference=Path(_data("genome.fa")), max_reads=40)
    gv.savefig(str(out), dpi=70)
    assert out.exists() and out.stat().st_size > 0


def test_coverage_reference_propagates_to_reads(tmp_path):
    # a reference given to add_coverage must be reused by a later add_reads
    from igvplot import IGV
    gv = IGV("chrTest:6,990-7,010")
    gv.add_coverage(_data("sample.bam"), reference=_data("genome.fa"))
    assert gv._reference == _data("genome.fa")  # path stored for later tracks
    gv.add_reads(_data("sample.bam"))  # no reference argument
    gv.add_sites({7000: "C>T"})
    out = tmp_path / "rp.png"
    gv.savefig(str(out), dpi=70)
    assert out.exists() and out.stat().st_size > 0


# --------------------------------------------------------------------------- #
# v0.0.1 features: BAM-tag colouring, SJ.out.tab, BEDPE, log scale, DataFrames
# --------------------------------------------------------------------------- #
def _mk_read(**kw):
    """Build a minimal Read for colour/group logic tests."""
    from igvplot.reads import Read

    kw.setdefault("name", "r1")
    kw.setdefault("aleft", 6900)
    kw.setdefault("aright", 7000)
    kw.setdefault("is_reverse", False)
    kw.setdefault("mapq", 30)
    return Read(**kw)


def test_tag_group_and_color_logic():
    from igvplot.plot import _read_colormap, _read_group_key, build_legend_items

    reads = [
        _mk_read(tags={"CB": "AA", "UB": "u1"}),
        _mk_read(tags={"CB": "TT", "UB": "u2"}),
        _mk_read(tags={}),
    ]
    assert _read_group_key(reads[0], "tag:CB") == "AA"
    assert _read_group_key(reads[2], "tag:CB") == "__none__"

    color_fn = _read_colormap("tag:CB", "viridis", reads)
    c0 = color_fn(0, reads[0])
    c1 = color_fn(1, reads[1])
    c2 = color_fn(2, reads[2])
    assert c0 != c1 and c0 != c2 and c2 != c1  # distinct categories

    items = build_legend_items("tag:CB", reads)
    assert [lab for lab, _c in items] == ["AA", "TT"]


def test_fetch_reads_autodetects_tags(tmp_path):
    # synthetic BAM carries no barcode tags: auto-detect must not crash and
    # tag_keys=[] disables collection explicitly
    reads = fetch_reads(_data("sample.bam"), "chrTest:6,990-7,060", max_reads=10)
    assert isinstance(reads, list) and reads


def test_star_sj_parsing(tmp_path):
    from igvplot.view import _looks_like_star_sj, _parse_star_sj

    sj = tmp_path / "SJ.out.tab"
    sj.write_text(
        "chrTest\t7001\t7100\t2\t0\t5\t12\t3\t30\t0\t0\t0\t0\t0\t0\n"
        "chrTest\t7201\t7350\t1\t1\t0\t7\t0\t25\t0\t0\t0\t0\t0\t0\n"
        "chrOther\t1\t100\t2\t0\t1\t1\t1\t10\t0\t0\t0\t0\t0\t0\n"
    )
    assert _looks_like_star_sj(str(sj))
    counts = _parse_star_sj(str(sj), "chrTest")
    assert counts[(7000, 7100)] == 15   # unique (12) + multi (3) spanning reads
    assert counts[(7200, 7350)] == 7    # falls back to >= 1
    assert all(lo >= 0 for lo, _hi in counts)


def test_bedpe_parsing(tmp_path):
    from igvplot.view import _parse_bedpe

    bp = tmp_path / "loops.bedpe"
    bp.write_text(
        "#header line\n"
        "chrTest\t6950\t7000\tchrTest\t7100\t7150\tloop1\t3.0\n"
        "chrTest\t7000\t7050\tchrOther\t9000\t9100\tskip\t9.0\n"
        "chrTest\t6900\t6950\tchrTest\t7180\t7200\tloop2\t.\n"
    )
    arcs = _parse_bedpe(str(bp), "chrTest")
    assert (6950, 7150, 3.0) in arcs
    assert (6900, 7200, 1.0) in arcs  # non-numeric score -> 1.0
    assert len(arcs) == 2  # cross-chrom record dropped


def test_bedpe_track_renders(tmp_path):
    bp = tmp_path / "loops.bedpe"
    bp.write_text("chrTest\t6940\t6990\tchrTest\t7100\t7160\tl1\t2.5\n")
    gv = GenomeView(region="chrTest:6,930-7,200")
    gv.add_bedpe(str(bp))
    out = tmp_path / "bedpe.png"
    gv.savefig(str(out), dpi=70)
    assert out.exists() and out.stat().st_size > 0


def test_junctions_bed_accepts_star_sj(tmp_path):
    sj = tmp_path / "SJ.out.tab"
    sj.write_text("chrTest\t7001\t7100\t2\t0\t5\t12\t3\t30\t0\t0\t0\t0\t0\t0\n")
    gv = GenomeView(region="chrTest:6,930-7,200")
    gv.add_junctions_bed(str(sj))
    out = tmp_path / "sj.png"
    gv.savefig(str(out), dpi=70)
    assert out.exists() and out.stat().st_size > 0


def test_signal_log_scale_and_dataframe_like(tmp_path):
    import numpy as np

    gv = GenomeView(region="chrTest:6,930-7,200")
    n = gv.region.length
    vals = np.exp(np.linspace(0, 6, n))  # heavy-tailed
    gv.add_signal(vals, log=True, weight=1.0)

    class _DF:  # minimal pandas/polars-like object
        @staticmethod
        def to_numpy():
            return np.linspace(0.0, 5.0, n)

    gv.add_signal(_DF(), color="#2a9d8f")
    fig = gv.render()
    # first track is log1p-scaled: its max is log1p(max(vals))
    ax = fig.axes[0]
    assert ax.get_ylim()[1] == pytest.approx(np.log1p(vals.max()), rel=1e-6)
    import matplotlib.pyplot as plt

    plt.close(fig)


def test_coverage_log_scale(tmp_path):
    gv = GenomeView(region="chrTest:6,930-7,200")
    gv.add_coverage(_data("sample.bam"), reference=_data("genome.fa"), log=True)
    gv.add_reads(_data("sample.bam"), max_reads=30)
    out = tmp_path / "logcov.png"
    gv.savefig(str(out), dpi=70)
    assert out.exists() and out.stat().st_size > 0


# --------------------------------------------------------------------------- #
# Regression tests for global polish & fixes
# --------------------------------------------------------------------------- #
def test_region_hyphenated_contig():
    r = Region.from_string("HLA-A:1,000-2,000")
    assert (r.chrom, r.start, r.end) == ("HLA-A", 999, 2000)
    r2 = Region.from_string("NC_000001.11:500", window=50)
    assert (r2.chrom, r2.start, r2.end) == ("NC_000001.11", 449, 550)


def test_bottom_axis_has_visible_genomic_xticks():
    import matplotlib.pyplot as plt

    # Even when features (dna_features_viewer) is the bottom track, the ruler stays visible
    gv = GenomeView(region="chrTest:6,930-7,200", reference=_data("genome.fa"))
    gv.add_coverage(_data("sample.bam"), reference=_data("genome.fa"))
    gv.add_reads(_data("sample.bam"), reference=_data("genome.fa"), max_reads=30)
    gv.add_features(_data("annotation.gb"), min_feature_length=3)
    fig = gv.render()
    try:
        bottom = fig.axes[-1]
        assert bottom.axison
        assert bottom.spines["bottom"].get_visible()
        ticks = bottom.get_xticks()
        assert len(ticks) >= 3, f"expected visible genomic xticks, got {ticks}"
        # Formatter outputs clean 1-based comma-formatted round positions
        label = bottom.xaxis.get_major_formatter()(6999, 0)
        assert label == "7,000"
        # Round 1-based ticks: (tick + 1) should be multiples of 10 or 5
        one_based = [int(round(t)) + 1 for t in ticks]
        assert any(v % 50 == 0 or v % 10 == 0 for v in one_based), one_based
    finally:
        plt.close(fig)
        gv.close()


def test_mapq_renders_continuous_colorbar():
    import matplotlib.pyplot as plt

    gv = GenomeView(region="chrTest:6,930-7,200", reference=_data("genome.fa"))
    gv.add_reads(_data("sample.bam"), color_by="mapq", colormap="Blues", max_reads=30)
    fig = gv.render()
    try:
        # 1 main track axis + 1 horizontal colorbar axis
        assert len(fig.axes) == 2
        assert gv._continuous_legend == ("MAPQ", "Blues", 0.0, 60.0)
    finally:
        plt.close(fig)
        gv.close()


def test_group_by_adds_divider_and_pills():
    import matplotlib.pyplot as plt
    from igvplot.plot import draw_read_track, pack_reads_into_rows

    # Non-overlapping reads in different groups must NOT share a row
    reads = [
        _mk_read(name="f1", aleft=6910, aright=6930, is_reverse=False),
        _mk_read(name="f2", aleft=6915, aright=6935, is_reverse=False),
        _mk_read(name="r1", aleft=6960, aright=6980, is_reverse=True),
        _mk_read(name="r2", aleft=6965, aright=6985, is_reverse=True),
    ]
    mapping = pack_reads_into_rows(
        reads,
        Region("chrTest", 6900, 7000),
        group_keys=["forward", "forward", "reverse", "reverse"],
    )
    fwd_rows = {mapping[0], mapping[1]}
    rev_rows = {mapping[2], mapping[3]}
    assert fwd_rows.isdisjoint(rev_rows)

    fig, ax = plt.subplots(figsize=(8, 4))
    try:
        draw_read_track(ax, reads, Region("chrTest", 6900, 7000), group_by="strand")
        texts = {t.get_text() for t in ax.texts}
        assert "forward" in texts and "reverse" in texts
    finally:
        plt.close(fig)


def test_parse_mod_fraction_tuples_and_colors():
    parsed = GenomeView._parse_mod_fraction_entries(
        {
            150: (1, "m5C", 0.90),
            250: (-1, "m5C", 0.45, "#2c6fbb"),
            350: 0.60,
        },
        default_color="#e5484d",
    )
    assert parsed[150] == pytest.approx((0.90, "#e5484d"))
    assert parsed[250] == pytest.approx((0.45, "#2c6fbb"))
    assert parsed[350] == pytest.approx((0.60, "#e5484d"))
    flat = GenomeView._parse_mod_fraction({150: (1, "m5C", 0.90), 250: (-1, "m5C", 0.45)})
    assert flat[150] == pytest.approx(0.90)
    assert flat[250] == pytest.approx(0.45)


def test_load_features_preserves_real_types_and_colors():
    from igvplot.theme import FEATURE_COLORS

    rec = load_features(_data("annotation.gb"))
    ftypes = {str(getattr(f, "feature_type", "")).lower() for f in rec.features}
    assert "gene" in ftypes
    assert "exon" in ftypes
    assert "cds" in ftypes
    for f in rec.features:
        ft = str(getattr(f, "feature_type", "")).lower()
        if ft in FEATURE_COLORS:
            assert f.color == FEATURE_COLORS[ft]


def test_mismatch_colors_works_with_string_reference():
    import matplotlib.pyplot as plt
    from igvplot.plot import draw_read_track
    from igvplot.reads import Read, Reference

    ref_path = _data("genome.fa")
    with Reference(ref_path) as ref:
        # Find an 'A' position in chrTest:7000-7050
        pos_a = next(p for p in range(7000, 7050) if ref.base("chrTest", p) == "A")

    r = Read(
        name="r_conv",
        aleft=pos_a - 5,
        aright=pos_a + 6,
        is_reverse=False,
        mapq=60,
        mismatches={pos_a: "G"},
    )
    fig, ax = plt.subplots(figsize=(6, 2))
    try:
        draw_read_track(
            ax,
            [r],
            Region("chrTest", pos_a - 10, pos_a + 10),
            reference=ref_path,  # string path, not Reference object
            mismatch_colors={"A>G": "#e63946"},
            show_all_bases=False,
        )
        letters = [t for t in ax.texts if t.get_text() == "G"]
        assert len(letters) == 1
        assert letters[0].get_color() == "#e63946"
    finally:
        plt.close(fig)


def test_read_track_ylabel_shows_read_count_not_rows():
    import matplotlib.pyplot as plt
    from igvplot.plot import draw_read_track

    # Two non-overlapping reads pack into 1 row, but ylabel must say "2 reads"
    r1 = _mk_read(name="a", aleft=6910, aright=6940)
    r2 = _mk_read(name="b", aleft=6960, aright=6990)
    fig, ax = plt.subplots(figsize=(6, 2))
    try:
        n_rows = draw_read_track(ax, [r1, r2], Region("chrTest", 6900, 7000))
        assert n_rows == 1
        assert ax.get_ylabel() == "2 reads"
    finally:
        plt.close(fig)


def test_reference_chunk_cache_reuses_slices():
    from igvplot.reads import Reference

    with Reference(_data("genome.fa")) as ref:
        bases = [ref.base("chrTest", p) for p in range(7000, 7050)]
        assert all(b in "ACGTN" for b in bases)
        assert len(ref._chunk_cache) == 1  # single 4 kb chunk fetched


def test_genomeview_context_manager_and_plot_alias():
    import matplotlib.pyplot as plt

    with GenomeView(region="chrTest:6,990-7,060", reference=_data("genome.fa")) as gv:
        gv.add_reads(_data("sample.bam"), max_reads=15)
        fig = gv.plot()
        assert fig is not None
        plt.close(fig)
    assert gv._reference is None


def test_cli_tag_color_by_and_missing_region(tmp_path):
    from igvplot import cli

    # Missing region without --vcf/--bed must exit with code 2 even if -o is given
    rc_missing = cli.main([_data("sample.bam"), "-o", str(tmp_path / "x.png")])
    assert rc_missing == 2

    # tag:CB must be accepted by CLI parser
    out = tmp_path / "tag.png"
    rc_tag = cli.main(
        [
            _data("sample.bam"),
            "chrTest:6,990-7,060",
            "-o",
            str(out),
            "--color-by",
            "tag:CB",
            "--group-by",
            "tag:UB",
            "--dpi",
            "60",
            "--figsize",
            "8",
            "4",
        ]
    )
    assert rc_tag == 0 and out.exists() and out.stat().st_size > 0


# --------------------------------------------------------------------------- #
# Deep engine, GFF3/GTF, contig resolution, BigWig slicing, and CLI gzip tests
# --------------------------------------------------------------------------- #
def test_resolve_contig_chr_ensembl_fallback():
    from igvplot.reads import _resolve_contig

    assert _resolve_contig("chr1", ["1", "2", "MT"]) == "1"
    assert _resolve_contig("1", ["chr1", "chr2", "chrM"]) == "chr1"
    assert _resolve_contig("chrM", ["1", "MT"]) == "MT"
    assert _resolve_contig("MT", ["chr1", "chrM"]) == "chrM"
    assert _resolve_contig("chrTest", ["chrTest"]) == "chrTest"


def test_builtin_gff3_and_gtf_gzip_multi_contig(tmp_path):
    import gzip

    gff_gz = tmp_path / "genes.gff3.gz"
    with gzip.open(gff_gz, "wt", encoding="utf-8") as fh:
        fh.write(
            "##gff-version 3\n"
            "chr1\tref\tgene\t100\t500\t.\t+\t.\tID=g1;Name=ACTB\n"
            "chr1\tref\texon\t100\t200\t.\t+\t.\tID=e1;Name=ACTB_ex1\n"
            "chr2\tref\tgene\t100\t500\t.\t-\t.\tID=g2;Name=TP53\n"
        )
    rec = load_features(str(gff_gz), region=Region("1", 50, 600))  # chr1 <-> 1 fallback
    labels = {f.label for f in rec.features}
    assert labels == {"ACTB", "ACTB_ex1"}
    assert all(getattr(f, "feature_type", None) in ("gene", "exon") for f in rec.features)

    gtf = tmp_path / "genes.gtf"
    gtf.write_text(
        'chrTest\tref\tCDS\t7001\t7100\t.\t+\t0\tgene_id "G1"; gene_name "MYC";\n'
    )
    rec_gtf = load_features(str(gtf), region=Region("chrTest", 6950, 7150))
    assert len(rec_gtf.features) == 1
    assert rec_gtf.features[0].label == "MYC"
    assert rec_gtf.features[0].feature_type == "CDS"


def test_sort_by_base_clusters_multiallelic_and_deletions():
    from igvplot.plot import _read_sort_value

    r_ref = _mk_read(name="ref", aleft=6990, aright=7020)
    r_del = _mk_read(name="del", aleft=6990, aright=7020, deletions=[(7000, 7003)])
    r_alt_t = _mk_read(name="altT", aleft=6990, aright=7020, mismatches={7000: "T"})
    r_alt_a = _mk_read(name="altA", aleft=6990, aright=7020, mismatches={7000: "A"})

    ordered = sorted(
        [r_ref, r_del, r_alt_t, r_alt_a],
        key=lambda r: _read_sort_value(r, "base", base_pos=7000),
    )
    assert [r.name for r in ordered] == ["altA", "altT", "del", "ref"]


def test_bigwig_ucsc_fallback_passes_region_flags(monkeypatch, tmp_path):
    from igvplot import bigwig

    captured = {}

    def fake_run(cmd, capture_output=True, text=True, check=False):
        captured["cmd"] = cmd
        out_path = cmd[-1]
        with open(out_path, "w") as fh:
            fh.write("chrTest\t100\t105\t4.0\n")

        class _Proc:
            returncode = 0
            stderr = ""

        return _Proc()

    monkeypatch.setattr(bigwig.shutil, "which", lambda name: "/usr/bin/bigWigToBedGraph")
    monkeypatch.setattr(bigwig.subprocess, "run", fake_run)

    depths = bigwig._read_bigwig_with_ucsc_tools("dummy.bw", Region("chrTest", 100, 110))
    assert "-chrom=chrTest" in captured["cmd"]
    assert "-start=100" in captured["cmd"]
    assert "-end=110" in captured["cmd"]
    assert (depths[:5] == 4.0).all() and (depths[5:] == 0.0).all()


def test_cli_vcf_batch_and_gzip_inputs(tmp_path):
    import gzip
    from igvplot import cli

    vcf_gz = tmp_path / "vars.vcf.gz"
    with gzip.open(vcf_gz, "wt", encoding="utf-8") as fh:
        fh.write("##fileformat=VCFv4.2\nchrTest\t7001\t.\tC\tA\t99\tPASS\t.\n")

    sites_gz = tmp_path / "sites.bed.gz"
    with gzip.open(sites_gz, "wt", encoding="utf-8") as fh:
        fh.write("chrTest\t7010\t7011\tm6A\n")

    prefix = tmp_path / "varplot"
    rc = cli.main(
        [
            _data("sample.bam"),
            "--vcf",
            str(vcf_gz),
            "--sites",
            str(sites_gz),
            "-r",
            _data("genome.fa"),
            "--window",
            "40",
            "--prefix",
            str(prefix),
            "--sort-by-variant",
            "--vaf",
            "--dpi",
            "60",
            "--figsize",
            "8",
            "4",
        ]
    )
    assert rc == 0
    out_img = tmp_path / "varplot_chrTest_7001.png"
    assert out_img.exists() and out_img.stat().st_size > 0


# --------------------------------------------------------------------------- #
# v0.2.0: Theme system + 6 new publication track types
# --------------------------------------------------------------------------- #
def test_theme_presets_and_overrides(tmp_path):
    from igvplot import Theme, get_theme, list_themes, set_theme

    names = list_themes()
    for required in ("default", "editorial", "nature", "dark", "minimal"):
        assert required in names

    custom = get_theme("dark").with_overrides(accent="#38bdf8")
    assert isinstance(custom, Theme) and custom.accent == "#38bdf8"

    # Per-view theme must not leak to global active theme
    before = get_theme()
    gv = GenomeView(
        region="chrTest:6,930-7,200",
        reference=_data("genome.fa"),
        theme="dark",
        panel_label="A",
        show_grid=True,
    )
    gv.add_coverage(_data("sample.bam"), reference=_data("genome.fa"))
    gv.add_reads(_data("sample.bam"), max_reads=30)
    out = tmp_path / "dark.png"
    gv.savefig(str(out), dpi=60)
    assert out.exists() and out.stat().st_size > 0
    assert get_theme() == before
    set_theme("default")


def test_new_tracks_render_all_six(tmp_path):
    import numpy as np

    rng = np.random.default_rng(7)
    gtf = tmp_path / "tx.gtf"
    gtf.write_text(
        'chrTest\tref\texon\t6935\t6975\t.\t+\t.\ttranscript_id "TX1"; transcript_name "GENE-201";\n'
        'chrTest\tref\texon\t7060\t7120\t.\t+\t.\ttranscript_id "TX1"; transcript_name "GENE-201";\n'
        'chrTest\tref\tCDS\t6945\t6975\t.\t+\t0\ttranscript_id "TX1";\n'
        'chrTest\tref\tCDS\t7060\t7105\t.\t+\t0\ttranscript_id "TX1";\n'
        'chrTest\tref\texon\t6935\t6975\t.\t+\t.\ttranscript_id "TX2"; transcript_name "GENE-202";\n'
        'chrTest\tref\texon\t7140\t7195\t.\t+\t.\ttranscript_id "TX2"; transcript_name "GENE-202";\n'
    )

    positions = np.arange(6940, 7190, 5)
    pvals = 10.0 ** (-rng.uniform(0.5, 4.0, size=positions.size))
    pvals[len(pvals) // 2] = 1e-11
    ld = np.exp(-np.abs(positions - positions[len(pvals) // 2]) / 45.0)
    mat = rng.uniform(0, 10, size=(5, 40))

    gv = (
        GenomeView(
            region="chrTest:6,930-7,200",
            reference=_data("genome.fa"),
            theme="nature",
            panel_label="B",
            figsize=(12, 10),
        )
        .add_ideogram(chrom_length=20000)
        .add_manhattan(
            positions,
            pvals,
            is_pvalue=True,
            ld=ld,
            threshold=7.3,
            lead_label="rs7001",
        )
        .add_lollipop(
            {
                6960: (0.85, "m6A", "#e64b35"),
                7000: (0.62, "C>A", "#3c5488"),
                7080: (-0.55, "Δpsi", "#00a087"),
            },
            ylabel="effect",
        )
        .add_heatmap(mat, row_labels=["T cell", "B cell", "Mono", "NK", "DC"], cmap="magma")
        .add_base_composition(_data("sample.bam"), ylabel="ACGT")
        .add_transcripts(str(gtf))
    )
    out = tmp_path / "all_new.png"
    gv.savefig(str(out), dpi=60)
    assert out.exists() and out.stat().st_size > 0


def test_empty_region_render_raises():
    gv = GenomeView(region=("chrTest", 7000, 7000))
    gv.add_blank()
    with pytest.raises(ValueError, match="empty region"):
        gv.render()


def test_methylation_cnv_conservation_domains_and_savefig_all(tmp_path):
    import numpy as np

    rng = np.random.default_rng(19)
    region = Region.from_any("chrTest:6,930-7,200")
    cpg_pos = np.arange(6935, 7195, 5)
    beta_norm = np.clip(0.8 - 0.65 * np.exp(-0.5 * ((cpg_pos - 7040) / 30.0) ** 2) + rng.normal(0, 0.05, cpg_pos.size), 0.0, 1.0)
    beta_tum = np.clip(0.35 + 0.45 * np.exp(-0.5 * ((cpg_pos - 7040) / 35.0) ** 2) + rng.normal(0, 0.05, cpg_pos.size), 0.0, 1.0)
    cov = rng.integers(10, 60, size=cpg_pos.size)

    phylop = np.sin(np.linspace(0, 4 * np.pi, region.length)) * 3.2
    bin_pos = np.arange(6935, 7198, 3)
    bin_val = np.where(bin_pos < 7030, 0.7, np.where(bin_pos < 7110, -0.55, 0.05)) + rng.normal(0, 0.12, bin_pos.size)

    gv = (
        GenomeView(
            region=region,
            show_coord_header=True,
            show_grid=True,
            figsize=(12, 9),
        )
        .add_cnv(
            segments=[(6930, 7030, 0.72), (7030, 7110, -0.58), (7110, 7200, 0.02)],
            bin_positions=bin_pos,
            bin_values=bin_val,
        )
        .add_methylation(
            series=[
                {"positions": cpg_pos, "beta": beta_norm, "coverage": cov, "label": "Normal", "color": "#4a7db5"},
                {"positions": cpg_pos, "beta": beta_tum, "coverage": cov, "label": "Tumor", "color": "#e5484d"},
            ]
        )
        .add_conservation(phylop)
        .add_domains(
            [
                (6940, 7010, "Promoter", "#2a9d8f"),
                (6990, 7060, "CTCF", "#f39c12"),  # overlaps Promoter -> auto packs to row 2
                (7070, 7165, "Enhancer", "#8e7cc3"),
            ]
        )
    )

    written = gv.savefig_all(str(tmp_path / "multi"), formats=("png", "svg", "pdf"), dpi=60)
    assert len(written) == 3
    for p in written:
        assert os.path.exists(p) and os.path.getsize(p) > 0
    # Verify editable vector text in SVG (svg.fonttype = 'none')
    svg_text = (tmp_path / "multi.svg").read_text(encoding="utf-8", errors="ignore")
    assert "<text" in svg_text and "Promoter" in svg_text


def test_baf_coverage_diff_and_multipanel_compose(tmp_path):
    import numpy as np
    from igvplot import compose

    region = Region.from_any("chrTest:6,930-7,200")
    pos = np.arange(6940, 7190, 6)
    baf = np.where(pos < 7060, 0.5, 0.88)
    da = np.linspace(10.0, 50.0, region.length)
    db = np.linspace(45.0, 15.0, region.length)

    v1 = (
        GenomeView(region=region, reference=_data("genome.fa"))
        .add_baf(pos, baf)
        .add_coverage_diff(depths_a=da, depths_b=db, normalize=True, labels=("A", "B"))
    )
    v2 = (
        GenomeView(region=region, reference=_data("genome.fa"))
        .add_coverage(_data("sample.bam"), reference=_data("genome.fa"))
        .add_reads(_data("sample.bam"), max_reads=25)
    )
    out = tmp_path / "composed.png"
    compose([v1, v2], ncols=2, theme="editorial", title="Paired Panel").savefig(str(out), dpi=60)
    assert out.exists() and out.stat().st_size > 0


def test_declarative_toml_and_json_config_and_cli(tmp_path):
    import json
    from igvplot import cli, from_config

    bam = _data("sample.bam")
    ref = _data("genome.fa")
    gb = _data("annotation.gb")

    toml_cfg = tmp_path / "locus.toml"
    toml_cfg.write_text(
        f'region = "chrTest:6,930-7,200"\n'
        f'reference = "{ref}"\n'
        f'theme = "nature"\n'
        f'figsize = [10, 6]\n'
        f'[[tracks]]\n'
        f'type = "ideogram"\n'
        f'chrom_length = 20000\n'
        f'[[tracks]]\n'
        f'type = "coverage"\n'
        f'bam_path = "{bam}"\n'
        f'[[tracks]]\n'
        f'type = "reads"\n'
        f'bam_path = "{bam}"\n'
        f'max_reads = 30\n'
        f'[[tracks]]\n'
        f'type = "features"\n'
        f'source = "{gb}"\n',
        encoding="utf-8",
    )
    out_toml = tmp_path / "from_toml.png"
    rc = cli.main(["--config", str(toml_cfg), "-o", str(out_toml), "--dpi", "60"])
    assert rc == 0 and out_toml.exists() and out_toml.stat().st_size > 0

    json_cfg = tmp_path / "locus.json"
    json_cfg.write_text(
        json.dumps(
            {
                "region": "chrTest:6,930-7,200",
                "theme": "minimal",
                "tracks": [
                    {"type": "coverage", "bam_path": bam},
                    {"type": "sites", "sites": {"7000": "C>A"}},
                ],
            }
        ),
        encoding="utf-8",
    )
    out_json = tmp_path / "from_json.png"
    from_config(json_cfg).savefig(str(out_json), dpi=60)
    assert out_json.exists() and out_json.stat().st_size > 0


# --------------------------------------------------------------------------- #
# v0.1.5: External JSON themes, LayoutConfig, and plugin TrackRegistry
# --------------------------------------------------------------------------- #
def test_external_json_theme_roundtrip_and_register(tmp_path):
    from igvplot import THEMES, Theme, get_theme, register_theme

    theme_path = tmp_path / "custom_lab.json"
    custom = get_theme("editorial").with_overrides(name="custom_lab", accent="#0ea5e9")
    custom.to_json(theme_path)

    loaded = Theme.from_file(theme_path)
    assert loaded.name == "custom_lab" and loaded.accent == "#0ea5e9"

    # Direct .json path accepted by get_theme and GenomeView
    assert get_theme(str(theme_path)).accent == "#0ea5e9"

    register_theme("custom_lab", theme_path)
    try:
        assert "custom_lab" in THEMES
        gv = GenomeView(region="chrTest:6,930-7,200", theme="custom_lab")
        gv.add_coverage(_data("sample.bam"))
        out = tmp_path / "custom_theme.png"
        gv.savefig(str(out), dpi=60)
        assert out.exists() and out.stat().st_size > 0
    finally:
        THEMES.pop("custom_lab", None)


def test_plugin_track_registry_and_layout_config(tmp_path):
    from igvplot import LayoutConfig, from_config, list_tracks, register_track, unregister_track

    @register_track("demo_band", default_weight=0.9)
    def _draw_demo_band(ax, region, yval=0.5, color="#3b6ea5"):
        ax.axhline(yval, color=color, lw=2.0)
        ax.set_ylim(0, 1)
        ax.set_yticks([])

    try:
        assert "demo_band" in list_tracks()
        cfg = tmp_path / "plugin.toml"
        cfg.write_text(
            'region = "chrTest:6,930-7,200"\n'
            "[layout]\n"
            "left = 0.12\n"
            "track_spacing = 0.14\n"
            "ruler_nbins = 5\n"
            "show_grid = true\n"
            "[[tracks]]\n"
            'type = "demo_band"\n'
            "yval = 0.7\n"
            'color = "#d94f57"\n',
            encoding="utf-8",
        )
        gv = from_config(cfg)
        assert isinstance(gv.layout, LayoutConfig)
        assert gv.layout.left == pytest.approx(0.12)
        assert gv.layout.track_spacing == pytest.approx(0.14)
        assert gv.layout.ruler_nbins == 5
        out = tmp_path / "plugin.png"
        gv.savefig(str(out), dpi=60)
        assert out.exists() and out.stat().st_size > 0
    finally:
        unregister_track("demo_band")
