"""Regression tests for bugs identified during the v0.1.6 full-codebase audit."""
from __future__ import annotations

import json
import re
import sys
import types

import matplotlib
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
import pysam
import pytest

from igvplot import GenomeView, Region, compose, from_config, get_theme
from igvplot.bigwig import _read_bigwig_with_pybigwig, coverage_from_bedgraph
from igvplot.cli import _parse_basemod, _parse_highlight, _parse_sites, main as cli_main
from igvplot.parsers import _iupac_to_regex, _parse_variants
from igvplot.reads import Read

matplotlib.use("Agg")


@pytest.fixture()
def mini_bam_and_fa(tmp_path):
    """Create a tiny indexed FASTA + sorted/indexed BAM with a known mismatch."""
    fa_path = tmp_path / "ref.fa"
    seq = "ACGT" * 50  # 200 bp
    fa_path.write_text(f">chr1\n{seq}\n", encoding="utf-8")
    pysam.faidx(str(fa_path))

    bam_path = tmp_path / "sample.bam"
    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": len(seq)}]}
    with pysam.AlignmentFile(str(bam_path), "wb", header=header) as out:
        for i in range(6):
            a = pysam.AlignedSegment()
            a.query_name = f"r{i}"
            # Introduce a mismatch at 0-based position 50 (ref='G' -> 'A')
            rseq = list(seq[40:90])
            rseq[10] = "A"
            a.query_sequence = "".join(rseq)
            a.flag = 16 if i % 2 else 0
            a.reference_id = 0
            a.reference_start = 40
            a.mapping_quality = 60
            a.cigartuples = [(0, 50)]
            a.query_qualities = pysam.qualitystring_to_array("I" * 50)
            out.write(a)
    sorted_bam = tmp_path / "sample.sorted.bam"
    pysam.sort("-o", str(sorted_bam), str(bam_path))
    pysam.index(str(sorted_bam))
    return sorted_bam, fa_path


def test_coverage_and_sequence_inherit_view_reference(mini_bam_and_fa, tmp_path):
    bam, fa = mini_bam_and_fa
    view = GenomeView("chr1:35-100", reference=str(fa))
    view.add_coverage(str(bam))
    view.add_sequence()
    fig = view.render()
    try:
        # Coverage axis should have mismatch vlines (LineCollection) because ref was inherited
        cov_ax = fig.axes[0]
        assert len(cov_ax.collections) >= 1
    finally:
        plt.close(fig)
        view.close()


def test_theme_propagates_to_reads_legend_and_legacy_tracks(tmp_path):
    region = Region("chr1", 0, 100)
    reads = [
        Read("r1", 10, 50, is_reverse=False, mapq=60),
        Read("r2", 20, 60, is_reverse=True, mapq=60),
    ]
    bed = tmp_path / "peaks.bed"
    bed.write_text("1\t10\t40\tpk1\t500\n", encoding="utf-8")

    # Apply theme AFTER add_reads to verify lazy theme-aware legend resolution
    view = (
        GenomeView(region)
        .add_reads(reads=reads, color_by="strand", show_all_bases=False)
        .add_scale_bar(20)
        .add_bed_features(str(bed))
        .add_tads([30, 70])
        .set_theme("dark")
    )
    dark = get_theme("dark")
    fig = view.render()
    try:
        # Read bodies should use dark theme strand_forward / strand_reverse
        read_ax = fig.axes[0]
        body_coll = read_ax.collections[0]
        facecolors = [mcolors.to_hex(fc) for fc in body_coll.get_facecolors()]
        assert dark.strand_forward.lower() in facecolors
        assert dark.strand_reverse.lower() in facecolors

        # Figure legend patches must match dark theme strand colors
        assert fig.legends, "expected figure legend"
        leg_cols = [mcolors.to_hex(p.get_facecolor()) for p in fig.legends[0].get_patches()]
        assert dark.strand_forward.lower() in leg_cols
        assert dark.strand_reverse.lower() in leg_cols

        # Scale bar should use dark theme text color, not hardcoded #3d4451
        scale_ax = fig.axes[1]
        assert mcolors.to_hex(scale_ax.patches[0].get_facecolor()) == dark.text.lower()

        # BED track should match chr1 <-> 1 and draw a batched PatchCollection
        bed_ax = fig.axes[2]
        assert len(bed_ax.collections) == 1
    finally:
        plt.close(fig)


def test_all_nan_tracks_render_without_warning_or_crash():
    region = Region("chr1", 0, 50)
    nans = np.full(50, np.nan)
    mat_nan = np.full((3, 50), np.nan)

    view = (
        GenomeView(region)
        .add_coverage(depths=nans)
        .add_signal(nans)
        .add_conservation(nans)
        .add_coverage_diff(depths_a=nans, depths_b=nans)
        .add_heatmap(mat_nan, show_colorbar=False)
    )
    fig = view.render()
    try:
        for ax in fig.axes:
            lo, hi = ax.get_ylim()
            assert np.isfinite(lo) and np.isfinite(hi)
    finally:
        plt.close(fig)


def test_coverage_diff_validates_array_lengths():
    view = GenomeView("chr1:1-50")
    with pytest.raises(ValueError, match="depths_a"):
        view.add_coverage_diff(depths_a=np.zeros(10), depths_b=np.zeros(50))
    with pytest.raises(ValueError, match="depths_b"):
        view.add_coverage_diff(depths_a=np.zeros(50), depths_b=np.zeros(10))


def test_add_sites_coerces_string_keys():
    view = GenomeView("chr1:1-100").add_signal(np.ones(100)).add_sites({"25": "SNP"})
    assert 25 in view.sites
    fig = view.render()
    plt.close(fig)


def test_cli_parsers_filter_by_chromosome_with_alias(tmp_path):
    sites_bed = tmp_path / "sites.bed"
    sites_bed.write_text("chr1\t10\t11\tS1\nchr2\t10\t11\tS2\n1\t20\t21\tS3\n", encoding="utf-8")
    parsed_sites = _parse_sites(str(sites_bed), chrom_filter="chr1")
    assert parsed_sites == {10: "S1", 20: "S3"}

    hl_bed = tmp_path / "hl.bed"
    hl_bed.write_text("chr1\t10\t20\nchr2\t30\t40\n", encoding="utf-8")
    assert _parse_highlight(str(hl_bed), chrom_filter="chr1") == [(10, 20)]

    bm_bed = tmp_path / "bm.bed"
    bm_bed.write_text("chr1\t15\t16\tm6A\t0\t+\nchr2\t15\t16\tm5C\t0\t-\n", encoding="utf-8")
    assert _parse_basemod(str(bm_bed), chrom_filter="chr1") == {15: (1, "m6A")}


def test_cli_config_respects_config_dpi_and_handles_bad_region(mini_bam_and_fa, tmp_path):
    bam, _ = mini_bam_and_fa
    cfg = tmp_path / "plot.json"
    cfg.write_text(
        json.dumps(
            {
                "region": "chr1:35-100",
                "dpi": 77,
                "tracks": [
                    {"type": "coverage_overlay", "samples": [[bam.name, "#3b6ea5", "S1"]]},
                ],
            }
        ),
        encoding="utf-8",
    )
    view = from_config(cfg)
    assert view.dpi == 77
    out_png = tmp_path / "out.png"
    assert cli_main(["--config", str(cfg), "-o", str(out_png)]) == 0
    assert out_png.exists()

    # Bad region string should return exit code 1 cleanly, not raise ValueError
    assert cli_main([str(bam), "not-a-region", "-o", str(tmp_path / "bad.png")]) == 1


def test_cli_interactive_mode_calls_view_show(mini_bam_and_fa, monkeypatch):
    bam, _ = mini_bam_and_fa
    shown = []
    monkeypatch.setattr(GenomeView, "show", lambda self: shown.append(self))
    rc = cli_main([str(bam), "chr1:35-100"])
    assert rc == 0
    assert len(shown) == 1


def test_parse_variants_3col_4col_and_iupac_escape(tmp_path):
    bed = tmp_path / "vars.bed"
    bed.write_text(
        "1\t10\t11\n1\t20\t21\trs123\nchr1\t30\t31\tA\tG\nchr2\t40\t41\tC\tT\n",
        encoding="utf-8",
    )
    parsed = _parse_variants(bed, chrom_filter="chr1")
    assert parsed == {10: "1:11", 20: "rs123", 30: "A>G"}

    pat = re.compile(_iupac_to_regex("DR[A]^C-H"))
    assert pat.search("GA[A]^C-T") is not None


def test_bigwig_clamps_chrom_end_and_matches_contig_alias(monkeypatch):
    region = Region("chr1", 80, 120)
    bg = coverage_from_bedgraph("1\t85\t95\t4.5\n", region, region.length)
    assert bg[5] == 4.5 and bg[0] == 0.0

    # Stub pyBigWig where chrom length is 100 (< region.end=120) and values contain NaN
    class _FakeBW:
        def chroms(self):
            return {"1": 100}

        def values(self, chrom, start, end, numpy=True):
            assert chrom == "1"
            assert start == 80 and end == 100
            arr = np.full(end - start, 3.0)
            arr[0] = np.nan
            return arr

        def close(self):
            pass

    fake_mod = types.ModuleType("pyBigWig")
    fake_mod.open = lambda p: _FakeBW()
    monkeypatch.setitem(sys.modules, "pyBigWig", fake_mod)

    vals = _read_bigwig_with_pybigwig("dummy.bw", region)
    assert vals.shape == (40,)
    assert np.all(np.isfinite(vals))
    assert vals[0] == 0.0 and vals[1] == 3.0 and vals[25] == 0.0


def test_multipanel_ideogram_only_with_legend_does_not_crash():
    v1 = GenomeView("chr1:1-100").add_ideogram(chrom_length=1000).add_legend_items([("x", "#3b6ea5")])
    v2 = GenomeView("chr1:1-100").add_signal(np.ones(100))
    fig = compose([v1, v2], ncols=2).render()
    plt.close(fig)


def test_region_1based_and_centered_validation():
    with pytest.raises(ValueError, match="1-based"):
        Region.from_string("chr1:0-100")
    with pytest.raises(ValueError, match=">= 1"):
        Region.centered("chr1", 0, window=10)
    with pytest.raises(ValueError, match="non-negative"):
        Region.centered("chr1", 10, window=-5)


def test_fragment_sample_zero_and_junction_counts_not_merged(mini_bam_and_fa):
    from igvplot.reads import fetch_reads, junction_counts

    bam, fa = mini_bam_and_fa
    assert fetch_reads(str(bam), "chr1:35-100", max_reads=0) == []

    # Two distinct junctions crossing region.start=100 must NOT be merged
    r1 = Read("a", 50, 150, False, 60, junctions=[(60, 120)])
    r2 = Read("b", 50, 150, False, 60, junctions=[(80, 120)])
    jc = junction_counts([r1, r2], Region("chr1", 100, 150))
    assert jc == {(60, 120): 1, (80, 120): 1}


def test_compute_coverage_strand_aliases_and_N_not_mismatch(tmp_path):
    from igvplot.reads import compute_coverage, fetch_reads

    fa = tmp_path / "n.fa"
    fa.write_text(">chr1\nACGTACGTNN\n", encoding="utf-8")
    pysam.faidx(str(fa))
    bam = tmp_path / "n.bam"
    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 10}]}
    with pysam.AlignmentFile(str(bam), "wb", header=header) as out:
        a = pysam.AlignedSegment()
        a.query_name = "r1"
        a.query_sequence = "ANGTACGTAA"  # pos 1 is read 'N', pos 8-9 are ref 'N'
        a.flag = 16  # reverse strand
        a.reference_id = 0
        a.reference_start = 0
        a.mapping_quality = 60
        a.cigartuples = [(0, 10)]
        a.query_qualities = pysam.qualitystring_to_array("I" * 10)
        out.write(a)
    sbam = tmp_path / "n.s.bam"
    pysam.sort("-o", str(sbam), str(bam))
    pysam.index(str(sbam))

    depths_rev, mism = compute_coverage(str(sbam), "chr1:1-10", reference=str(fa), strand="-")
    assert depths_rev.sum() == 10
    assert mism.sum() == 0  # Neither read 'N' nor ref 'N' is counted as a variant!

    depths_fwd, _ = compute_coverage(str(sbam), "chr1:1-10", strand="+")
    assert depths_fwd.sum() == 0

    with pytest.raises(ValueError, match="Unknown strand"):
        compute_coverage(str(sbam), "chr1:1-10", strand="bogus")

    reads = fetch_reads(str(sbam), "chr1:1-10", reference=str(fa))
    assert reads[0].mismatches == {}


def test_reference_get_uses_chunk_cache_across_boundaries(tmp_path):
    from igvplot.reads import Reference

    fa = tmp_path / "big.fa"
    seq = ("ACGT" * 2050)  # 8200 bp (> 2 chunks of 4096)
    fa.write_text(f">chr1\n{seq}\n", encoding="utf-8")
    pysam.faidx(str(fa))
    with Reference(str(fa)) as ref:
        assert ref.get("chr1", 4090, 4110) == seq[4090:4110]
        assert ref.get("chr1", 0, 8200) == seq
        assert len(ref._chunk_cache) <= 3


def test_gff_fasta_cutoff_and_multi_parent_transcripts(tmp_path):
    from igvplot.features import load_features

    gff = tmp_path / "multi.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "chr1\tsrc\texon\t10\t30\t.\t+\t.\tID=e1;Parent=tx1,tx2\n"
        "chr1\tsrc\texon\t50\t70\t.\t+\t.\tID=e2;Parent=tx1\n"
        "chr1\tsrc\texon\t80\t95\t.\t+\t.\tID=e3;Parent=tx2\n"
        "##FASTA\n"
        ">chr1\n"
        "ACGTACGTACGT\n",
        encoding="utf-8",
    )
    rec = load_features(str(gff), region=Region("chr1", 0, 100))
    assert len(rec.features) == 3

    txs = GenomeView._parse_transcripts_from_gff(str(gff), Region("chr1", 0, 100))
    by_name = {t["name"]: t for t in txs}
    assert set(by_name) == {"tx1", "tx2"}
    assert len(by_name["tx1"]["exons"]) == 2
    assert len(by_name["tx2"]["exons"]) == 2


def test_bedgraph_ignores_nonfinite_values():
    region = Region("chr1", 0, 10)
    bg = coverage_from_bedgraph("chr1\t0\t5\tnan\nchr1\t5\t10\tinf\nchr1\t2\t4\t3.0\n", region, 10)
    assert np.all(np.isfinite(bg))
    assert bg[2] == 3.0 and bg[0] == 0.0 and bg[6] == 0.0


def test_full_mode_nonoverlapping_reads_and_sashimi_zero_count_and_basemod_intron():
    from igvplot.plot import (
        _read_colormap,
        draw_read_track,
        draw_sashimi_overlay_track,
        draw_sashimi_track,
        set_font_size,
    )

    with pytest.raises(ValueError, match="positive"):
        set_font_size(0)
    with pytest.raises(ValueError, match="positive"):
        set_font_size(-4)

    region = Region("chr1", 100, 200)
    # Two reads outside region + one inside: full mode must not leave blank rows
    reads = [
        Read("out1", 0, 50, False, 60),
        Read("in1", 110, 150, False, 60),
        Read("out2", 250, 300, False, 60),
    ]
    fig, (ax1, ax2, ax3) = plt.subplots(3, 1)
    try:
        n_rows = draw_read_track(ax1, reads, region, display_mode="full", show_all_bases=False)
        assert n_rows == 1
        assert ax1.get_ylim() == (0.5, -0.5)

        # Zero-count junctions must not ZeroDivisionError
        draw_sashimi_track(ax2, {(110, 160): 0}, region, min_counts=0)
        draw_sashimi_overlay_track(ax3, [("#3b6ea5", "S1", {(110, 160): 0})], region)
    finally:
        plt.close(fig)

    # Spliced read skipping over pos 150 must NOT be coloured as modified at 150
    spliced = Read("sp", 100, 200, False, 60, junctions=[(130, 170)])
    cfn = _read_colormap("basemod", "viridis", [spliced], basemod_sites={150: (1, "m6A", "#ff0000")})
    assert cfn(0, spliced) != "#ff0000"


def test_draw_sites_and_sequence_work_without_canvas_get_renderer(monkeypatch):
    from igvplot.plot import draw_sequence_track, draw_sites

    region = Region("chr1", 0, 20)
    fig, ax = plt.subplots()
    monkeypatch.setattr(fig.canvas, "get_renderer", None, raising=False)
    monkeypatch.setattr(fig, "_get_renderer", None, raising=False)
    try:
        draw_sequence_track(ax, "ACGT" * 5, region)
        draw_sites([ax], region, {5: "SNP1", 6: "SNP2"})
    finally:
        plt.close(fig)


def test_tracks_validation_and_acrocentric_ideogram():
    region = Region("chr1", 0, 100)
    # Acrocentric ideogram (c0=0) and telocentric (c1=clen)
    fig = (
        GenomeView(region)
        .add_ideogram(chrom_length=1000, centromere=(0, 50))
        .add_ideogram(chrom_length=1000, centromere=(950, 1000))
        .add_base_composition(counts=np.full((100, 4), -2.0))
        .render()
    )
    plt.close(fig)

    with pytest.raises(ValueError, match="ld"):
        GenomeView(region).add_manhattan([10, 20], [5.0, 6.0], ld=[0.5]).render()

    with pytest.raises(ValueError, match="coverage"):
        GenomeView(region).add_methylation([10, 20], [0.5, 0.8], coverage=[10]).render()

    with pytest.raises(ValueError, match="bin_positions"):
        GenomeView(region).add_cnv([], bin_positions=[10, 20], bin_values=[0.1]).render()

    with pytest.raises(ValueError, match="depths length"):
        GenomeView(region).add_coverage(depths=np.zeros(10))


def test_theme_and_config_validation(tmp_path):
    from igvplot.theme import Theme

    bad_theme = tmp_path / "bad.json"
    bad_theme.write_text("[1, 2, 3]", encoding="utf-8")
    with pytest.raises(ValueError, match="JSON object"):
        Theme.from_file(bad_theme)

    custom = tmp_path / "my_palette.json"
    custom.write_text('{"primary": "#123456"}', encoding="utf-8")
    assert Theme.from_file(custom).name == "my_palette"

    bad_cfg = tmp_path / "bad_cfg.json"
    bad_cfg.write_text('{"region": "chr1:1-100", "tracks": [{}]}', encoding="utf-8")
    with pytest.raises(ValueError, match="missing required 'type'"):
        from_config(bad_cfg)
