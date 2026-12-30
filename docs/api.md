# igvplot API reference

`igvplot` renders IGV-style genomic tracks in matplotlib on shared x-axes. All
coordinates are **0-based, half-open** internally; human regions (`chr1:1,000-2,000`)
are 1-based inclusive.

## Quick start

```python
import igvplot
from igvplot import IGV, GenomeView, plot_view, summary

# one-call
view = plot_view(bam_path="sample.bam", region="chr1:1,000-2,000",
                 features="annotation.gb", reference="genome.fa",
                 sites={1050: "m6A"}, sashimi=True, out_path="locus.png")

# fluent builder (IGV == GenomeView == AlignmentView)
igv = IGV("chr1:1,000-2,000", reference="genome.fa")   # dpi=120, figsize=(14,7)
igv.add_coverage("rna.bam").add_reads("rna.bam", color_by="readgroup",
                 group_by="pairOrientation", view_as_pairs=True, link_mates=True)
igv.add_sashimi("rna.bam").add_features("annotation.gb", min_feature_length=3)
igv.add_sites({1050: "m6A"}).add_base_mods({1050: (1, "m6A")})
igv.savefig("locus.png")          # or igv.plot()/igv.figure -> Figure; igv.show()
```

## Regions

```python
from igvplot import Region
Region("chr1", 999, 2000)                     # 0-based, half-open
Region.from_string("chr1:1,000-2,000")        # 1-based inclusive
Region.from_any("chr1:1,000-2,000")           # str | (chrom,start,end) | Region
Region.from_string("chr1:5000", window=100)   # centred 'chr:pos' (window each side)
Region.centered("chr1", 5000, window=100)
r.chrom, r.start, r.end, r.length
```


## Track methods (`GenomeView` / `IGV`)

Each returns `self` for chaining; call order = top-to-bottom stack order.

### Alignment
| Method | Notes |
| --- | --- |
| `add_reads(bam_path=None, reads=None, reference=None, min_mapq=0, max_reads=None, keep_duplicates=False, keep_secondary=False, paint_base_letters=True, base_fontsize=11.0, color_by="strand", colormap="viridis", link_mates=False, group_by="none", show_soft_clips=False, display_mode="expanded", view_as_pairs=False, highlight=None, sampling_window=0, max_per_window=0, show_all_bases=None, sort_by="start", show_insertion_text=False, show_deletion_text=False, basemod_sites=None, sort_base_pos=None, mismatch_colors=None, weight=3.5, sample_seed=None)` | stacked read pileup. `mismatch_colors` colours mismatch letters by substitution type (`"A>G"`) or alternate letter, resolved against `reference` when available. When `max_reads` caps the pile, reads are **randomly sampled across the region** (not the first-N) keeping paired mates together; `sample_seed` makes that reproducible. Spliced reads (CIGAR `N`) are drawn as exon blocks with a visible intron gap |
| `add_reads_overlay(samples, reference=None, min_mapq=0, max_reads=None, weight=3.0, label="reads", paint_base_letters=True)` | `samples=[(bam,color,label),...]`, per-sample colour |
| `bam(bam_path, reference=None, coverage=True, reads=True, **read_kwargs)` | convenience: coverage + reads |

`color_by`: `strand` · `firstOfPairStrand` · `pairOrientation` · `mapq` · `insert`/`tlen` · `unexpectedPair` · `readgroup` · `proper` · `mate` · `basemod` · `none`.
`group_by`: `none` · `strand` · `readgroup` · `proper` · `mate` · `firstOfPairStrand` · `pairOrientation` · `insert`.
`display_mode`: `expanded` · `squished` · `full`. `sort_by`: `start` · `strand` · `mapq` · `insert` · `mate_start` · `name`.

### Coverage
| Method | Notes |
| --- | --- |
| `add_coverage(bam_path=None, bigwig=None, depths=None, reference=None, min_mapq=0, strand=None, weight=1.0, fill_color=..., ylabel="depth", ymax=None)` | per-base depth (+variant pile) |
| `add_coverage_overlay(samples, reference=None, min_mapq=0, weight=1.2, ymax=None, label="coverage")` | overlaid areas `[(bam,color,label),...]` |
| `add_coverage_strands(bam_path, reference=None, min_mapq=0, weight=1.4, forward_color=..., reverse_color=..., ylabel="depth", ymax=None)` | sense/antisense |

### Splicing
| Method | Notes |
| --- | --- |
| `add_sashimi(bam_path=None, reads=None, min_counts=1, arc_color=..., weight=1.2)` | junction arcs from CIGAR `N` |
| `add_sashimi_overlay(samples, reference=None, min_counts=1, weight=1.6)` | comparison, `[(bam,color,label),...]` |
| `add_junctions_bed(bed_path, arc_color=..., weight=1.2, label="junction")` | precomputed junctions (no BAM) |

### Annotation / sequence / signal
| Method | Notes |
| --- | --- |
| `add_features(source=None, weight=1.2, plot_kwargs=None, feature_types=None, min_feature_length=0)` | genes via `dna_features_viewer` |
| `add_sequence(reference, weight=0.5)` | reference bases |
| `add_gc(reference=None, window=50, step=10, color=..., ylabel="GC%", weight=0.8)` | GC content |
| `add_signal(values, color=..., ylabel="signal", ymax=None, weight=1.0)` | numeric array, length = region.length |
| `add_variants(source, color=...)` | mark VCF/BED variants |
| `add_variant_fraction(bam_path, reference=None, min_mapq=0, color=..., weight=1.0, label="VAF")` | per-base allelic fraction |
| `add_conversion_fraction(bam_path, reference=None, min_mapq=0, color=..., weight=1.0, max_reads=None, label="conversion", sample_seed=None)` | per-base conversion ratio (mismatch/depth), strand-aware — the bisulfite/GLORI readout; 0% at a protected modification site |
| `add_mod_fraction(sites, color=..., ymax=1.0, weight=1.0, label="mod%")` | per-site stoichiometry bars |
| `add_motifs(motif, reference=None, color=..., weight=0.7, label="motif", max_hits=500)` | IUPAC motif scan (e.g. `DRACH`) |
| `add_arc(pairs, color=..., weight=2.0, label="interaction", max_height=1.0)` | interaction/loop arcs `(start,end[,strength])` |
| `add_bed_features(bed_path, weight=1.0, color=..., feature_type="annotation")` | BED/narrowPeak |

### Multi-omics, GWAS & isoforms
| Method | Notes |
| --- | --- |
| `add_ideogram(chrom_length=None, bands=None, centromere=None, ylabel=None, show_coords=True, weight=0.48)` | chromosome ideogram with G-bands, centromere, and viewport box |
| `add_manhattan(positions, values, is_pvalue=False, ld=None, threshold=None, lead_pos=None, lead_label=None, color=None, ylabel="-log10(P)", ymax=None, weight=1.8)` | LocusZoom-style regional association scatter with LD $r^2$ colouring |
| `add_lollipop(sites, color=None, ylabel="score", ymax=None, ymin=None, baseline=0.0, size_scale=1.0, show_labels=True, weight=1.3)` | stem-and-head needle plot (single or bidirectional) |
| `add_heatmap(matrix, row_labels=None, cmap="viridis", vmin=None, vmax=None, ylabel="", interpolation="nearest", show_colorbar=True, weight=2.0)` | multi-row `(n_rows, n_bins)` signal heatmap with inset colorbar |
| `add_base_composition(bam_path=None, counts=None, min_mapq=0, min_base_quality=0, normalize=True, min_depth=1, base_colors=None, ylabel="bases", show_legend=True, weight=1.2)` | stacked per-base A/C/G/T composition bars |
| `add_transcripts(source, cds_color=None, utr_color=None, intron_color=None, ylabel="isoforms", show_labels=True, weight=1.3)` | GENCODE/IGV multi-isoform models (CDS + half-height UTR + intron arrows; dicts or GTF/GFF3) |
| `add_methylation(positions=None, beta=None, coverage=None, series=None, smooth=True, bandwidth=None, show_points=True, fill_under=True, ylabel="methylation", weight=1.5)` | single- or multi-sample WGBS/Nanopore CpG beta curves with Gaussian kernel smoothing |
| `add_cnv(segments, bin_positions=None, bin_values=None, gain_threshold=0.25, loss_threshold=-0.25, ylabel="log2(CN)", ylim=None, weight=1.4)` | CNV log2-ratio bin scatter and coloured gain/loss/neutral segments |
| `add_conservation(scores, pos_color="#2a9d8f", neg_color="#e07a5f", ylabel="PhyloP", ymax=None, ymin=None, weight=1.1)` | bidirectional evolutionary conservation (conserved > 0 above, accelerated < 0 below) |
| `add_domains(domains, ylabel="elements", weight=0.85)` | auto-packed translucent editorial domain / cCRE capsules with theme-matched ink |
| `add_baf(positions, baf, het_color=None, shift_color=None, het_band=0.15, ylabel="BAF", weight=1.2)` | B-allele frequency (0–1) scatter with heterozygous band & LOH shift accent |
| `add_coverage_diff(bam_a=None, bam_b=None, depths_a=None, depths_b=None, normalize=False, labels=None, ylabel="Δdepth", weight=1.3)` | bidirectional differential coverage (`A - B`) with optional mean-depth normalisation |

### Multi-panel, Layout, Plugins & Declarative Configs
- `igvplot.compose(views, ncols=2, figsize=None, dpi=130, title=None, theme=None, panel_labels=True)` → `MultiPanel` with `.render()`, `.savefig()`, `.savefig_all()`.
- `igvplot.LayoutConfig(left=0.09, right=0.99, bottom=0.08, top=0.96, track_spacing=0.08, ruler_nbins=8, show_grid=False, show_coord_header=False, show_ruler=True, ...)` — pass via `GenomeView(..., layout=...)` or tune fluently with `view.set_layout(...)`.
- `@igvplot.register_track(name, default_weight=1.0, shared_x=True)` — register custom track renderers usable via `view.add(name, ...)` and TOML/JSON `[[tracks]] type = name`.
- `Theme.from_file("my_theme.json")` / `Theme.to_json(...)` / `igvplot.register_theme(name, path_or_theme)` — built-in presets live as editable JSON files under `igvplot/themes/*.json`.
- `igvplot.from_config("locus.toml")` (or `.json`) → `GenomeView`; also available via `igvplot --config locus.toml -o out.png`.

### Hi-C / domains / markers
| Method | Notes |
| --- | --- |
| `add_hic(matrix, cmap="Reds", vmin=None, vmax=None, weight=3.0, ylabel="Hi-C contact", interpolation="nearest")` | dense `(n,n)` contact map |
| `add_tads(boundaries, color=..., label="TAD")` | domain boundaries |
| `add_scale_bar(window_bp=None, label=None, weight=0.3)` | scale bar |
| `add_sites(sites)` | `{0-based pos: label}` markers across all tracks |
| `add_base_mods(sites, weight=0.5)` | strand-aware mod markers |
| `add_highlight_regions(regions, color=..., alpha=0.3)` | shade `(start,end[,color,alpha])` |
| `add_blank(weight=0.3, label=None)` | spacer |
| `add_track(callback, weight=1.0)` | fully custom `callback(ax, region)` |

### Figure controls
`set_title(text)` · `set_legend(bool)` · `add_legend_items(items)` · `figure` (property) ·
`plot()` / `render(fig=None)` → `Figure` · `savefig(path, dpi=None, **kw)` · `show()` ·
`close()` · `repr`.

## Reading data & stats

```python
from igvplot import fetch_reads, compute_coverage, compute_insert_sizes, variant_allele_fraction, summary
reads   = fetch_reads("sample.bam", region, reference="genome.fa", min_mapq=20, max_reads=500)
depths, mism = compute_coverage("sample.bam", region, reference="genome.fa", strand="forward")
sizes   = compute_insert_sizes("sample.bam", region)
vaf, depth, alt = variant_allele_fraction("sample.bam", "chr1", 1050, reference="genome.fa")
stats   = summary("sample.bam", region, reference="genome.fa")
# stats: region, n_reads, n_reverse, n_mismatches, n_insertions, n_deletions,
#        n_junctions, mean_depth, max_depth, n_variant_positions,
#        insert_median, insert_mean
```

`Read` dataclass fields: `name, aleft, aright, is_reverse, mapq, mismatches, bases,
insertions, deletions, junctions, paired, properly_paired, pairend_first, pairend_second,
mate_is_reverse, mate_chrom, mate_start, insert_size, read_group, clip_left, clip_right`.

## Styling & Themes

```python
from igvplot import Theme, set_theme, get_theme, list_themes, set_font_size, apply_theme, BASE_COLORS
set_theme("nature")            # presets: "editorial"/"default", "nature", "dark", "minimal"/"mono"
custom = get_theme("dark").with_overrides(accent="#38bdf8")
set_font_size(12)              # scale every label (8 = default design)
apply_theme()                  # apply matplotlib defaults (auto on render)
```

## Command line

```bash
igvplot sample.bam chr1:1,000-2,000 -o locus.png \
    --features annotation.gb -r genome.fa --sites sites.bed \
    --sashimi --link-mates --view-as-pairs --color-by pairOrientation --group-by strand \
    --coverage-strand --variants variants.vcf --gc --show-sequence
igvplot sample.bam --vcf variants.vcf -r genome.fa --window 100 --sort-by-variant --vaf
igvplot --version
```

## Extras
- `pyBigWig`/`bigWigToBedGraph` BigWig coverage (`add_coverage(bigwig=...)`).
- `feature_types` / `min_feature_length` on `add_features` filter the gene track
  by real GenBank/GFF feature types (e.g. `{"gene", "CDS", "exon"}`) and
  minimum bp length.
- `GenomeView` supports the context-manager protocol (`with IGV(...) as gv:`)
  and `gv.plot()` as an alias for `gv.render()`.
