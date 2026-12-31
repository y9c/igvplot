# Changelog

All notable changes to **igvplot** are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/); this project adheres to
[Semantic Versioning](https://semver.org/).

## [0.1.10] - 2026-12-31

### Changed
- **Polished `add_coverage_strands`**: masked 0-depth introns out of coloured
  step contours (single clean neutral zero-baseline), added 18% vertical
  headroom, airy translucent fills, and subtle `+` / `−` right-edge indicators.
- **Zero-collision legend + site markers**: automatically elevates figure
  legend above site callout pills when both are present, and sets
  `add_blank(shared_x=False)` with hidden spines so spacer tracks never steal
  the site-marker anchor.
- **Rich 8-track m6A GLORI hero figure**: promoted `gallery_basemod.png`
  (ideogram + sashimi + strand coverage + GLORI A→G/T→C conversion +
  directional m6A lollipops + DRACH motif + paired/spliced reads + opposite-strand
  genes) to the #1 hero showcase on both `README.md` (PyPI) and `docs/index.html`.

## [0.1.9] - 2026-12-31

### Added
- **AI Agent guide (`docs/llms.txt`) & 1-click Copy for AI (.md)**: single-file
  Markdown specification covering coordinates, Python API, all 35+ tracks,
  themes, TOML configs, and CLI, with a header & hero copy button on the docs
  website.
- **Interactive 6-tab hero showcase** on `docs/index.html` and compact 760 px
  thumbnails (`docs/assets/img/thumb/`) for instant gallery grid loads with
  full-resolution lightbox zoom.

### Changed
- **Flattened docs hierarchy (6 → 3 pages)**: consolidated into `Overview`,
  `Gallery (18)`, and `Reference` (with redirects preserving legacy URLs) for
  faster first-screen discovery and higher information density.
- **63% smaller compressed gallery PNGs & compact PyPI README**: automated
  Pillow 256-colour `FASTOCTREE` PNG optimization in `examples/generate_gallery.py`
  (2.1 MB → 784 KB across all 18 figures; `gallery_hero.png` 84 KB → 28 KB) and
  tightened `README.md` into a compact 2-column showcase (~320 KB total on PyPI).

## [0.1.8] - 2026-12-31

### Changed
- **1:1 Nature physical journal dimensions**: updated default `figsize` to
  `(7.2, 4.4)` inches (exact 183 mm Nature double-column width) at `dpi=200`
  (and `4.8 * ncols` for `MultiPanel.compose`) so exported SVG/PDF figures drop
  directly into manuscripts at 100% scale without resizing.
- **Arial-first font stack**: reordered all theme JSONs and `Theme` defaults to
  `["Arial", "Helvetica", "Helvetica Neue", "DejaVu Sans"]`.
- **Nature 5–7 pt regular typography**: calibrated all labels to 5.5–7.0 pt
  regular weight (`normal`), reserving bold strictly for panel letters
  (`a`, `b`, `9.0 pt`), figure titles (`8.5 pt`), and lead-SNP callouts;
  proportionally tuned spine/contour lineweights and marker sizes to 1:1 print
  scale, and lowered `_style_gene_patches` minimum `mutation_scale` to `0.35`
  for crisp multi-level gene tracks on compact heights.

## [0.1.7] - 2026-12-31

### Changed
- **Manuscript-panel publication typography**: raised default font sizes across
  track labels (`11.2pt` bold), range badges (`8.6pt`), axis ticks (`10.5pt`),
  isoform/gene/lollipop/domain labels (`9.2–9.8pt` bold), legends (`9.8pt`),
  panel labels (`18.5pt` bold), and titles (`16.5pt` bold) so figures stay
  effortlessly legible when embedded in single- or double-column journal panels.
- **Smart collision-aware label placement**:
  - `draw_lollipop_track`: automatic 2D horizontal/vertical collision staggering
    with dotted leader lines and automatic y-axis headroom expansion.
  - `draw_domains_track`: automatic inside-or-above placement so narrow cCRE /
    domain capsules never truncate labels.
  - `draw_sites`: ringed callout pins + bordered pills with generous stacking
    margins so adjacent site labels never collide.
- **Modern SnapGene-inspired flat visual craft**:
  - Studio-tinted track bands (`theme.surface`) with crisp hairline bottom/left
    rules and precision `AutoMinorLocator(5)` minor ruler ticks.
  - Clean flat structural bars (`genes`, `isoforms`, `reads`, `ideogram`) with
    zero artificial glossy bevels, micro-breathing gaps between read rows,
    zero-moire rendering at high depth (`>100` rows), and zoom-aware 1-bp
    mismatch bars on wide windows.
  - Luminous 3-stop vertical gradients on quantitative tracks (`coverage`,
    `signal`, `gc`) and translucent veils + pill count badges on sashimi and
    interaction arcs.
- **Batched matplotlib Collections for speed & compact SVG/PDF**:
  - Replaced per-element artist loops with `PolyCollection` / `PatchCollection`
    / `LineCollection` in `draw_base_composition_track`, `draw_sashimi_track`,
    `draw_base_mod_track`, `draw_sites`, `draw_cnv_track`, `draw_ideogram_track`,
    `draw_domains_track`, `draw_heatmap_track`, `add_tads`, `add_bed_features`,
    `add_mod_fraction`, and `add_motifs`, plus `rasterized=True` on bitmap
    gradient strips.

## [0.1.6] - 2026-12-31

### Added
- **Static HTML documentation website** (`docs/` + `scripts/build_docs.py` +
  `.github/workflows/pages.yml`): multi-page editorial docs site with light/dark
  mode, instant `/` search, sticky TOC, copy-code buttons, live JSON theme
  swatches, and an interactive filterable 18-figure gallery with lightbox zoom.
- **Unified batch figure generation** (`examples/generate_gallery.py` +
  `make gallery` / `make docs`): canonical `GALLERY_REGISTRY` with `--list`,
  `--only`, and `--check-readme` to regenerate and verify 100% of README and
  docs figures in one command.
- **Comprehensive bug-audit regression suite** (`tests/test_bug_audit.py`,
  now 107 passing tests).

### Fixed
- **Packaging (Python 3.9/3.10)**: added `"tomli>=2.0; python_version < '3.11'"`
  to `dependencies` so `.toml` configs work on clean Python 3.9/3.10 installs.
- **CLI**: fixed interactive mode (`args.out is None`) calling `plt.show()`
  without rendering; filtered `--sites` / `--highlight-regions` / `--basemod`
  by chromosome (with `chr1` ↔ `1` alias matching); stopped `--config` mode
  from overwriting config `dpi`; wrapped region parsing in error handling.
- **Theme propagation**: `draw_read_track`, `build_legend_items`,
  `draw_coverage_track`, `draw_sashimi_track`, `draw_sites`, `add_scale_bar`,
  `add_tads`, `add_bed_features`, `add_coverage_overlay`, `add_reads_overlay`,
  and `add_variants` now honour the active `Theme` (resolved lazily at render).
- **Reference inheritance & bioinformatics correctness**: `add_coverage`,
  `add_coverage_overlay`, `add_coverage_strands`, `add_coverage_diff`,
  `add_sequence`, and `compute_insert_sizes` now inherit `GenomeView._reference`;
  `Reference.get()` slices from the 4 kb chunk cache; ambiguous `N` bases are
  no longer counted as mismatches/variants; `junction_counts` no longer merges
  distinct boundary-crossing introns; `fetch_reads(max_reads=0)` returns `[]`;
  `compute_coverage(strand=...)` validates and normalises `+`/`-` aliases;
  GFF3 parsers stop at `##FASTA` and split multi-parent `Parent=tx1,tx2` exons.
- **Rendering & input safety**: added safe `_get_renderer()` fallback for
  PDF/SVG/PS backends; guarded all quantitative/heatmap tracks against all-`NaN`
  arrays; clamped BigWig queries to chromosome length; fixed `display_mode="full"`
  row clipping on non-overlapping reads, `color_by="basemod"` intron skipping,
  zero-count sashimi `ZeroDivisionError`, acrocentric ideograms, `MultiPanel`
  legend edge case, and figure/FASTA cleanup in `try...finally`.

## [0.1.5] - 2026-12-30

### Added
- **External JSON themes** (`igvplot/themes/{editorial,nature,dark,minimal}.json`):
  built-in theme palettes are decoupled from Python code into plain JSON files;
  added `Theme.from_file()`, `Theme.to_json()`, `Theme.from_dict()`,
  `register_theme()`, and direct `.json` theme paths in `GenomeView(..., theme=...)`,
  TOML/JSON configs, and CLI `--theme`.
- **Tunable layout configuration** (`igvplot/layout.py`): `LayoutConfig`
  decouples margins, track spacing, ruler tick density, legend columns, grid,
  coordinate header, and panel-label placement from `GenomeView`, exposed via
  `GenomeView(..., layout=...)`, `view.set_layout(...)`, and `[layout]` in
  TOML/JSON configs.
- **Plugin track registry** (`igvplot/registry.py`): `@register_track`,
  `unregister_track`, `get_track`, `list_tracks`, and `GenomeView.add(name, ...)`
  allow third-party/user tracks to plug seamlessly into both Python and
  declarative TOML/JSON configs without editing core library code.

### Changed
- **Modular architecture refactor**: split `MultiPanel`/`compose` into
  `igvplot/compose.py` and `plot_view`/`summary` into `igvplot/convenience.py`,
  and routed `igvplot/config.py` through `view.add(...)` + `LayoutConfig` while
  keeping all existing imports 100% backward-compatible.

## [0.1.4] - 2026-12-30

### Added
- **Multi-panel figure composition**: `igvplot.compose(views, ncols=2, ...)` and
  `MultiPanel` render multiple `GenomeView` panels into one unified publication
  figure with automatic `A`/`B`/`C` panel labels and shared theming.
- **Declarative TOML / JSON configs**: `igvplot.from_config("locus.toml")` and
  CLI `igvplot --config locus.toml -o out.png` (zero extra dependencies on
  Python ≥ 3.11 via `tomllib`).
- **Two additional tracks**:
  - `.add_baf(...)` — B-Allele Frequency (0–1) LOH / allelic imbalance scatter
    with heterozygous band highlighting.
  - `.add_coverage_diff(...)` — bidirectional differential coverage (`A - B`)
    with optional mean-depth normalisation.
- New `gallery_multipanel.png` showcase figure.

### Changed
- **Unified Editorial Design-Token System** (`igvplot/theme.py` + `tracks.py`):
  every track now derives colours from harmonised per-theme semantic tokens
  (`primary`, `accent`, `teal`, `amber`, `plum`, `neutral`, `ld_bins`,
  `heatmap_cmap`, `gain`/`loss`, `conserved`/`accelerated`), eliminating
  mismatched hardcoded hues across tracks.
- **Harmonised visual craft**:
  - `add_domains`: modern translucent tinted capsules with crisp matching borders
    and auto-contrasted ink instead of heavy solid blocks.
  - `add_conservation` & `add_coverage_diff`: translucent fill + crisp stepped
    outline matching coverage/signal tracks.
  - `add_transcripts`: UTRs automatically inherit a soft tint of their CDS hue.
  - `add_ideogram`: neutral centromere hourglass so the red viewport box is the
    clear focal point.
  - `add_cnv`: generous vertical headroom so top segments never touch the
    range badge.

## [0.1.3] - 2026-12-30

### Added
- Four additional publication track types (`igvplot/tracks.py` + `GenomeView`):
  - `.add_methylation(...)` — single- or multi-sample WGBS/EM-seq/Nanopore
    methylation beta-value track with pure-numpy Gaussian kernel smoothing and
    coverage-scaled CpG scatter.
  - `.add_cnv(...)` — copy-number variation log2-ratio bin scatter and coloured
    gain / loss / neutral segments.
  - `.add_conservation(...)` — bidirectional evolutionary conservation track
    (PhyloP / PhastCons positive vs negative shading).
  - `.add_domains(...)` — auto-packed protein domain / cis-regulatory element
    (cCRE) capsules with automatic contrast-aware label ink.
- Editable TrueType vector text export (`svg.fonttype="none"`, `pdf.fonttype=42`,
  `ps.fonttype=42`) so exported SVG/PDF figures remain fully editable in
  Illustrator / Inkscape.
- `GenomeView.savefig_all(prefix, formats=("png", "svg", "pdf"))` one-call
  multi-format export and `GenomeView(..., show_coord_header=True)` coordinate
  header option.
- New `gallery_cancer_epigenome.png` showcase figure.

### Changed
- Heatmap inset colorbar min/max ticks now use concise `_format_scale_val`
  formatting.

## [0.1.2] - 2026-12-30

### Added
- **Theme & customisation system** (`igvplot/theme.py`): structured `Theme`
  dataclass with built-in publication presets (`editorial`/`default`, `nature`,
  `dark`, `minimal`/`mono`), `set_theme()`, `get_theme()`, `list_themes()`,
  `Theme.with_overrides(...)`, per-view `GenomeView(..., theme=..., panel_label=...,
  show_grid=..., track_spacing=...)`, and CLI `--theme`.
- **Six new genomic track types** (`igvplot/tracks.py` + `GenomeView` builders):
  - `.add_ideogram(...)` — chromosome ideogram with Giemsa G-bands, centromere
    pinch, red viewport indicator, and genomic span header (non-shared x-axis).
  - `.add_manhattan(...)` — LocusZoom-style regional association scatter with
    LD $r^2$ colouring, lead-SNP diamond highlight, and significance threshold.
  - `.add_lollipop(...)` — directional stem-and-head needle plots for mutations,
    modifications, and effect sizes.
  - `.add_heatmap(...)` — multi-row genomic signal heatmaps (e.g. cell-type
    ATAC/ChIP-seq) with row labels and inset vertical colorbar.
  - `.add_base_composition(...)` — per-base A/C/G/T stacked composition bars
    computed directly from BAM pileup or precomputed arrays.
  - `.add_transcripts(...)` — GENCODE/IGV-style multi-isoform transcript models
    with full-height CDS, half-height UTR, and directional intron arrows
    (accepts transcript dicts or GTF/GFF3 paths).
- Three new gallery figures (`gallery_gwas_multiomics.png`,
  `gallery_base_composition.png`, `gallery_theme_dark.png`) showcasing the new
  track types and themes.

## [0.1.1] - 2026-12-30

### Added
- Zero-dependency built-in GFF3 / GTF parser (plain or `.gz`) with multi-contig
  selection and `chr1` ↔ `1` contig resolution in `igvplot/features.py` (GenBank
  `.gb.gz` and multi-record GenBank files are also supported).
- True CRAM support (`mode="rc"` with automatic `reference_filename` forwarding)
  and automatic `chr1` ↔ `1` / `chrM` ↔ `MT` contig fallback across BAM/CRAM,
  FASTA, GFF/GenBank, and BigWig.
- Per-site colour support in `draw_sites` so `add_variants(..., color=...)`
  renders variant markers in their designated accent colour.

### Changed
- Replaced `seg.get_aligned_pairs(matches_only=False)` in `igvplot/reads.py`
  with direct O(window) CIGAR-stepping extraction (dramatically faster on long
  PacBio/ONT reads and yields contiguous deletion spans directly).
- Upgraded `sort_by="base"` to IGV-style multiallelic clustering (alt alleles
  grouped by base, then spanning deletions, then reference matches).
- Corrected cubic Bezier control-point height (`h / 0.75`) in `draw_sashimi_track`
  and `draw_interaction_arc` so arc apexes sit cleanly beneath count labels.
- Unified `.gz` input support across all CLI file parsers (`--vcf`, `--bed`,
  `--sites`, `--basemod`, `--highlight-regions`) and preserved `--sites` during
  `--vcf` batch runs.

### Fixed
- `bigWigToBedGraph` fallback now passes `-chrom`, `-start`, and `-end` so
  large whole-genome BigWig files are sliced to the target window instead of
  decompressed in full.
- Closed GenBank file handles via context manager in `features.py` (zero
  `ResourceWarning`).
- Guarded `GenomeView.render()` against empty zero-length regions.
- Suppressed inline group pills during `show_all_bases=True` base-resolution
  zoom so leading base letters are never obscured.
- Updated CI Python test matrix to `3.10`, `3.11`, and `3.12`.

## [0.1.0] - 2026-12-30

### Added
- Minimal IGV-style data-range badges (`[lo - hi]`) on quantitative tracks
  (coverage, signal, GC%, VAF, conversion, mod%, strand coverage).
- Horizontal mini-colorbar for continuous `color_by="mapq"` read tracks.
- Subtle group dividers and inline group pills when `group_by != "none"`.
- Clean 1-based round genomic tick locator (`_OneBasedLocator`) so ruler ticks
  land on round 1-based positions (e.g. `6,950`, `7,000`) instead of `+1` offsets.
- `GenomeView` context-manager support (`with IGV(...) as gv:`) and `.plot()` alias.
- Dedicated `igvplot/parsers.py` module with gzip (`.gz`) and `PathLike` support.
- CLI support for `--color-by tag:NAME`, `--group-by tag:NAME`, `--log-coverage`,
  `--title`, `--sample-seed`, and `--min-feature-length`.
- Separated `release.yml` into `build`, `github-release`, and `pypi-publish` jobs.

### Changed
- Single-row horizontal alignment legend anchored cleanly above the top track
  so it never overlaps reads or titles; translucent framed legends on overlay tracks.
- `add_features` now preserves real GenBank/GFF `SeqFeature.type` values via
  `_IgvBiopythonTranslator`, applies `theme.FEATURE_COLORS` per feature type,
  and labels the gene track (`ylabel="genes"`).
- Batch `PatchCollection` / `LineCollection` rendering for read bodies, clips,
  introns, deletions, and mate links; 4 kb aligned chunk cache in `Reference`.
- Adaptive base-letter font sizing at base resolution and symmetrical
  strand-aware `draw_base_mod_track` layout.
- Updated packaging metadata to PEP 639 (`license = "MIT"` + `license-files`)
  and fixed repository URLs to `https://github.com/y9c/igvplot`.

### Fixed
- Shared x-axis tick wiping: upper axes no longer call `set_xticks([])` and
  bottom `features` tracks keep the genomic ruler visible.
- `mismatch_colors` now works when `reference` is passed as a file path string.
- `_parse_mod_fraction` now extracts the fraction (and optional per-site color)
  from `(strand, label, frac[, color])` tuples instead of reading `strand`.
- `Region.from_string` now preserves underscores and hyphens in contig names
  (e.g. `NC_000001.11`, `HLA-A`).
- Exact `[p, p+1)` per-base step alignment across coverage, signal, VAF, and
  conversion tracks; `add_conversion_fraction` excludes spliced introns from depth.
- `draw_read_track` y-label now reports read count rather than packed row count;
  `draw_sashimi_track` enforces `min_counts`; `add_gc` covers window edges.

## [0.0.1] - 2026-08-29

First public release.

### Changed
- Visual refresh (modern pyGenomeTracks-style look) across every track:
  gradient-filled coverage/GC/signal areas, a filled modern gene bar (recoloured
  from dna_features_viewer's defaults and sized to its track), horizontal track
  labels, a slim in-figure legend band (no more floating outside legend),
  subtler dotted site markers with halo'd labels, softer categorical palette
  for read-group colouring, hairline read edges and receding match letters in
  the base-resolution view.

### Fixed
- Gene/feature track no longer renders as a thin bar in a mostly-empty axis:
  dna_features_viewer reserves a tall annotation canvas by default; the axis is
  now clamped to the feature stack and the bar scaled to fill it.

### Added
- Random, fragment-aware read sampling: when `max_reads` caps a pile in
  `.add_reads` / `fetch_reads`, reads are **randomly sampled across the whole
  region** (not the first-N in coordinate order) and **paired mates are kept
  together** (`sample_seed` makes it reproducible), so both ends of a wide
  window are represented and no fragment is split.
- Spliced reads: reads with CIGAR `N` (intron skips) are drawn as their exon
  blocks with a visible intron gap (plus a thin connecting line), instead of a
  solid bar filling the intron.
- `add_conversion_fraction(bam, reference, ...)` — a strand-aware per-base
  conversion-ratio track (mismatches / depth), the bisulfite / GLORI readout
  that dips to 0% at a protected modification site.
- `mismatch_colors` for `.add_reads`: colour mismatch letters by substitution
  type (`{"A>G": "#e63946"}`) or plain alternate letter (`{"G": "#e63946"}`),
  resolved against the reference when available — used to highlight GLORI
  m6A signals (unmodified A→G / reverse-strand T→C) in the basemod gallery.
- Single-cell / long-read colouring: `color_by="tag:CB"` / `group_by="tag:UB"`
  — categorical read colouring and clustering by any auxiliary BAM tag
  (simple scalar tags auto-collected, or pass `tag_keys` explicitly).
- Input formats: junction BED **or STAR `SJ.out.tab`** (auto-detected) for
  `.add_junctions_bed`; BEDPE arcs via the new `.add_bedpe`; pandas/polars
  Series accepted anywhere an array is.
- `log=True` for `.add_coverage` / `.add_signal` (log1p scaling for
  heavy-tailed coverage and bigwig-style signals).
- Hi-C heatmap (`.add_hic`), TAD boundaries (`.add_tads`), scale bar, BED
  annotations, highlight regions.
- Multi-sample comparison tracks: `.add_reads_overlay`, `.add_sashimi_overlay`
  (ggsashimi-style), `.add_coverage_strands` (strand-specific coverage),
  `.add_junctions_bed` (precomputed junctions), `add_coverage(strand=...)`.
- Generic/utility tracks: `.add_signal` (1-D signal), `.add_gc` (GC content),
  `.add_variants` (VCF/BED variants), `.add_arc` (interaction/loop arcs),
  `.add_track` (custom callback).
- Epitranscriptomics tracks: `.add_variant_fraction` (per-base VAF),
  `.add_mod_fraction` (per-site modification stoichiometry),
  `.add_motifs` (IUPAC motif scan, e.g. `DRACH`).
- Synthetic data generators for RNA modification sequencing:
  `make_m6a_glori_bam.py` (GLORI A→G mutations with spliced reads on reverse
  strand) and `make_m5c_bisulfite_bam.py` (bisulfite C→T mutations), both with
  bidirectional reads and multi-exon gene structures; `visualize_m6a_glori.py`
  demonstrates m6A site highlighting.
- `igvplot.summary(bam, region, reference)` → region QC statistics.
- `python -m igvplot`, `--version`/`-V`, and CLI flags `--coverage-strand`,
  `--variants`, `--gc`; `docs/api.md` + `Makefile` + `.editorconfig`.
- `draw_interaction_arc` primitive and `add_coverage(strand=...)` pileup filter.

### Fixed
- Reference lifecycle: `add_coverage` propagates a reference to later tracks and
  closes a replaced held `Reference`; `add_sequence` closes the fasta it opens.
- `GenomeView.close()` releases a held reference (called from `savefig`).
- Deletions merged into contiguous spans (correct `show_deletion_text` lengths).
- `add_coverage_overlay` no longer scans the BAM twice per sample.
- `_pack_pairs_into_rows` dedup (pairs processed once), IGV "view as pairs".
- `coverage_from_bedgraph` accepts interval tuples; `pathlib.Path` supported
  everywhere; centred `chr:pos` regions; degenerate insert-colormap guard.
- README converted to an image-first gallery; CI adds a ruff lint job and runs
  tests with warnings-as-errors.

### Changed
- Removed the non-track QC histograms (`insert_size_histogram`, `read_length_histogram`
  and the `--insert-length` / `--read-length` CLI modes); the insert-size statistic
  remains available via `igvplot.summary`.

[0.1.5]: https://github.com/y9c/igvplot/releases/tag/v0.1.5
[0.1.4]: https://github.com/y9c/igvplot/releases/tag/v0.1.4
[0.1.3]: https://github.com/y9c/igvplot/releases/tag/v0.1.3
[0.1.2]: https://github.com/y9c/igvplot/releases/tag/v0.1.2
[0.1.1]: https://github.com/y9c/igvplot/releases/tag/v0.1.1
[0.1.0]: https://github.com/y9c/igvplot/releases/tag/v0.1.0
[0.0.1]: https://github.com/y9c/igvplot/releases/tag/v0.0.1
