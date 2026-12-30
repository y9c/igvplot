"""Declarative TOML / JSON track configuration loader for igvplot.

Enables pyGenomeTracks-style reproducible track recipes without writing Python::

    # locus.toml
    region = "chr1:1,000-2,000"
    reference = "genome.fa"
    theme = "editorial"
    figsize = [14, 8]
    dpi = 150
    title = "MYC locus"

    [[tracks]]
    type = "ideogram"
    chrom_length = 20000

    [[tracks]]
    type = "coverage"
    bam_path = "sample.bam"

    [[tracks]]
    type = "reads"
    bam_path = "sample.bam"
    color_by = "strand"
    max_reads = 80

    [[tracks]]
    type = "features"
    source = "annotation.gb"
"""
from __future__ import annotations

import json
from os import fspath
from pathlib import Path
from typing import Any, Dict

from .view import GenomeView

__all__ = ["from_config"]


def _load_dict(path: Path) -> Dict[str, Any]:
    suffix = path.suffix.lower()
    if suffix == ".json":
        return json.loads(path.read_text(encoding="utf-8"))
    if suffix == ".toml":
        try:
            import tomllib  # Python 3.11+
        except ImportError:  # pragma: no cover
            try:
                import tomli as tomllib  # type: ignore
            except ImportError as exc:
                raise RuntimeError(
                    "Reading .toml configs on Python < 3.11 requires 'tomli' "
                    "(pip install tomli) or use a .json config."
                ) from exc
        with open(path, "rb") as fh:
            return tomllib.load(fh)
    raise ValueError(f"Unsupported config format {suffix!r}; expected .toml or .json")


def _resolve_rel(base_dir: Path, value: Any) -> Any:
    """Resolve relative file paths against the config file's directory."""
    if not isinstance(value, str) or not value:
        return value
    p = Path(value)
    if p.is_absolute():
        return value
    candidate = base_dir / p
    return str(candidate) if candidate.exists() else value


_TRACK_DISPATCH = {
    "ideogram": "add_ideogram",
    "coverage": "add_coverage",
    "coverage_strands": "add_coverage_strands",
    "coverage_diff": "add_coverage_diff",
    "reads": "add_reads",
    "sashimi": "add_sashimi",
    "junctions_bed": "add_junctions_bed",
    "bedpe": "add_bedpe",
    "features": "add_features",
    "transcripts": "add_transcripts",
    "sequence": "add_sequence",
    "gc": "add_gc",
    "bed": "add_bed_features",
    "variants": "add_variants",
    "variant_fraction": "add_variant_fraction",
    "conversion_fraction": "add_conversion_fraction",
    "motifs": "add_motifs",
    "base_composition": "add_base_composition",
    "tads": "add_tads",
    "scale": "add_scale_bar",
    "sites": "add_sites",
    "basemods": "add_base_mods",
    "highlight_regions": "add_highlight_regions",
    "domains": "add_domains",
    "cnv": "add_cnv",
    "lollipop": "add_lollipop",
    "arc": "add_arc",
    "blank": "add_blank",
}

_PATH_KEYS = {
    "bam_path", "bam_a", "bam_b", "bigwig", "reference",
    "source", "bed_path", "bedpe_path",
}


def from_config(config_path) -> GenomeView:
    """Build a :class:`~igvplot.GenomeView` from a ``.toml`` or ``.json`` config."""
    path = Path(fspath(config_path)).resolve()
    base_dir = path.parent
    cfg = _load_dict(path)

    if "region" not in cfg:
        raise ValueError(f"Config {path!s} is missing required top-level 'region'")

    view_kwargs: Dict[str, Any] = {
        "region": cfg["region"],
    }
    for key in (
        "figsize", "dpi", "title", "theme", "panel_label",
        "track_spacing", "show_grid", "show_coord_header",
    ):
        if key in cfg:
            val = tuple(cfg[key]) if key == "figsize" else cfg[key]
            view_kwargs[key] = val
    if "reference" in cfg:
        view_kwargs["reference"] = _resolve_rel(base_dir, cfg["reference"])

    view = GenomeView(**view_kwargs)
    if "show_legend" in cfg:
        view.set_legend(bool(cfg["show_legend"]))

    for entry in cfg.get("tracks", []):
        spec = dict(entry)
        ttype = str(spec.pop("type", "")).lower()
        method_name = _TRACK_DISPATCH.get(ttype)
        if method_name is None:
            raise ValueError(
                f"Unknown track type {ttype!r} in {path.name}; "
                f"supported: {', '.join(sorted(_TRACK_DISPATCH))}"
            )
        for pk in _PATH_KEYS:
            if pk in spec:
                spec[pk] = _resolve_rel(base_dir, spec[pk])
        if ttype == "sites" and "sites" in spec:
            spec["sites"] = {int(k): str(v) for k, v in spec["sites"].items()}
        getattr(view, method_name)(**spec)

    return view
