"""Declarative TOML / JSON track configuration loader for igvplot.

Supports built-in tracks, user-registered ``@register_track`` plugins,
external ``.json`` themes, and fine-grained ``[layout]`` tuning::

    region = "chr1:1,000-2,000"
    reference = "genome.fa"
    theme = "editorial"          # or "./custom_theme.json"
    figsize = [14, 8]
    dpi = 150

    [layout]
    left = 0.10
    track_spacing = 0.10
    show_grid = true
    ruler_nbins = 6

    [[tracks]]
    type = "coverage"
    bam_path = "sample.bam"
"""
from __future__ import annotations

import json
from os import fspath
from pathlib import Path
from typing import Any, Dict

from .layout import LayoutConfig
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


_PATH_KEYS = {
    "bam_path", "bam_a", "bam_b", "bigwig", "reference",
    "source", "bed_path", "bedpe_path",
}


def from_config(config_path) -> GenomeView:
    """Build a :class:`~igvplot.GenomeView` from a ``.toml`` or ``.json`` config."""
    path = Path(fspath(config_path)).resolve()
    base_dir = path.parent
    cfg = _load_dict(path)
    if not isinstance(cfg, dict):
        raise ValueError(f"Config {path!s} must be a top-level mapping/object")

    if "region" not in cfg:
        raise ValueError(f"Config {path!s} is missing required top-level 'region'")

    view_kwargs: Dict[str, Any] = {"region": cfg["region"]}
    for key in (
        "figsize", "dpi", "title", "panel_label",
        "track_spacing", "show_grid", "show_coord_header",
    ):
        if key in cfg:
            view_kwargs[key] = tuple(cfg[key]) if key == "figsize" else cfg[key]
    if "theme" in cfg:
        view_kwargs["theme"] = _resolve_rel(base_dir, cfg["theme"])
    if "reference" in cfg:
        view_kwargs["reference"] = _resolve_rel(base_dir, cfg["reference"])
    if "layout" in cfg and isinstance(cfg["layout"], dict):
        view_kwargs["layout"] = LayoutConfig.from_dict(cfg["layout"])

    view = GenomeView(**view_kwargs)
    if "show_legend" in cfg:
        view.set_legend(bool(cfg["show_legend"]))

    raw_tracks = cfg.get("tracks", [])
    if not isinstance(raw_tracks, list):
        raise ValueError(f"Config {path!s} 'tracks' must be a list of track tables")

    for entry in raw_tracks:
        if not isinstance(entry, dict):
            raise ValueError(f"Each track entry in {path!s} must be a mapping/object")
        spec = dict(entry)
        ttype = str(spec.pop("type", "")).strip().lower()
        if not ttype:
            raise ValueError(f"Track entry in {path!s} is missing required 'type'")
        for pk in _PATH_KEYS:
            if pk in spec:
                spec[pk] = _resolve_rel(base_dir, spec[pk])
        if "samples" in spec and isinstance(spec["samples"], list):
            resolved_samples = []
            for item in spec["samples"]:
                if isinstance(item, (list, tuple)) and len(item) >= 1:
                    resolved_samples.append(
                        (_resolve_rel(base_dir, item[0]), *item[1:])
                    )
                else:
                    resolved_samples.append(item)
            spec["samples"] = resolved_samples
        if ttype == "sites" and "sites" in spec:
            spec["sites"] = {int(k): str(v) for k, v in spec["sites"].items()}
        view.add(ttype, **spec)

    return view
