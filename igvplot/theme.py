"""Central visual theme and external-config design-token system for igvplot.

Built-in themes live as plain JSON files under ``igvplot/themes/*.json`` so
palettes are decoupled from rendering logic. Users can inspect, edit, export
(:meth:`Theme.to_json`), load (:meth:`Theme.from_file`), or register custom
themes (:func:`register_theme`) without touching library code.
"""
from __future__ import annotations

import json
from dataclasses import asdict, dataclass, fields, replace
from os import fspath
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple, Union

import matplotlib as mpl

# --------------------------------------------------------------------------- #
# Backward-compatible flat palette constants (derived from editorial defaults)
# --------------------------------------------------------------------------- #
PRIMARY = "#3b6ea5"
ACCENT = "#d94f57"
TEAL = "#2b9384"
AMBER = "#d98a2b"
PLUM = "#6e5fa8"
ROSE = "#c96b97"
SAGE = "#5a8f49"
SKY = "#4f97b8"

COVERAGE = PRIMARY
COVERAGE_MISMATCH = ACCENT
STRAND_FORWARD = "#c5d6ea"
STRAND_REVERSE = "#5f7d9e"
STRAND_UNKNOWN = "#9aa7b8"
INSERTION = "#334155"
DELETION = ACCENT
SITE = "#94a3b8"
SITE_TEXT = "#64748b"
SASHIMI = ACCENT
TAD = ACCENT
SCALE = "#334155"
BED = "#94a3b8"
HIGH_BG = "#fde68a"
REF_BASE = "#94a3b8"
READ_LINK = "#8d99ae"
GENE_FACE = "#526894"
GENE_EDGE = "#ffffff"
SPINE = "#e2e8f0"
TEXT = "#1e293b"
TEXT_SOFT = "#475569"
GROUP_DIVIDER = "#cbd5e1"

BASE_COLORS = {
    "A": "#2b9384",
    "C": "#3b6ea5",
    "G": "#d98a2b",
    "T": "#d94f57",
    "N": "#94a3b8",
}

BASE_MOD_COLORS = {
    "m6a": "#d94f57",
    "m6am": "#d94f57",
    "m5c": "#3b6ea5",
    "5mc": "#3b6ea5",
    "5mct": "#3b6ea5",
    "5hmc": "#2b9384",
    "m1a": "#6e5fa8",
    "m7g": "#d98a2b",
    "ac4c": "#c96b97",
    "psi": "#64748b",
    "pseudo": "#64748b",
    "nm": "#4f97b8",
    "default": "#94a3b8",
}

CATEGORICAL = [PRIMARY, ACCENT, TEAL, AMBER, PLUM, ROSE, SAGE, SKY]

PAIR_ORIENTATION_COLORS = {
    "FF": PRIMARY,
    "FR": ACCENT,
    "RF": AMBER,
    "RR": PLUM,
    "unpaired": "#b0bac6",
}

FEATURE_COLORS = {
    "gene": "#526894",
    "mrna": TEAL,
    "exon": "#d87a61",
    "cds": PRIMARY,
    "5'utr": AMBER,
    "3'utr": "#e3b35c",
    "utr": AMBER,
    "promoter": "#5a8f49",
    "enhancer": PLUM,
    "intron": "#94a3b8",
    "repeat_region": "#b8c0cc",
    "variation": ACCENT,
    "misc_feature": "#8d99ae",
}


# --------------------------------------------------------------------------- #
# Structured Theme dataclass (JSON-backed, extensible)
# --------------------------------------------------------------------------- #
@dataclass(frozen=True)
class Theme:
    """Cohesive design-token specification for an igvplot figure."""

    name: str = "editorial"
    facecolor: str = "#ffffff"
    axes_facecolor: str = "#ffffff"
    surface: str = "#f8fafc"
    text: str = TEXT
    text_soft: str = TEXT_SOFT
    tick: str = "#64748b"
    spine: str = SPINE
    grid: str = "#f1f5f9"
    badge_bg: str = "#ffffff"
    halo: str = "#ffffff"
    read_edge: str = "#ffffff"
    group_divider: str = GROUP_DIVIDER
    primary: str = PRIMARY
    accent: str = ACCENT
    teal: str = TEAL
    amber: str = AMBER
    plum: str = PLUM
    neutral: str = "#94a3b8"
    coverage: str = PRIMARY
    strand_forward: str = STRAND_FORWARD
    strand_reverse: str = STRAND_REVERSE
    strand_unknown: str = STRAND_UNKNOWN
    transcript_cds: str = PRIMARY
    transcript_utr: str = "#94a3b8"
    transcript_intron: str = "#64748b"
    ideogram_band_light: str = "#eef2f6"
    ideogram_band_dark: str = "#64748b"
    ideogram_border: str = "#94a3b8"
    ideogram_centromere: str = "#cbd5e1"
    ideogram_highlight: str = ACCENT
    gain: str = ACCENT
    loss: str = PRIMARY
    conserved: str = TEAL
    accelerated: str = "#d87a61"
    heatmap_cmap: str = "PuBuGn"
    font_family: Tuple[str, ...] = ("DejaVu Sans", "Helvetica Neue", "Helvetica", "Arial")
    spine_width: float = 0.85
    categorical: Tuple[str, ...] = tuple(CATEGORICAL)

    @property
    def ld_bins(self) -> Tuple[Tuple[float, str], ...]:
        """Five-step LD r^2 colour ramp harmonised to this theme."""
        return (
            (0.8, self.accent),
            (0.6, self.amber),
            (0.4, self.teal),
            (0.2, self.primary),
            (0.0, self.neutral),
        )

    def with_overrides(self, **kwargs) -> "Theme":
        """Return a copy of this theme with selected attributes replaced."""
        return replace(self, **kwargs)

    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> "Theme":
        """Build a :class:`Theme` from a dict (unknown keys are ignored)."""
        if not isinstance(data, dict):
            raise ValueError(f"Theme data must be a JSON object/dict, got {type(data).__name__}")
        valid = {f.name for f in fields(cls)}
        cleaned: Dict[str, Any] = {}
        for k, v in data.items():
            if k not in valid:
                continue
            if k in ("font_family", "categorical") and isinstance(v, list):
                v = tuple(v)
            elif k == "spine_width":
                v = float(v)
            cleaned[k] = v
        return cls(**cleaned)

    @classmethod
    def from_file(cls, path: Union[str, Path]) -> "Theme":
        """Load a :class:`Theme` from a ``.json`` file."""
        p = Path(fspath(path))
        if not p.is_file():
            raise FileNotFoundError(f"Theme file not found: {p}")
        data = json.loads(p.read_text(encoding="utf-8"))
        if not isinstance(data, dict):
            raise ValueError(f"Theme file {p} must contain a JSON object")
        data.setdefault("name", p.stem)
        return cls.from_dict(data)

    def to_dict(self) -> Dict[str, Any]:
        """Serialise this theme to a JSON-friendly dictionary."""
        d = asdict(self)
        d["font_family"] = list(self.font_family)
        d["categorical"] = list(self.categorical)
        return d

    def to_json(self, path: Union[str, Path], indent: int = 2) -> Path:
        """Write this theme to a ``.json`` file for external customisation."""
        p = Path(fspath(path))
        p.write_text(json.dumps(self.to_dict(), indent=indent) + "\n", encoding="utf-8")
        return p


# --------------------------------------------------------------------------- #
# Dynamic theme registry backed by igvplot/themes/*.json
# --------------------------------------------------------------------------- #
_THEMES_DIR = Path(__file__).resolve().parent / "themes"


def _load_builtin_themes() -> Dict[str, Theme]:
    loaded: Dict[str, Theme] = {}
    if _THEMES_DIR.is_dir():
        for fp in sorted(_THEMES_DIR.glob("*.json")):
            t = Theme.from_file(fp)
            loaded[fp.stem.lower()] = t
    if "editorial" not in loaded:
        loaded["editorial"] = Theme(name="editorial")
    loaded["default"] = loaded["editorial"]
    if "minimal" in loaded:
        loaded["mono"] = loaded["minimal"]
    return loaded


THEMES: Dict[str, Theme] = _load_builtin_themes()
_ACTIVE_THEME: Theme = THEMES["default"]


def register_theme(name: str, theme: Union[Theme, Dict[str, Any], str, Path]) -> Theme:
    """Register a custom theme (from a :class:`Theme`, dict, or ``.json`` path)."""
    key = str(name).strip().lower()
    if not key:
        raise ValueError("Theme name must be non-empty")
    if isinstance(theme, Theme):
        obj = theme
    elif isinstance(theme, dict):
        obj = Theme.from_dict({**theme, "name": theme.get("name", key)})
    else:
        obj = Theme.from_file(theme)
    THEMES[key] = obj
    return obj


def get_theme(theme: Optional[Union[str, Path, Theme]] = None) -> Theme:
    """Resolve ``theme`` (preset name, ``.json`` path, :class:`Theme`, or None)."""
    if theme is None:
        return _ACTIVE_THEME
    if isinstance(theme, Theme):
        return theme
    if isinstance(theme, Path) or (isinstance(theme, str) and theme.lower().endswith(".json")):
        return Theme.from_file(theme)
    key = str(theme).lower()
    if key not in THEMES:
        raise ValueError(
            f"Unknown theme {theme!r}; choose from {', '.join(sorted(THEMES))} "
            "or pass a .json theme path"
        )
    return THEMES[key]


def set_theme(theme: Union[str, Path, Theme] = "default") -> Theme:
    """Set the global default :class:`Theme` and apply its matplotlib rcParams."""
    global _ACTIVE_THEME
    resolved = get_theme(theme)
    _ACTIVE_THEME = resolved
    apply_theme(resolved)
    return resolved


def apply_theme(theme: Optional[Union[str, Path, Theme]] = None) -> Theme:
    """Apply matplotlib defaults for ``theme`` (defaults to active theme)."""
    t = get_theme(theme)
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": list(t.font_family),
            "figure.facecolor": t.facecolor,
            "axes.facecolor": t.axes_facecolor,
            "savefig.facecolor": t.facecolor,
            "axes.edgecolor": t.spine,
            "axes.linewidth": t.spine_width,
            "axes.labelcolor": t.text_soft,
            "axes.titlecolor": t.text,
            "text.color": t.text,
            "xtick.color": t.tick,
            "ytick.color": t.tick,
            "xtick.labelsize": 10.5,
            "ytick.labelsize": 9.5,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "legend.frameon": False,
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )
    return t


def list_themes() -> List[str]:
    """Return the names of all registered themes (built-in + user-registered)."""
    return sorted(THEMES.keys())
