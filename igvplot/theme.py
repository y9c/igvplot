"""Central visual theme and customisation system for igvplot figures.

Provides both flat module-level palette constants (for backward compatibility)
and a structured :class:`Theme` dataclass with built-in publication presets:

- ``"default"`` / ``"editorial"`` — clean white canvas, muted steel/coral/teal
- ``"nature"`` — NPG-inspired high-contrast journal palette
- ``"dark"`` — modern dark slate canvas for dark slides and web dashboards
- ``"minimal"`` / ``"mono"`` — crisp monochrome with a single red accent

Activate a preset globally via :func:`set_theme`, or per figure via
``GenomeView(..., theme="dark")`` / ``GenomeView(..., theme=Theme(...))``.
"""
from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Dict, List, Optional, Tuple, Union

import matplotlib as mpl

# --------------------------------------------------------------------------- #
# Default palette constants (kept for backward compatibility)
# --------------------------------------------------------------------------- #
COVERAGE = "#4a7db5"           # aligned coverage area (gradient base colour)
COVERAGE_MISMATCH = "#e5484d"  # "variant pile" ticks
STRAND_FORWARD = "#ccd9ec"     # forward-strand reads (pale steel blue)
STRAND_REVERSE = "#6b84a3"     # reverse-strand reads (slate blue)
STRAND_UNKNOWN = "#9aa7b8"
INSERTION = "#334155"          # '+' insertion marker
DELETION = "#e5484d"           # red deletion connector
SITE = "#94a3b8"               # vertical site markers (subtle slate)
SITE_TEXT = "#64748b"          # site label text
SASHIMI = "#e5484d"            # splice-junction arcs
TAD = "#e5484d"                # TAD boundary triangles
SCALE = "#3d4451"
BED = "#94a3b8"
HIGH_BG = "#ffe08a"
REF_BASE = "#9aa5b1"
READ_LINK = "#8d99ae"
GENE_FACE = "#5e6fa3"
GENE_EDGE = "#ffffff"
SPINE = "#dbe1e8"
TEXT = "#3d4451"
TEXT_SOFT = "#57606a"
GROUP_DIVIDER = "#cbd5e1"

# Nucleotide base letters (mismatch / sequence row).
BASE_COLORS = {
    "A": "#2a9d8f",
    "C": "#2f86eb",
    "G": "#f39c12",
    "T": "#e0492f",
    "N": "#9e9e9e",
}

# Base-modification (m6A / m5C / …) colours, keyed on substring match.
BASE_MOD_COLORS = {
    "m6a": "#e63946",
    "m6am": "#e63946",
    "m5c": "#457b9d",
    "5mc": "#457b9d",
    "5mct": "#457b9d",
    "5hmc": "#2a9d8f",
    "m1a": "#9b5de5",
    "m7g": "#f4a261",
    "ac4c": "#e76f51",
    "psi": "#7f8c8d",
    "pseudo": "#7f8c8d",
    "nm": "#00b4d8",
    "default": "#9e9e9e",
}

# Modern muted categorical palette (read-group / group colouring).
CATEGORICAL = [
    "#4a7db5",  # steel blue
    "#e5484d",  # soft red
    "#2a9d8f",  # teal
    "#f39c12",  # amber
    "#8e7cc3",  # muted violet
    "#e78ac3",  # rose
    "#66a61e",  # green
    "#a0693a",  # sienna
    "#00b4d8",  # cyan
    "#7f8c8d",  # grey
]

# Harmonised pair-orientation palette.
PAIR_ORIENTATION_COLORS = {
    "FF": "#3b76b0",
    "FR": "#d94f57",
    "RF": "#e08e36",
    "RR": "#846bb5",
    "unpaired": "#b0b8c4",
}

# Default feature-type colours for the gene/feature track.
FEATURE_COLORS = {
    "gene": "#5e6fa3",      # indigo slate
    "mrna": "#2a9d8f",      # teal
    "exon": "#e07a5f",      # terracotta / coral
    "cds": "#3d5a80",       # deep steel blue
    "5'utr": "#f4a261",     # warm amber
    "3'utr": "#e9c46a",     # soft gold
    "utr": "#f4a261",       # warm amber
    "promoter": "#81b29a",  # sage green
    "enhancer": "#e76f51",  # burnt orange
    "intron": "#9aa5b1",    # cool grey
    "repeat_region": "#b8b8b8",
    "variation": "#e5484d", # soft red
    "misc_feature": "#8d99ae",
}


# --------------------------------------------------------------------------- #
# Structured Theme dataclass + presets
# --------------------------------------------------------------------------- #
@dataclass(frozen=True)
class Theme:
    """Cohesive visual specification for an igvplot figure."""

    name: str = "editorial"
    facecolor: str = "#ffffff"
    axes_facecolor: str = "#ffffff"
    text: str = TEXT
    text_soft: str = TEXT_SOFT
    tick: str = "#8a94a6"
    spine: str = SPINE
    grid: str = "#eef2f6"
    badge_bg: str = "#ffffff"
    halo: str = "#ffffff"
    read_edge: str = "#ffffff"
    group_divider: str = GROUP_DIVIDER
    coverage: str = COVERAGE
    accent: str = SASHIMI
    strand_forward: str = STRAND_FORWARD
    strand_reverse: str = STRAND_REVERSE
    strand_unknown: str = STRAND_UNKNOWN
    transcript_cds: str = "#3d5a80"
    transcript_utr: str = "#94a3b8"
    transcript_intron: str = "#64748b"
    ideogram_band_light: str = "#e2e8f0"
    ideogram_band_dark: str = "#64748b"
    ideogram_border: str = "#94a3b8"
    ideogram_highlight: str = "#e5484d"
    font_family: Tuple[str, ...] = ("DejaVu Sans", "Helvetica Neue", "Helvetica", "Arial")
    spine_width: float = 0.9
    categorical: Tuple[str, ...] = tuple(CATEGORICAL)

    def with_overrides(self, **kwargs) -> "Theme":
        """Return a copy of this theme with selected attributes replaced."""
        return replace(self, **kwargs)


THEMES: Dict[str, Theme] = {
    "default": Theme(name="editorial"),
    "editorial": Theme(name="editorial"),
    "nature": Theme(
        name="nature",
        facecolor="#ffffff",
        axes_facecolor="#ffffff",
        text="#1f2937",
        text_soft="#4b5563",
        tick="#6b7280",
        spine="#d1d5db",
        grid="#f3f4f6",
        badge_bg="#ffffff",
        halo="#ffffff",
        read_edge="#ffffff",
        group_divider="#cbd5e1",
        coverage="#3c5488",
        accent="#e64b35",
        strand_forward="#b8cde0",
        strand_reverse="#3c5488",
        strand_unknown="#9ca3af",
        transcript_cds="#3c5488",
        transcript_utr="#8491b4",
        transcript_intron="#4b5563",
        ideogram_highlight="#e64b35",
        spine_width=0.8,
        categorical=(
            "#3c5488", "#e64b35", "#00a087", "#4dbbd5", "#f39b7f",
            "#8491b4", "#91d1c2", "#dc0000", "#7e6148", "#b09c85",
        ),
    ),
    "dark": Theme(
        name="dark",
        facecolor="#0f172a",
        axes_facecolor="#0f172a",
        text="#f1f5f9",
        text_soft="#94a3b8",
        tick="#94a3b8",
        spine="#334155",
        grid="#1e293b",
        badge_bg="#1e293b",
        halo="#0f172a",
        read_edge="#0f172a",
        group_divider="#475569",
        coverage="#60a5fa",
        accent="#f87171",
        strand_forward="#60a5fa",
        strand_reverse="#334155",
        strand_unknown="#475569",
        transcript_cds="#60a5fa",
        transcript_utr="#475569",
        transcript_intron="#94a3b8",
        ideogram_band_light="#1e293b",
        ideogram_band_dark="#64748b",
        ideogram_border="#475569",
        ideogram_highlight="#f87171",
        spine_width=0.9,
        categorical=(
            "#60a5fa", "#f87171", "#2dd4bf", "#fbbf24", "#a78bfa",
            "#f472b6", "#4ade80", "#fb923c", "#38bdf8", "#94a3b8",
        ),
    ),
    "minimal": Theme(
        name="minimal",
        facecolor="#ffffff",
        axes_facecolor="#ffffff",
        text="#18181b",
        text_soft="#52525b",
        tick="#71717a",
        spine="#d4d4d8",
        grid="#f4f4f5",
        badge_bg="#ffffff",
        halo="#ffffff",
        read_edge="#ffffff",
        group_divider="#d4d4d8",
        coverage="#52525b",
        accent="#dc2626",
        strand_forward="#d4d4d8",
        strand_reverse="#52525b",
        strand_unknown="#a1a1aa",
        transcript_cds="#27272a",
        transcript_utr="#a1a1aa",
        transcript_intron="#71717a",
        ideogram_highlight="#dc2626",
        spine_width=0.75,
        categorical=(
            "#27272a", "#dc2626", "#71717a", "#a1a1aa", "#52525b",
            "#3f3f46", "#d4d4d8", "#18181b",
        ),
    ),
}
THEMES["mono"] = THEMES["minimal"]

_ACTIVE_THEME: Theme = THEMES["default"]


def get_theme(theme: Optional[Union[str, Theme]] = None) -> Theme:
    """Resolve ``theme`` (name, :class:`Theme`, or None -> active global theme)."""
    if theme is None:
        return _ACTIVE_THEME
    if isinstance(theme, Theme):
        return theme
    key = str(theme).lower()
    if key not in THEMES:
        raise ValueError(
            f"Unknown theme {theme!r}; choose from {', '.join(sorted(THEMES))}"
        )
    return THEMES[key]


def set_theme(theme: Union[str, Theme] = "default") -> Theme:
    """Set the global default :class:`Theme` and apply its matplotlib rcParams."""
    global _ACTIVE_THEME
    resolved = get_theme(theme)
    _ACTIVE_THEME = resolved
    apply_theme(resolved)
    return resolved


def apply_theme(theme: Optional[Union[str, Theme]] = None) -> Theme:
    """Apply matplotlib defaults for ``theme`` (defaults to active theme).

    Called at the start of :meth:`igvplot.GenomeView.render` so a single
    coherent style is used whether you call ``plot_view``, the builder API, or
    the CLI. Idempotent.
    """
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
            "xtick.labelsize": 9,
            "ytick.labelsize": 8,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "legend.frameon": False,
            # Keep text editable as true vector text in Illustrator / Inkscape
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )
    return t


def list_themes() -> List[str]:
    """Return the names of available built-in theme presets."""
    return sorted(THEMES.keys())
