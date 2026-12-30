"""Central visual theme and design-token system for igvplot figures.

All tracks — alignment, coverage, epitranscriptomics, GWAS, cancer CNV/BAF,
methylation, conservation, domains, and isoforms — pull from the same
perceptually harmonised semantic tokens on :class:`Theme`, so every figure
reads as one cohesive, publication-grade design regardless of how many track
types are stacked together.

Built-in presets:
- ``"editorial"`` / ``"default"`` — crisp white canvas, deep steel blue,
  rose-coral, pine-teal, warm amber, smoked plum (harmonised saturation & L*)
- ``"nature"`` — NPG-inspired high-contrast journal palette
- ``"dark"`` — GitHub-dark / slate canvas with luminous, balanced accents
- ``"minimal"`` / ``"mono"`` — refined monochrome with a single crimson accent
"""
from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Dict, List, Optional, Tuple, Union

import matplotlib as mpl

# --------------------------------------------------------------------------- #
# Harmonised default palette constants (backward compatible)
# --------------------------------------------------------------------------- #
PRIMARY = "#3b6ea5"            # deep steel blue (coverage, main signal)
ACCENT = "#d94f57"             # rose coral (variants, sashimi, gain, alerts)
TEAL = "#2b9384"               # pine teal (conserved, positive/secondary)
AMBER = "#d98a2b"              # warm amber (highlights, regulatory)
PLUM = "#6e5fa8"               # smoked violet (lead SNP, enhancers)
ROSE = "#c96b97"               # muted rose
SAGE = "#5a8f49"               # botanical green
SKY = "#4f97b8"                # slate sky

COVERAGE = PRIMARY
COVERAGE_MISMATCH = ACCENT
STRAND_FORWARD = "#c5d6ea"     # soft steel tint
STRAND_REVERSE = "#5f7d9e"     # slate blue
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

# Harmonised nucleotide base colours (consistent perceived luminance)
BASE_COLORS = {
    "A": "#2b9384",  # pine teal
    "C": "#3b6ea5",  # steel blue
    "G": "#d98a2b",  # warm amber
    "T": "#d94f57",  # rose coral
    "N": "#94a3b8",  # cool slate
}

# Base-modification (m6A / m5C / …) colours, keyed on substring match.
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

# Harmonised 8-colour categorical palette (balanced saturation & luminance).
CATEGORICAL = [
    PRIMARY,  # steel blue
    ACCENT,   # rose coral
    TEAL,     # pine teal
    AMBER,    # warm amber
    PLUM,     # smoked plum
    ROSE,     # muted rose
    SAGE,     # botanical green
    SKY,      # slate sky
]

# Harmonised pair-orientation palette.
PAIR_ORIENTATION_COLORS = {
    "FF": PRIMARY,
    "FR": ACCENT,
    "RF": AMBER,
    "RR": PLUM,
    "unpaired": "#b0bac6",
}

# Default feature-type colours for the gene/feature track.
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
# Structured Theme dataclass (semantic design tokens)
# --------------------------------------------------------------------------- #
@dataclass(frozen=True)
class Theme:
    """Cohesive design-token specification for an igvplot figure."""

    name: str = "editorial"
    # Surfaces & typography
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

    # Core semantic hues (shared across ALL track types)
    primary: str = PRIMARY
    accent: str = ACCENT
    teal: str = TEAL
    amber: str = AMBER
    plum: str = PLUM
    neutral: str = "#94a3b8"

    # Track-specific aliases derived from semantic hues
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

    # Quantitative defaults
    gain: str = ACCENT
    loss: str = PRIMARY
    conserved: str = TEAL
    accelerated: str = "#d87a61"
    heatmap_cmap: str = "PuBuGn"

    # Typography & stroke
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


THEMES: Dict[str, Theme] = {
    "default": Theme(name="editorial"),
    "editorial": Theme(name="editorial"),
    "nature": Theme(
        name="nature",
        facecolor="#ffffff",
        axes_facecolor="#ffffff",
        surface="#f9fafb",
        text="#111827",
        text_soft="#4b5563",
        tick="#6b7280",
        spine="#e5e7eb",
        grid="#f3f4f6",
        badge_bg="#ffffff",
        halo="#ffffff",
        read_edge="#ffffff",
        group_divider="#d1d5db",
        primary="#3c5488",
        accent="#e64b35",
        teal="#00a087",
        amber="#e39a4b",
        plum="#7c63a6",
        neutral="#9ca3af",
        coverage="#3c5488",
        strand_forward="#c2d2e6",
        strand_reverse="#3c5488",
        strand_unknown="#9ca3af",
        transcript_cds="#3c5488",
        transcript_utr="#8491b4",
        transcript_intron="#4b5563",
        ideogram_band_light="#f1f5f9",
        ideogram_band_dark="#6b7280",
        ideogram_border="#9ca3af",
        ideogram_centromere="#d1d5db",
        ideogram_highlight="#e64b35",
        gain="#e64b35",
        loss="#3c5488",
        conserved="#00a087",
        accelerated="#f39b7f",
        heatmap_cmap="YlGnBu",
        spine_width=0.8,
        categorical=(
            "#3c5488", "#e64b35", "#00a087", "#e39a4b",
            "#7c63a6", "#4dbbd5", "#8491b4", "#7e6148",
        ),
    ),
    "dark": Theme(
        name="dark",
        facecolor="#0d1117",
        axes_facecolor="#0d1117",
        surface="#161b22",
        text="#e6edf3",
        text_soft="#8b949e",
        tick="#8b949e",
        spine="#30363d",
        grid="#21262d",
        badge_bg="#161b22",
        halo="#0d1117",
        read_edge="#0d1117",
        group_divider="#30363d",
        primary="#58a6ff",
        accent="#f47067",
        teal="#39c5cf",
        amber="#e3b341",
        plum="#bc8cff",
        neutral="#6e7681",
        coverage="#58a6ff",
        strand_forward="#58a6ff",
        strand_reverse="#30363d",
        strand_unknown="#484f58",
        transcript_cds="#58a6ff",
        transcript_utr="#484f58",
        transcript_intron="#8b949e",
        ideogram_band_light="#161b22",
        ideogram_band_dark="#484f58",
        ideogram_border="#30363d",
        ideogram_centromere="#30363d",
        ideogram_highlight="#f47067",
        gain="#f47067",
        loss="#58a6ff",
        conserved="#39c5cf",
        accelerated="#f0883e",
        heatmap_cmap="magma",
        spine_width=0.85,
        categorical=(
            "#58a6ff", "#f47067", "#39c5cf", "#e3b341",
            "#bc8cff", "#f778ba", "#56d364", "#79c0ff",
        ),
    ),
    "minimal": Theme(
        name="minimal",
        facecolor="#ffffff",
        axes_facecolor="#ffffff",
        surface="#fafafa",
        text="#18181b",
        text_soft="#52525b",
        tick="#71717a",
        spine="#e4e4e7",
        grid="#f4f4f5",
        badge_bg="#ffffff",
        halo="#ffffff",
        read_edge="#ffffff",
        group_divider="#d4d4d8",
        primary="#3f3f46",
        accent="#dc2626",
        teal="#52525b",
        amber="#71717a",
        plum="#27272a",
        neutral="#a1a1aa",
        coverage="#52525b",
        strand_forward="#d4d4d8",
        strand_reverse="#52525b",
        strand_unknown="#a1a1aa",
        transcript_cds="#27272a",
        transcript_utr="#a1a1aa",
        transcript_intron="#71717a",
        ideogram_band_light="#f4f4f5",
        ideogram_band_dark="#71717a",
        ideogram_border="#a1a1aa",
        ideogram_centromere="#d4d4d8",
        ideogram_highlight="#dc2626",
        gain="#dc2626",
        loss="#3f3f46",
        conserved="#3f3f46",
        accelerated="#dc2626",
        heatmap_cmap="Greys",
        spine_width=0.75,
        categorical=(
            "#27272a", "#dc2626", "#71717a", "#a1a1aa",
            "#52525b", "#3f3f46", "#d4d4d8", "#18181b",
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
