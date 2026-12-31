"""Configurable figure layout parameters and 1-based genomic axis helpers.

Decouples spacing, margins, ruler ticks, header/grid toggles, and legend
geometry from :class:`~igvplot.view.GenomeView` so every layout detail can be
tuned per figure or via TOML/JSON config without subclassing.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass, fields, replace
from typing import Any, Dict

import matplotlib.ticker as mticker

__all__ = ["LayoutConfig", "_OneBasedLocator", "_human_bp"]


class _OneBasedLocator(mticker.MaxNLocator):
    """Pick clean round 1-based genomic ticks (e.g. 6,950 / 7,000 / 7,050)
    and place them at their corresponding 0-based data positions (t - 1)."""

    def tick_values(self, vmin, vmax):
        return super().tick_values(vmin + 1.0, vmax + 1.0) - 1.0


def _human_bp(n: float) -> str:
    """Format a base-pair length human-readable ('1.5 kb', '300 bp')."""
    n = float(n)
    if n >= 1_000_000:
        return f"{n / 1_000_000:.1f} Mb"
    if n >= 1000:
        return f"{n / 1000:.1f} kb"
    return f"{int(n)} bp"


@dataclass(frozen=True)
class LayoutConfig:
    """Tunable figure geometry & chrome configuration for :class:`GenomeView`."""

    left: float = 0.115
    right: float = 0.99
    right_with_cbar: float = 0.945
    bottom: float = 0.10
    top: float = 0.96
    top_with_sites: float = 0.895
    top_with_legend: float = 0.91
    top_with_title: float = 0.855
    track_spacing: float = 0.14
    ruler_nbins: int = 8
    show_grid: bool = False
    show_coord_header: bool = False
    show_ruler: bool = True
    legend_ncol: int = 6
    title_y: float = 0.975
    panel_label_x: float = 0.012
    panel_label_y: float = 0.982

    def with_overrides(self, **kwargs) -> "LayoutConfig":
        """Return a copy with selected layout fields updated."""
        valid = {f.name for f in fields(self)}
        unknown = set(kwargs) - valid
        if unknown:
            raise ValueError(
                f"Unknown layout option(s): {', '.join(sorted(unknown))}; "
                f"valid options: {', '.join(sorted(valid))}"
            )
        return replace(self, **kwargs)

    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> "LayoutConfig":
        valid = {f.name for f in fields(cls)}
        return cls(**{k: v for k, v in data.items() if k in valid})

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)

    def resolve_top(
        self, *, has_sites: bool, has_legend: bool, has_title: bool
    ) -> float:
        t = self.top
        if has_sites:
            t = min(t, self.top_with_sites)
        if has_legend:
            t = min(t, self.top_with_legend)
        if has_title:
            t = min(t, self.top_with_title)
        return t
