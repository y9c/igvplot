"""Multi-panel figure composition for arranging multiple GenomeView panels."""
from __future__ import annotations

from typing import TYPE_CHECKING, List, Optional, Tuple, Union

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.figure import Figure

from .plot import _fs
from .theme import Theme, get_theme, set_theme

if TYPE_CHECKING:
    from .view import GenomeView

__all__ = ["MultiPanel", "compose"]


class MultiPanel:
    """Arrange multiple :class:`~igvplot.view.GenomeView` objects onto a single
    publication figure grid using matplotlib SubFigures."""

    def __init__(
        self,
        views: List["GenomeView"],
        ncols: int = 2,
        figsize: Optional[Tuple[float, float]] = None,
        dpi: int = 130,
        title: Optional[str] = None,
        theme: Optional[Union[str, Theme]] = None,
        panel_labels: Union[bool, List[str]] = True,
        wspace: float = 0.08,
        hspace: float = 0.08,
    ):
        if not views:
            raise ValueError("compose / MultiPanel requires at least one GenomeView")
        self.views = list(views)
        self.ncols = max(1, min(int(ncols), len(self.views)))
        self.nrows = (len(self.views) + self.ncols - 1) // self.ncols
        self.figsize = figsize or (4.8 * self.ncols, 3.6 * self.nrows)
        self.dpi = dpi
        self.title = title
        self.theme: Optional[Theme] = get_theme(theme) if theme is not None else None
        self.panel_labels = panel_labels
        self.wspace = wspace
        self.hspace = hspace

    def render(self) -> Figure:
        prev_theme = get_theme()
        active_theme = self.theme if self.theme is not None else (self.views[0].theme or prev_theme)
        set_theme(active_theme)
        try:
            fig = plt.figure(figsize=self.figsize, dpi=self.dpi, facecolor=active_theme.facecolor)
            subfigs = fig.subfigures(
                self.nrows,
                self.ncols,
                wspace=self.wspace,
                hspace=self.hspace,
            )
            flat = list(np.atleast_1d(subfigs).ravel())
            auto_labels = [chr(ord("A") + i) for i in range(len(self.views))]
            for idx, (view, sf) in enumerate(zip(self.views, flat)):
                sf.set_facecolor(active_theme.facecolor)
                orig_panel = view.panel_label
                orig_theme = view.theme
                if view.theme is None:
                    view.theme = active_theme
                if view.panel_label is None:
                    if self.panel_labels is True:
                        view.panel_label = auto_labels[idx]
                    elif isinstance(self.panel_labels, (list, tuple)) and idx < len(self.panel_labels):
                        view.panel_label = str(self.panel_labels[idx])
                try:
                    view.render(fig=sf)
                finally:
                    view.panel_label = orig_panel
                    view.theme = orig_theme
            for sf in flat[len(self.views) :]:
                sf.set_facecolor(active_theme.facecolor)
            if self.title:
                fig.suptitle(self.title, fontsize=_fs(9.0), weight="bold", y=0.995, color=active_theme.text)
            return fig
        finally:
            set_theme(prev_theme)

    def savefig(self, out_path: str, dpi: Optional[int] = None, **kwargs) -> None:
        fig = self.render()
        kwargs.setdefault("facecolor", fig.get_facecolor())
        try:
            fig.savefig(out_path, dpi=dpi or self.dpi, bbox_inches="tight", **kwargs)
        finally:
            plt.close(fig)

    def savefig_all(
        self,
        prefix: str,
        formats: Tuple[str, ...] = ("png", "svg", "pdf"),
        dpi: Optional[int] = None,
        **kwargs,
    ) -> List[str]:
        fig = self.render()
        kwargs.setdefault("facecolor", fig.get_facecolor())
        written: List[str] = []
        try:
            for fmt in formats:
                ext = str(fmt).lstrip(".")
                path = f"{prefix}.{ext}"
                fig.savefig(path, dpi=dpi or self.dpi, bbox_inches="tight", **kwargs)
                written.append(path)
        finally:
            plt.close(fig)
        return written


def compose(
    views: List["GenomeView"],
    ncols: int = 2,
    figsize: Optional[Tuple[float, float]] = None,
    dpi: int = 130,
    title: Optional[str] = None,
    theme: Optional[Union[str, Theme]] = None,
    panel_labels: Union[bool, List[str]] = True,
    wspace: float = 0.08,
    hspace: float = 0.08,
) -> MultiPanel:
    """Compose multiple :class:`~igvplot.view.GenomeView` objects into one figure."""
    return MultiPanel(
        views=views,
        ncols=ncols,
        figsize=figsize,
        dpi=dpi,
        title=title,
        theme=theme,
        panel_labels=panel_labels,
        wspace=wspace,
        hspace=hspace,
    )
