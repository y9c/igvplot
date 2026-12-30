"""Plugin-style track registry for extending igvplot with custom track types.

Users and third-party packages can register custom track renderers once and
immediately use them from both Python (``view.add("my_track", ...)``) and
declarative TOML/JSON configs (``[[tracks]] type = "my_track"``)::

    import igvplot

    @igvplot.register_track("atac_footprints", default_weight=1.2)
    def draw_footprints(ax, region, positions, scores, color=None, theme=None):
        ...

    igvplot.IGV("chr1:1000-2000").add("atac_footprints", positions=..., scores=...)
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Dict, List, Optional

__all__ = [
    "Track",
    "TrackSpec",
    "TrackRegistry",
    "register_track",
    "unregister_track",
    "get_track",
    "list_tracks",
]


@dataclass
class Track:
    """A single stacked track: a drawing recipe plus height-weight metadata."""

    weight: float
    kind: str
    draw: Callable
    shared_x: bool = True

    def render(self, ax, region) -> None:
        self.draw(ax, region)


@dataclass(frozen=True)
class TrackSpec:
    """Metadata for a registered pluggable track type."""

    name: str
    renderer: Callable
    default_weight: float = 1.0
    shared_x: bool = True


class TrackRegistry:
    """In-process registry mapping track names to rendering callables."""

    def __init__(self) -> None:
        self._specs: Dict[str, TrackSpec] = {}

    def register(
        self,
        name: str,
        renderer: Optional[Callable] = None,
        *,
        default_weight: float = 1.0,
        shared_x: bool = True,
    ):
        key = str(name).strip().lower()
        if not key:
            raise ValueError("Track name must be a non-empty string")

        def _decorator(fn: Callable) -> Callable:
            self._specs[key] = TrackSpec(
                name=key,
                renderer=fn,
                default_weight=float(default_weight),
                shared_x=bool(shared_x),
            )
            return fn

        if renderer is not None:
            return _decorator(renderer)
        return _decorator

    def unregister(self, name: str) -> None:
        self._specs.pop(str(name).strip().lower(), None)

    def get(self, name: str) -> Optional[TrackSpec]:
        return self._specs.get(str(name).strip().lower())

    def names(self) -> List[str]:
        return sorted(self._specs.keys())

    def __contains__(self, name: str) -> bool:
        return str(name).strip().lower() in self._specs


_GLOBAL_REGISTRY = TrackRegistry()


def register_track(
    name: str,
    renderer: Optional[Callable] = None,
    *,
    default_weight: float = 1.0,
    shared_x: bool = True,
):
    """Register a custom track type globally (usable as a decorator or function)."""
    return _GLOBAL_REGISTRY.register(
        name, renderer, default_weight=default_weight, shared_x=shared_x
    )


def unregister_track(name: str) -> None:
    """Remove a previously registered custom track type."""
    _GLOBAL_REGISTRY.unregister(name)


def get_track(name: str) -> Optional[TrackSpec]:
    """Look up a registered custom track by name (or None if not registered)."""
    return _GLOBAL_REGISTRY.get(name)


def list_tracks() -> List[str]:
    """Return sorted names of all registered custom track types."""
    return _GLOBAL_REGISTRY.names()
