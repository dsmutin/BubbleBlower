"""Bounded search over alternative two-sided partitions of a junction."""

from __future__ import annotations

import math
from dataclasses import dataclass


@dataclass(frozen=True)
class Route:
    """One grouping of physical links and its squared flow-share mismatch."""

    groups: tuple[tuple[str, ...], ...]
    loss: float


def _shares(values: dict[str, float]) -> list[tuple[str, float]]:
    if any(not math.isfinite(w) or w < 0 for w in values.values()):
        raise ValueError("coverage must be finite and nonnegative")
    total = math.fsum(values.values())
    if not total:
        raise ValueError("a junction end has no positive coverage")
    return sorted(((key, w / total) for key, w in values.items()), key=lambda pair: (-pair[1], pair[0]))


def route_beam(left: dict[str, float], right: dict[str, float], *, width: int = 4) -> list[Route]:
    """Assign the larger end onto the smaller, visiting high flows first.

    Each group has one anchor on the smaller side and at least one link
    on the other. Prune by partial squared error without demanding that an
    individual assignment improve it. Equal priorities use stable link IDs.
    """
    if type(width) is not int or width < 1:
        raise ValueError("width must be a positive integer")
    if min(len(left), len(right)) < 2 or left.keys() & right.keys():
        raise ValueError("need disjoint ends with at least two links each")
    if len(left) > len(right):
        left, right = right, left
    anchors, incoming = _shares(left), _shares(right)
    residual = tuple(w for _, w in anchors)
    # A row contains the objective, the destination of each assigned
    # link and the remaining capacity of each anchor.
    beam = [(0.0, (), residual)]
    for index, (_, flow) in enumerate(incoming):
        remaining = len(incoming) - index - 1
        pool = []
        for _, choices, gaps in beam:
            used = set(choices)
            for i in range(len(anchors)):
                if len(anchors) - len(used) - int(i not in used) > remaining:
                    continue
                new = gaps[:i] + (gaps[i] - flow,) + gaps[i + 1:]
                loss = math.fsum(x * x for x in new)
                pool.append((loss, (*choices, i), new))
        beam = sorted(pool)[:width]
    routes = []
    for loss, choices, _ in beam:
        groups = [[name] for name, _ in anchors]
        for (name, _), i in zip(incoming, choices, strict=True):
            groups[i].append(name)
        routes.append(Route(tuple(tuple(group) for group in groups), loss))
    return routes
