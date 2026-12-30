"""UCT and matched controls for two-sided physical junction assignments."""

from __future__ import annotations

import math
import random
from dataclasses import dataclass, field
from itertools import combinations

from bubbleblower.routes import _shares

Choice = tuple[int, ...]
Path = tuple[Choice, ...]


@dataclass(frozen=True)
class Plan:
    """A complete hypothesis. Each shared arm occurs once per recipient."""

    groups: tuple[tuple[str, ...], ...]
    missed: int
    copies: int
    loss: float

    def pairs(self) -> set[frozenset[str]]:
        return {frozenset((group[0], arm)) for group in self.groups for arm in group[1:]}

    def split_args(self):
        """Separate exclusive arms from explicitly shared ones for split_instance."""
        targets = {}
        for i, group in enumerate(self.groups):
            for arm in group:
                targets.setdefault(arm, []).append(i)
        shared = {arm: tuple(ids) for arm, ids in targets.items() if len(ids) > 1}
        return [[a for a in group if a not in shared] for group in self.groups], shared


@dataclass
class _Node:
    path: Path
    pending: list[Path]
    children: list[_Node] = field(default_factory=list)
    visits: int = 0
    value: float = 0.0
    done: bool = False


class RouteTree:
    """Place one arm per turn. Support is a set, never a count of reads."""

    def __init__(self, left, right, support=(), *, max_extra=2):
        if type(max_extra) is not int or max_extra < 0:
            raise ValueError("max_extra must be a nonnegative integer")
        if min(len(left), len(right)) < 2 or left.keys() & right.keys():
            raise ValueError("need two disjoint ends with at least two arms each")
        if len(left) > len(right):
            left, right = right, left
        self.anchors = _shares(left)
        self.arms = _shares(right)
        self.support = {frozenset(pair) for pair in support}
        if any(len(p) != 2 or len(p & left.keys()) != 1 or len(p & right.keys()) != 1
               for p in self.support):
            raise ValueError("support must connect known opposite arms")
        self.max_extra = max_extra
        self.required = [
            {i for i, (a, _) in enumerate(self.anchors) if frozenset((a, b)) in self.support}
            for b, _ in self.arms
        ]

    def _rank(self, path: Path):
        """Fewer missed witnesses, then fewer copies, then smaller flow error."""
        gaps = [w for _, w in self.anchors]
        missed = copies = 0
        for j, targets in enumerate(path):
            missed += len(self.required[j].difference(targets))
            copies += len(targets) - 1
            mass = self.arms[j][1]
            total = sum(self.anchors[i][1] for i in targets)
            for i in targets:
                gaps[i] -= mass * (self.anchors[i][1] / total if total else 1 / len(targets))
        return missed, copies, math.fsum(gap * gap for gap in gaps)

    def _expand(self, path: Path) -> list[Path]:
        """Do not prune a temporary loss. Eliminate only infeasible assignments."""
        if len(path) == len(self.arms):
            return []
        m = len(self.anchors)
        spare = self.max_extra - sum(len(choice) - 1 for choice in path)
        used = {i for choice in path for i in choice}
        remaining = len(self.arms) - len(path) - 1
        moves = []
        for size in range(1, min(m, 1 + spare) + 1):
            for choice in combinations(range(m), size):
                available = remaining + spare - size + 1 if remaining else 0
                if m - len(used.union(choice)) <= available:
                    moves.append((*path, choice))
        return sorted(moves, key=self._rank)

    def _plan(self, path: Path) -> Plan:
        groups = [[arm] for arm, _ in self.anchors]
        for (arm, _), targets in zip(self.arms, path, strict=True):
            for i in targets:
                groups[i].append(arm)
        return Plan(tuple(tuple(g) for g in groups), *self._rank(path))

    def beam(self, width=4) -> list[Plan]:
        """Same action space and endpoint ranking as UCT, fixed prefix width."""
        if type(width) is not int or width < 1:
            raise ValueError("width must be positive")
        beam = [()]
        for _ in self.arms:
            pool = [p for parent in beam for p in self._expand(parent)]
            beam = sorted(pool, key=self._rank)[:width]
        return [self._plan(p) for p in beam]

    def mcts(self, simulations=32, *, seed=42) -> list[Plan]:
        """Return distinct sampled endpoints, ordered independently of visit count."""
        if type(simulations) is not int or simulations < 1:
            raise ValueError("simulations must be positive")
        rng = random.Random(seed)
        root = _Node((), self._expand(()))
        outcomes = {}
        for _ in range(simulations):
            if root.done:
                break
            chain = [root]
            node = root
            while not node.pending and node.children:
                parent_visits = node.visits
                node = max((c for c in node.children if not c.done),
                           key=lambda c: c.value / c.visits +
                           math.sqrt(2 * math.log(parent_visits) / c.visits))
                chain.append(node)
            if node.pending:
                path = node.pending.pop(0)
                child = _Node(path, self._expand(path))
                node.children.append(child)
                chain.append(child)
                node = child
            # One expansion per simulation, followed by a private rollout.
            path = node.path
            while len(path) < len(self.arms):
                moves = self._expand(path)
                path = rng.choice(moves) if rng.random() < 0.25 else moves[0]
            rank = self._rank(path)
            outcomes[path] = rank
            missed, copies, loss = rank
            # Encode the lexicographic objective on a bounded reward scale.
            cost = missed * (self.max_extra + 1) + copies + loss / 3
            reward = 1 - cost / ((len(self.support) + 1) * (self.max_extra + 1))
            for current in reversed(chain):
                current.visits += 1
                current.value += reward
                current.done = not current.pending and all(c.done for c in current.children)
        return [self._plan(p) for p in sorted(outcomes, key=lambda p: (outcomes[p], p))]
