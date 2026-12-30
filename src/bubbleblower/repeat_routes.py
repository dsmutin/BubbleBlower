"""Conservative junction routing from observations of opposite neighbours."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import product

from bubbleblower.junction import _arms
from bubbleblower.structure import _edges

Pair = frozenset[str]


@dataclass(frozen=True)
class RepeatPlan:
    """Exclusive links and explicit recipients for each copied physical link."""

    groups: tuple[tuple[str, ...], ...]
    shared: tuple[tuple[str, tuple[int, ...]], ...]
    kept: frozenset[Pair]

    @property
    def copies(self):
        """Number of additional physical links."""
        return sum(len(ids)-1 for _, ids in self.shared)


@dataclass(frozen=True)
class RepeatDecision:
    """Evidence gates and candidate plans, including an explicit refusal reason."""

    protected: frozenset[Pair]
    plans: tuple[RepeatPlan, ...]
    reason: str


def _partitions(items):
    if not items:
        yield ()
        return
    first, *rest = items
    for blocks in _partitions(rest):
        yield ((first,),) + blocks
        for i, block in enumerate(blocks):
            yield blocks[:i] + ((first,) + block,) + blocks[i+1:]


def _blocks(items, needs):
    # Enumerate small junctions. For larger ends use profile groups and
    # one-versus-rest partitions to avoid Bell-number growth.
    if len(items) <= 5:
        yield from _partitions(items)
        return
    profiles = defaultdict(list)
    for arm in items:
        profiles[needs[arm]].append(arm)
    yield tuple(tuple(group) for group in profiles.values())
    for arm in items:
        yield ((arm,), tuple(v for v in items if v != arm))


def repeat_plans(sides, counts, *, required=(), min_depth=3, width=4, max_extra=2,
                 max_groups=None):
    """Cover protected crossings with rectangles, trying each side as anchors.

    Counts are numbers of spanning reads per unordered neighbour pair.
    A zero cell can be removed only when both margins have enough support.
    Weak arms retain every option. No count is ever treated as a gold label.
    """
    if any(type(n) is not int or n < lo for n, lo in ((min_depth, 1), (width, 1), (max_extra, 0))):
        raise ValueError("invalid repeat search bounds")
    if max_groups is not None and (type(max_groups) is not int or max_groups < 1):
        raise ValueError("invalid group limit")
    left, right = (tuple(sorted(s.values())) for s in sides)
    link = {v: lid for side in sides for lid, v in side.items()}
    if min(len(left), len(right)) < 2 or len(link) != len(left)+len(right):
        raise ValueError("expected distinct neighbours on both sides")
    possible = {frozenset(pair) for pair in product(left, right)}
    hard = {frozenset(pair) for pair in required}
    if not hard <= possible or not set(counts) <= possible:
        raise ValueError("crossing outside the focus")
    depth = Counter()
    for pair, n in counts.items():
        if type(n) is not int or n < 0:
            raise ValueError("expected nonnegative integer spanning counts")
        for arm in pair:
            depth[arm] += n
    protected = frozenset(p for p in possible if p in hard or counts.get(p, 0)
                          or min(depth[v] for v in p) < min_depth)
    if protected == possible:
        reason = "no_spans" if not any(depth.values()) else "all_protected"
        return RepeatDecision(protected, (), reason)
    plans = {}
    for anchors, opposite in ((left, right), (right, left)):
        needs = {a: frozenset(b for b in opposite if frozenset((a,b)) in protected) for a in anchors}
        for blocks in _blocks(anchors, needs):
            if len(blocks) < 2:
                continue
            recipients = defaultdict(list)
            kept = set()
            for i, block in enumerate(blocks):
                targets = set().union(*(needs[a] for a in block))
                for v in (*block, *targets):
                    recipients[link[v]].append(i)
                kept.update(frozenset(pair) for pair in product(block, targets))
            if kept == possible:
                continue
            groups = tuple(tuple(sorted(k for k, ids in recipients.items() if ids == [i]))
                           for i in range(len(blocks)))
            shared = tuple(sorted((k, tuple(ids)) for k, ids in recipients.items() if len(ids) > 1))
            plan = RepeatPlan(groups, shared, frozenset(kept))
            if plan.copies <= max_extra:
                key = tuple(sorted(tuple(sorted(k for k, ids in recipients.items() if i in ids))
                                   for i in range(len(blocks))))
                plans.setdefault(key, plan)
    ordered = sorted(plans.values(), key=lambda p: (len(p.kept), p.copies, len(p.groups), p.groups, p.shared))
    if not ordered:
        return RepeatDecision(protected, (), "copy_limit")
    if max_groups is not None:
        ordered = [p for p in ordered if len(p.groups) <= max_groups]
    return RepeatDecision(protected, tuple(ordered[:width]), "candidate" if ordered else "instance_limit")


def _rc(sequence):
    return sequence.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def crossing_words(graph, focus):
    """Map strand-canonical spanning strings to unambiguous original neighbour pairs.

    Abstain for the entire focus if even one crossing lacks a unique spelling.
    """
    if not _arms(graph, focus):
        raise ValueError("expected a two-sided junction")
    centre = graph.unitig(focus).sequence.upper()
    if set(centre) - set("ACGT"):
        return {}
    ends = ({}, {})
    for a, b, overlap in _edges(graph):
        if focus not in (a[0], b[0]):
            continue
        if a[0] != focus:
            a, b = b, a
        seq = graph.unitig(b[0]).sequence.upper()
        if b[1] == a[1]:
            seq = _rc(seq)
        if overlap is None or not 0 < overlap < min(len(centre), len(seq)):
            raise ValueError("invalid overlap at focus")
        left, right = (centre, seq) if a[1] else (seq, centre)
        if left[-overlap:] != right[:overlap]:
            raise ValueError("inconsistent overlap at focus")
        ends[a[1]][b[0]] = seq[overlap] if a[1] else seq[-overlap-1]
    result = defaultdict(list)
    for x, y in product(*ends):
        word = ends[0][x] + centre + ends[1][y]
        if set(word) <= set("ACGT"):
            result[min(word, _rc(word))].append(frozenset((x, y)))
    if len(result) != len(ends[0]) * len(ends[1]):
        return {}
    return {word: pairs[0] for word, pairs in result.items()}


def spanning_counts(words, sequences):
    """Count each canonical spelling at most once per read, ignoring read names."""
    if not words:
        return {}
    lengths = {len(w) for w in words}
    if len(lengths) != 1:
        raise ValueError("expected crossing words for one focus")
    k, = lengths
    lookup = {s: pair for w, pair in words.items() for s in (w, _rc(w))}
    counts = Counter()
    for seq in sequences:
        seq = seq.upper()
        counts.update({pair for i in range(len(seq)-k+1)
                       if (pair := lookup.get(seq[i:i+k])) is not None})
    return dict(counts)
