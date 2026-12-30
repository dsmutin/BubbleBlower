"""Apply MetaMetro policies to unitig weights and original CFA observations."""

from __future__ import annotations

from collections import defaultdict
from math import isfinite

from metametro.contracts.color_weights import format_weight
from metametro.contracts.colouring import ColouringPolicy, apply_merge, apply_split, namespace_policy

from bubbleblower.graph import AssemblyGraph

Target = tuple[str, str]


class ColourTransfer:
    """Resolve each observed colour against the palette of this graph."""

    def __init__(self, graph: AssemblyGraph):
        self.graph = graph
        self.names = {int(r["color_id"]): r["namespace"] for r in graph.cdbg.colors or []}

    def policy(self, cid: int) -> ColouringPolicy:
        """Use a per-graph override before the MetaMetro namespace default."""
        name = self.names[cid]
        return self.graph.colour_policies.get(name) or namespace_policy(name)

    def combine(self, cid: int, values: list[float], lengths: list[int] | None = None) -> float:
        """Merge observed values only. Union confidences use the strongest observation."""
        policy = self.policy(cid)
        strategy = policy.merge_parallel if lengths is None else policy.merge_adjacent
        if strategy == "union":
            return max(values)
        mode = "parallel" if lengths is None else "adjacent"
        value = float(apply_merge(policy, values, mode=mode, weights=lengths))
        if not isfinite(value):
            raise ValueError(f"invalid merged colour weight for {cid}")
        return min(1.0, max(0.0, value))

    def merged_unitigs(self, ids: list[str], *, adjacent: bool = False) -> dict[int, float]:
        """Aggregate the in-memory unitig channel independently of CFA rows."""
        observed = self.graph.colour_weights
        result = {}
        for cid in sorted({cid for uid in ids for cid in observed.get(uid, {})}):
            sources = [uid for uid in ids if cid in observed.get(uid, {})]
            lengths = [len(self.graph.unitig(uid).sequence) for uid in sources] if adjacent else None
            result[cid] = self.combine(cid, [observed[uid][cid] for uid in sources], lengths)
        return result

    def parallel_rows(self, destinations: dict[Target, Target]) -> None:
        """Coalesce only remapped members and links, preserving unrelated rows verbatim."""
        rows = self.graph.cdbg.color_weights
        if not rows or not destinations:
            return
        affected = set(destinations.values())
        groups = defaultdict(list)
        kept = []
        for row in rows:
            key = row["target_type"], row["target_id"]
            dest = destinations.get(key, key)
            if dest not in affected:
                kept.append(row)
                continue
            groups[(*dest, int(row["color_id"]))].append(float(row["weight"]))
        for (kind, uid, cid), values in groups.items():
            kept.append(dict(target_type=kind, target_id=uid, color_id=str(cid),
                             weight=format_weight(self.combine(cid, values))))
        self.graph.cdbg.color_weights = kept

    def split(self, source, children: list[str], shares: list[float],
              links: dict[str, list[str]], *, link_fractions: dict[str, list[float]] | None = None,
              explicit: bool = False) -> None:
        """Transfer measurements to copies in group order, including internal edges."""
        graph = self.graph
        parent = source.unitig_id
        if not explicit:
            original = graph.colour_weights.get(parent, {})
            for cid, value in original.items():
                parts = apply_split(self.policy(cid), value, fractions=shares)
                for child, part in zip(children, parts):
                    if cid in graph.unitig(child).color_ids:
                        graph.colour_weights.setdefault(child, {})[cid] = part
        rows = graph.cdbg.color_weights
        if not rows:
            return
        copies = [graph.unitig(uid) for uid in children]
        targets = {("edge", key): ids for key, ids in links.items()}
        for i, member in enumerate(source.members):
            targets["node", member] = [u.members[i] for u in copies]
        for i, eid in enumerate(source.internal_edge_ids):
            targets["edge", eid] = [u.internal_edge_ids[i] for u in copies]
        out = []
        for row in rows:
            key = row["target_type"], row["target_id"]
            ids = targets.get(key)
            if not ids or len(ids) == 1:
                out.append(row)
                continue
            cid = int(row["color_id"])
            fractions = (link_fractions or {}).get(key[1], shares) if key[0] == "edge" else shares
            parts = apply_split(self.policy(cid), float(row["weight"]), fractions=fractions)
            for target, part in zip(ids, parts, strict=True):
                out.append(dict(row, target_id=target, weight=format_weight(part)))
        graph.cdbg.color_weights = out
