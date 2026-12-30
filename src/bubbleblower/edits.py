"""Reversible graph edits: pop, duplicate, split, merge, debranch.

Each edit returns a new graph. The input graph is not mutated.
Inverse edits restore sequence, topology, colours, coverage, and provenance.
"""

from __future__ import annotations

import copy
from dataclasses import dataclass, field, replace

import numpy as np

from metametro.contracts.color_weights import drop_weights_outside_colours
from metametro.edits import (
    EditProposal,
    GraphEdit,
    apply_edit_proposal,
    validate_edit_application,
    validate_edit_proposal,
)
from metametro.formats.cdbg.model import Cdbg, Link, Unitig

from bubbleblower import __version__ as _BUBBLEBLOWER_VERSION
from bubbleblower.colour_policy import ColourTransfer
from bubbleblower.detect import Bubble
from bubbleblower.graph import AssemblyGraph, normalize_orientation, sequence_hash

PROPOSAL_SOURCE = "bubbleblower"
PROPOSAL_MODEL_ID = "bubbleblower"


@dataclass
class Edit:
    """One applied operation and the payload that inverts it."""

    edit_id: str
    edit_type: str
    source_ids: tuple[str, ...]
    target_ids: tuple[str, ...]
    reason: str
    payload: dict = field(default_factory=dict)
    bubble_id: str | None = None
    proposal: EditProposal | None = None


def _graph_edit(
    edit_id: str,
    operation: str,
    target: str,
    *,
    secondary_target: str | None = None,
    parameters: dict | None = None,
    reason: str,
    confidence: float = 1.0,
) -> GraphEdit:
    return GraphEdit(
        edit_id=edit_id,
        operation=operation,
        target=target,
        secondary_target=secondary_target,
        parameters=dict(parameters or {}),
        reason=reason,
        confidence=float(confidence),
        model_id=PROPOSAL_MODEL_ID,
        model_version=_BUBBLEBLOWER_VERSION,
    )


def _snapshot_provenance(cdbg: Cdbg) -> dict:
    return {
        "split_families": copy.deepcopy(cdbg.metadata.get("bubbleblower_split_families")),
        "color_weights": copy.deepcopy(cdbg.color_weights),
        "graph_id": cdbg.metadata.get("graph_id"),
        "compaction": cdbg.metadata.get("compaction"),
        "edit_provenance": copy.deepcopy(cdbg.metadata.get("edit_provenance")),
        "annotation_provenances": [
            copy.deepcopy(layer.provenance) for layer in getattr(cdbg, "annotations", [])
        ],
    }


def _retarget_layer_graph_id(layer, graph_id: str):
    parameters = dict(layer.provenance.parameters)
    parameters.setdefault("previous_parent_graph_id", layer.provenance.parent_graph_id)
    provenance = replace(layer.provenance, parent_graph_id=graph_id, parameters=parameters)
    return replace(layer, provenance=provenance)


def _restore_provenance(cdbg: Cdbg, provenance: dict | None) -> None:
    if provenance is None:
        return
    if provenance.get("split_families") is None:
        cdbg.metadata.pop("bubbleblower_split_families", None)
    else:
        cdbg.metadata["bubbleblower_split_families"] = copy.deepcopy(provenance["split_families"])
    if "color_weights" in provenance:
        cdbg.color_weights = copy.deepcopy(provenance["color_weights"])
    graph_id = provenance.get("graph_id")
    if graph_id is None:
        cdbg.metadata.pop("graph_id", None)
    else:
        cdbg.metadata["graph_id"] = graph_id
    compaction = provenance.get("compaction")
    if compaction is None:
        cdbg.metadata.pop("compaction", None)
    else:
        cdbg.metadata["compaction"] = compaction
    edit_prov = provenance.get("edit_provenance")
    if edit_prov is None:
        cdbg.metadata.pop("edit_provenance", None)
    else:
        cdbg.metadata["edit_provenance"] = copy.deepcopy(edit_prov)
    if getattr(cdbg, "annotations", None):
        saved_provs = provenance.get("annotation_provenances")
        if saved_provs is not None and len(saved_provs) == len(cdbg.annotations):
            cdbg.annotations = [
                replace(layer, provenance=copy.deepcopy(saved_prov))
                for layer, saved_prov in zip(cdbg.annotations, saved_provs)
            ]
        elif graph_id is not None:
            cdbg.annotations = [
                replace(layer, provenance=replace(layer.provenance, parent_graph_id=str(graph_id)))
                for layer in cdbg.annotations
            ]


def _is_carried_cfa_layer(layer) -> bool:
    return layer.namespace == "cfa" and layer.provenance.method == "cfa_to_cdbg"


def _apply_proposal(cdbg: Cdbg, proposal: EditProposal) -> Cdbg:
    """Apply ``proposal`` via MetaMetro, keeping caller node/edge layers for retargeting."""
    carried = []
    caller = []
    for layer in getattr(cdbg, "annotations", []):
        if layer.target_type in {"node", "edge"} and not _is_carried_cfa_layer(layer):
            caller.append(layer)
        else:
            carried.append(layer)
    staged = copy.copy(cdbg)
    staged.annotations = carried
    if staged.metadata.get("compaction") == "identity" and any(
        edit.operation == "merge_unitigs" for edit in proposal.edits
    ):
        staged.metadata = dict(staged.metadata)
        staged.metadata["compaction"] = "unitig"
    edited = apply_edit_proposal(proposal, staged)
    if caller:
        new_graph_id = str(edited.metadata.get("graph_id", ""))
        edited.annotations.extend(
            _retarget_layer_graph_id(copy.deepcopy(layer), new_graph_id) for layer in caller
        )
    return edited


def _restore_preserved_edge_cfa_annotations(
    cdbg: Cdbg,
    saved_annotations: list,
    preserved_link_ids: set[str],
) -> None:
    """Re-attach carried CFA edge annotation rows for link ids preserved across split_instance."""
    import numpy as np

    new_graph_id = str(cdbg.metadata.get("graph_id", ""))
    by_key = {
        (layer.namespace, layer.feature, layer.target_type): idx
        for idx, layer in enumerate(cdbg.annotations)
    }
    for saved in saved_annotations:
        if saved.target_type != "edge" or not _is_carried_cfa_layer(saved):
            continue
        saved_ids = list(saved.target_ids)
        keep_indices = [i for i, tid in enumerate(saved_ids) if tid in preserved_link_ids]
        if not keep_indices:
            continue
        key = (saved.namespace, saved.feature, saved.target_type)
        if key in by_key:
            current = cdbg.annotations[by_key[key]]
            existing = set(current.target_ids.tolist())
            add_indices = [i for i in keep_indices if saved_ids[i] not in existing]
            if not add_indices:
                continue
            merged_ids = np.concatenate(
                [current.target_ids, saved.target_ids[add_indices]]
            )
            merged_vals = np.concatenate(
                [current.values, saved.values[add_indices]]
            )
            cdbg.annotations[by_key[key]] = replace(
                current,
                target_ids=merged_ids,
                values=merged_vals,
            )
        else:
            rebuilt = replace(
                copy.deepcopy(saved),
                target_ids=saved.target_ids[keep_indices].copy(),
                values=saved.values[keep_indices].copy(),
            )
            cdbg.annotations.append(_retarget_layer_graph_id(rebuilt, new_graph_id))


def _added_link_id(proposal: EditProposal, edit: GraphEdit) -> str:
    return f"l_{proposal.proposal_id}_{edit.edit_id}"


def _remember(graph: AssemblyGraph, edit_type: str) -> str:
    graph._seq += 1
    return f"{edit_type}-{graph._seq:06d}"


def _copy_instance(graph: AssemblyGraph, parent: Unitig, colors: list[int], coverage: float) -> str:
    """Copy the complete member map so every CFA observation has a destination."""
    uid = graph.alloc_unitig_id()
    allowed = set(colors)
    rows = {r.cfa_node_id: r for r in graph.cdbg.mapping if r.unitig_id == parent.unitig_id}
    members = []
    for member in parent.members:
        row = rows[member]
        fresh = graph.alloc_cfa_id()
        members.append(fresh)
        graph.cdbg.mapping.append(replace(
            row, unitig_id=uid, cfa_node_id=fresh, color_ids=sorted(allowed.intersection(row.color_ids))
        ))
    graph.cdbg.unitigs.append(replace(
        parent, unitig_id=uid, members=members, color_ids=list(colors),
        internal_edge_ids=[graph.alloc_link_id() for _ in parent.internal_edge_ids],
        internal_edge_colors=[sorted(allowed.intersection(c)) for c in parent.internal_edge_colors],
        internal_overlaps=list(parent.internal_overlaps),
    ))
    graph.node_coverage[uid] = coverage
    graph.lineage[uid] = {
        "sequence_hash": sequence_hash(parent.sequence),
        "parent_instance": parent.unitig_id,
    }
    return uid


def _update_families(graph: AssemblyGraph, removed: set[str], children: tuple[str, ...] = ()) -> None:
    """Track shared evidence only for live, automatically split copies."""
    key = "bubbleblower_split_families"
    families = []
    remaining = list(children)
    for family in graph.cdbg.metadata.get(key, []):
        live = [uid for uid in family if uid not in removed]
        if len(live) < len(family):
            live.extend(remaining)
            remaining = []
        if len(live) > 1:
            families.append(live)
    if remaining:
        families.append(remaining)
    if families:
        graph.cdbg.metadata[key] = families
    else:
        graph.cdbg.metadata.pop(key, None)


def _snapshot_annotations(graph: AssemblyGraph) -> list:
    return copy.deepcopy(getattr(graph.cdbg, "annotations", []))


def _retarget_annotations(
    graph: AssemblyGraph,
    removed: set[str],
    new_id: str | None,
    *,
    prefer: str | None = None,
) -> None:
    """Point node annotations at the merged unitig and drop rows for removed targets."""
    layers = getattr(graph.cdbg, "annotations", None)
    if not layers:
        return
    link_ids = {link.link_id for link in graph.cdbg.links}
    unitig_ids = {unitig.unitig_id for unitig in graph.cdbg.unitigs}
    internal_nodes = {row.cfa_node_id for row in graph.cdbg.mapping}
    internal_edges = {edge_id for unitig in graph.cdbg.unitigs for edge_id in unitig.internal_edge_ids}
    kept_layers = []
    for layer in layers:
        rows = list(enumerate(layer.target_ids.tolist()))
        if prefer is not None:
            rows.sort(key=lambda item: 0 if item[1] == prefer else 1)
        kept_ids = []
        kept_rows = []
        seen: set[str] = set()
        for index, target in rows:
            mapped = (
                new_id
                if layer.target_type == "node" and new_id is not None and target in removed
                else target
            )
            if layer.target_type == "node" and mapped not in unitig_ids:
                continue
            if layer.target_type == "edge" and mapped not in link_ids:
                continue
            if layer.target_type == "internal_node" and mapped not in internal_nodes:
                continue
            if layer.target_type == "internal_edge" and mapped not in internal_edges:
                continue
            if mapped in seen:
                continue
            seen.add(mapped)
            kept_ids.append(mapped)
            kept_rows.append(layer.values[index])
        if not kept_ids:
            continue
        needed = max((len(str(item)) for item in kept_ids), default=1)
        current = (
            int(layer.target_ids.dtype.itemsize / 4)
            if layer.target_ids.dtype.kind == "U"
            else needed
        )
        layer.target_ids = np.asarray(kept_ids, dtype=f"<U{max(needed, current)}")
        layer.values = np.asarray(kept_rows, dtype=layer.values.dtype)
        kept_layers.append(layer)
    graph.cdbg.annotations = kept_layers


def _drop_unitig(graph: AssemblyGraph, unitig_id: str) -> None:
    graph.cdbg.unitigs = [unitig for unitig in graph.cdbg.unitigs if unitig.unitig_id != unitig_id]
    graph.cdbg.mapping = [row for row in graph.cdbg.mapping if row.unitig_id != unitig_id]
    graph.node_coverage.pop(unitig_id, None)
    graph.lineage.pop(unitig_id, None)
    graph.colour_weights.pop(unitig_id, None)


_FLIP = {"+": "-", "-": "+"}


def _twin_orientation(orientation: str | None) -> str:
    """Orientation of the reverse-complement copy of a link (``ab`` -> ``flip(b) flip(a)``)."""
    forward = normalize_orientation(orientation)
    return _FLIP[forward[1]] + _FLIP[forward[0]]


def _with_twins(graph: AssemblyGraph, link_ids: tuple[str, ...]) -> tuple[str, ...]:
    """``link_ids`` plus the reverse-complement twin of each, when the graph stores one.

    The twin of ``u(a) -> v(b)`` is ``v(flip b) -> u(flip a)``. A link that is its
    own twin, or whose twin is already listed, adds nothing.
    """
    chosen = list(link_ids)
    taken = set(link_ids)
    for link_id in link_ids:
        link = graph.link(link_id)
        want = (link.target, link.source, _twin_orientation(link.orientation))
        for other in graph.cdbg.links:
            if other.link_id in taken:
                continue
            if (other.source, other.target, normalize_orientation(other.orientation)) == want:
                chosen.append(other.link_id)
                taken.add(other.link_id)
                break
    return tuple(chosen)


def pop_branch(graph: AssemblyGraph, bubble: Bubble, branch_index: int) -> tuple[AssemblyGraph, Edit]:
    """Remove one bubble branch via a MetaMetro ``EditProposal``.

    Source and sink coverage stay as observed. Each branch link goes together
    with its reverse-complement twin, so a pop on a graph that stores both
    strands (MEGAHIT) leaves no dangling link.
    """
    if branch_index < 0 or branch_index >= len(bubble.branches):
        raise IndexError(branch_index)
    updated = graph.copy()
    branch = bubble.branches[branch_index]
    removed_ids = set(branch.path)
    branch_links = _with_twins(updated, tuple(branch.links))
    all_links = tuple(
        dict.fromkeys(
            [
                *branch_links,
                *(
                    link.link_id
                    for link in updated.cdbg.links
                    if link.source in removed_ids or link.target in removed_ids
                ),
            ]
        )
    )
    payload = {
        "unitigs": [copy.deepcopy(updated.unitig(unitig_id)) for unitig_id in branch.path],
        "links": [copy.deepcopy(updated.link(link_id)) for link_id in all_links],
        "mapping": [
            copy.deepcopy(row) for row in updated.cdbg.mapping if row.unitig_id in removed_ids
        ],
        "node_coverage": {unitig_id: updated.node_coverage[unitig_id] for unitig_id in branch.path},
        "link_coverage": {link_id: updated.link_coverage[link_id] for link_id in all_links},
        "lineage": {unitig_id: dict(updated.lineage[unitig_id]) for unitig_id in branch.path},
        "colour_weights": {
            unitig_id: copy.deepcopy(updated.colour_weights[unitig_id])
            for unitig_id in branch.path
            if unitig_id in updated.colour_weights
        },
        "annotations": _snapshot_annotations(updated),
        "provenance": _snapshot_provenance(updated.cdbg),
    }
    edit_id = _remember(updated, "pop")
    reason = f"pop branch {branch_index} of {bubble.bubble_id}"
    proposal_edits = [
        _graph_edit(f"{edit_id}-re-{idx}", "remove_edge", link_id, reason=reason)
        for idx, link_id in enumerate(all_links)
    ]
    proposal_edits.extend(
        _graph_edit(f"{edit_id}-rn-{idx}", "remove_node", unitig_id, reason=reason)
        for idx, unitig_id in enumerate(branch.path)
    )
    proposal = EditProposal(
        proposal_id=edit_id,
        edits=tuple(proposal_edits),
        source=PROPOSAL_SOURCE,
    )
    updated.cdbg = _apply_proposal(updated.cdbg, proposal)
    for unitig_id in branch.path:
        updated.node_coverage.pop(unitig_id, None)
        updated.lineage.pop(unitig_id, None)
        updated.colour_weights.pop(unitig_id, None)
    for link_id in all_links:
        updated.link_coverage.pop(link_id, None)
    _update_families(updated, removed_ids)
    _retarget_annotations(updated, removed_ids, None)
    edit = Edit(
        edit_id=edit_id,
        edit_type="pop",
        source_ids=tuple(branch.path),
        target_ids=(),
        reason=reason,
        payload=payload,
        bubble_id=bubble.bubble_id,
        proposal=proposal,
    )
    updated.validate()
    return updated, edit


def restore_pop(graph: AssemblyGraph, edit: Edit) -> AssemblyGraph:
    """Inverse of ``pop_branch``."""
    if edit.edit_type != "pop":
        raise ValueError(edit.edit_type)
    updated = graph.copy()
    updated.cdbg.unitigs.extend(copy.deepcopy(edit.payload["unitigs"]))
    updated.cdbg.links.extend(copy.deepcopy(edit.payload["links"]))
    updated.cdbg.mapping.extend(copy.deepcopy(edit.payload["mapping"]))
    updated.node_coverage.update(edit.payload["node_coverage"])
    updated.link_coverage.update(edit.payload["link_coverage"])
    updated.lineage.update({key: dict(value) for key, value in edit.payload["lineage"].items()})
    for unitig_id, weights in edit.payload.get("colour_weights", {}).items():
        updated.colour_weights[unitig_id] = copy.deepcopy(weights)
    if "annotations" in edit.payload:
        updated.cdbg.annotations = copy.deepcopy(edit.payload["annotations"])
    _restore_provenance(updated.cdbg, edit.payload.get("provenance"))
    updated.validate()
    return updated


def duplicate_instance(graph: AssemblyGraph, instance_id: str) -> tuple[AssemblyGraph, Edit]:
    """Second instance of the same sequence. Coverage is split in half.

    Links stay on the original instance. Sequence hashes match; instance ids do not.
    """
    updated = graph.copy()
    saved_annotations = _snapshot_annotations(updated)
    saved_provenance = _snapshot_provenance(updated.cdbg)
    unitig = updated.unitig(instance_id)
    coverage = updated.node_coverage[instance_id]
    left = coverage / 2.0
    right = coverage - left
    updated.node_coverage[instance_id] = left
    new_id = _copy_instance(updated, unitig, unitig.color_ids, right)
    ColourTransfer(updated).split(unitig, [instance_id, new_id], [left or 1, right or 1], {})
    edit = Edit(
        edit_id=_remember(updated, "duplicate"),
        edit_type="duplicate",
        source_ids=(instance_id,),
        target_ids=(instance_id, new_id),
        reason=f"duplicate {instance_id}",
        payload={
            "original": instance_id,
            "original_weights": copy.deepcopy(graph.colour_weights.get(instance_id)),
            "created": new_id,
            "coverage": coverage,
            "mapping": [
                copy.deepcopy(row) for row in updated.cdbg.mapping if row.unitig_id == instance_id
            ],
            "annotations": saved_annotations,
            "provenance": saved_provenance,
        },
    )
    updated.validate()
    return updated, edit


def _instance_link_signature(graph: AssemblyGraph, unitig_id: str) -> tuple:
    """Return incident link ends, including the reverse strand, for one instance."""
    items = []
    for link in graph.cdbg.links:
        orientation = link.orientation or "++"
        if link.source == unitig_id:
            items.append(("out", link.target, orientation, link.overlap))
        if link.target == unitig_id:
            items.append(("in", link.source, orientation, link.overlap))
    return tuple(sorted(items, key=lambda item: (item[0], item[1], item[2], item[3] is None, item[3] or 0)))


def merge_instances(graph: AssemblyGraph, instance_ids: list[str], target_id: str | None = None) -> tuple[AssemblyGraph, Edit]:
    """Merge instances that share one sequence. Coverage is summed. Colours are united.

    Parallel links that land on the same endpoints after the merge are collapsed.
    """
    if len(set(instance_ids)) < 2:
        raise ValueError("merge needs two instances")
    updated = graph.copy()
    ids = list(dict.fromkeys(instance_ids))
    sequences = {updated.unitig(unitig_id).sequence for unitig_id in ids}
    if len(sequences) != 1:
        raise ValueError("merge requires identical sequences")
    id_set = set(ids)
    if any(
        link.source in id_set and link.target in id_set and link.source != link.target
        for link in graph.cdbg.links
    ):
        raise ValueError("merge refuses instances that are linked to each other")
    signatures = [_instance_link_signature(graph, unitig_id) for unitig_id in ids]
    linked = [signature for signature in signatures if signature]
    if len(linked) >= 2 and len(set(linked)) != 1:
        raise ValueError("merge refuses instances whose incident links differ")
    target = target_id or ids[0]
    if target not in ids:
        raise ValueError("target must be one of the merged instances")
    others = [unitig_id for unitig_id in ids if unitig_id != target]
    snapshot = {
        "unitigs": [copy.deepcopy(updated.unitig(unitig_id)) for unitig_id in ids],
        "mapping": [copy.deepcopy(row) for row in updated.cdbg.mapping if row.unitig_id in set(ids)],
        "links": [
            copy.deepcopy(link)
            for link in updated.cdbg.links
            if link.source in ids or link.target in ids
        ],
        "node_coverage": {unitig_id: updated.node_coverage[unitig_id] for unitig_id in ids},
        "link_coverage": {
            link.link_id: updated.link_coverage[link.link_id]
            for link in updated.cdbg.links
            if link.source in ids or link.target in ids
        },
        "lineage": {unitig_id: dict(updated.lineage[unitig_id]) for unitig_id in ids},
        "colour_weights": {
            unitig_id: copy.deepcopy(updated.colour_weights[unitig_id])
            for unitig_id in ids
            if unitig_id in updated.colour_weights
        },
        "annotations": _snapshot_annotations(updated),
        "provenance": _snapshot_provenance(updated.cdbg),
    }
    colours: set[int] = set()
    coverage = 0.0
    for unitig_id in ids:
        colours.update(updated.unitig(unitig_id).color_ids)
        coverage += updated.node_coverage[unitig_id]
    remap = {unitig_id: target for unitig_id in others}
    other_set = set(others)
    transfer = ColourTransfer(updated)
    merged_weights = transfer.merged_unitigs(ids)
    destinations = {}
    anchor = updated.unitig(target)
    by_member = {r.cfa_node_id: r for r in updated.cdbg.mapping}
    for uid in others:
        source = updated.unitig(uid)
        for u in (source, anchor):
            if len(u.internal_edge_colors) != len(u.internal_edge_ids):
                raise ValueError("merge needs colours for each internal edge")
        if ([by_member[m].length for m in source.members] != [by_member[m].length for m in anchor.members]
                or source.internal_overlaps != anchor.internal_overlaps
                or len(source.internal_edge_ids) != len(anchor.internal_edge_ids)):
            raise ValueError("merge requires matching member boundaries")
        for old, new in zip(source.members, anchor.members):
            destinations["node", old] = ("node", new)
        for old, new in zip(source.internal_edge_ids, anchor.internal_edge_ids):
            destinations["edge", old] = ("edge", new)
    edit_id = _remember(updated, "merge")
    reason = f"merge {','.join(ids)}"
    removed_links = [
        link for link in updated.cdbg.links if link.source in other_set or link.target in other_set
    ]
    existing_target_links: dict[tuple[str, str, str], Link] = {}
    for link in updated.cdbg.links:
        if link.source in other_set or link.target in other_set:
            continue
        if link.source == target or link.target == target:
            key = (link.source, link.target, normalize_orientation(link.orientation))
            if key in existing_target_links:
                raise ValueError("ambiguous parallel link destination")
            existing_target_links[key] = link
    proposal_edits: list[GraphEdit] = [
        _graph_edit(f"{edit_id}-re-{idx}", "remove_edge", link.link_id, reason=reason)
        for idx, link in enumerate(removed_links)
    ]
    proposal_edits.extend(
        _graph_edit(f"{edit_id}-rn-{idx}", "remove_node", unitig_id, reason=reason)
        for idx, unitig_id in enumerate(others)
    )
    planned_adds: dict[tuple[str, str, str], dict] = {}
    extra_non_forward_adds: dict[tuple[str, str, str], dict] = {}
    target_cov_bump: dict[str, float] = {}
    target_color_bump: dict[str, set[int]] = {}
    graph_type = str(updated.cdbg.metadata.get("graph_type", ""))
    add_idx = 0
    for link in removed_links:
        new_source = remap.get(link.source, link.source)
        new_target = remap.get(link.target, link.target)
        orient = normalize_orientation(link.orientation)
        key = (new_source, new_target, orient)
        link_cov = updated.link_coverage[link.link_id]
        if key in existing_target_links:
            keeper = existing_target_links[key]
            target_cov_bump[keeper.link_id] = target_cov_bump.get(keeper.link_id, 0.0) + link_cov
            target_color_bump.setdefault(keeper.link_id, set(keeper.color_ids)).update(link.color_ids)
        elif key in planned_adds:
            planned_adds[key]["coverage"] += link_cov
            planned_adds[key]["colors"].update(link.color_ids)
        elif key in extra_non_forward_adds:
            extra_non_forward_adds[key]["coverage"] += link_cov
            extra_non_forward_adds[key]["colors"].update(link.color_ids)
        else:
            if orient == "++" or graph_type != "de_bruijn":
                params: dict = {"orientation": orient}
                if orient == "++" and link.overlap is not None:
                    params["overlap"] = link.overlap
                elif orient == "++" and graph_type == "de_bruijn" and isinstance(updated.cdbg.k, int):
                    params["overlap"] = updated.cdbg.k - 1
                ge = _graph_edit(
                    f"{edit_id}-ae-{add_idx}",
                    "add_edge",
                    new_source,
                    secondary_target=new_target,
                    parameters=params,
                    reason=reason,
                )
                add_idx += 1
                proposal_edits.append(ge)
                planned_adds[key] = {
                    "edit": ge,
                    "overlap": link.overlap,
                    "colors": set(link.color_ids),
                    "coverage": link_cov,
                }
            else:
                extra_non_forward_adds[key] = {
                    "source": new_source,
                    "target": new_target,
                    "orientation": orient,
                    "overlap": link.overlap,
                    "colors": set(link.color_ids),
                    "coverage": link_cov,
                }
    proposal = EditProposal(
        proposal_id=edit_id,
        edits=tuple(proposal_edits),
        source=PROPOSAL_SOURCE,
    )
    updated.cdbg = _apply_proposal(updated.cdbg, proposal)
    link_by_id = {link.link_id: link for link in updated.cdbg.links}
    for link_id, extra_cov in target_cov_bump.items():
        updated.link_coverage[link_id] += extra_cov
        link_by_id[link_id].color_ids = sorted(target_color_bump[link_id])
    link_targets = {key: link.link_id for key, link in existing_target_links.items()}
    for key, info in planned_adds.items():
        added_id = _added_link_id(proposal, info["edit"])
        added_link = link_by_id[added_id]
        added_link.color_ids = sorted(info["colors"])
        added_link.overlap = info["overlap"]
        updated.link_coverage[added_id] = info["coverage"]
        link_targets[key] = added_id
    for key, info in extra_non_forward_adds.items():
        added_id = updated.alloc_link_id()
        link_targets[key] = added_id
        updated.cdbg.links.append(
            Link(
                link_id=added_id,
                source=info["source"],
                target=info["target"],
                orientation=info["orientation"],
                color_ids=sorted(info["colors"]),
                overlap=info["overlap"],
            )
        )
        updated.link_coverage[added_id] = info["coverage"]
    snapshot["created_links"] = list(set(link_targets.values()) - set(snapshot["link_coverage"]))
    for link in removed_links:
        updated.link_coverage.pop(link.link_id, None)
        key = (remap.get(link.source, link.source), remap.get(link.target, link.target),
               normalize_orientation(link.orientation))
        destinations["edge", link.link_id] = ("edge", link_targets[key])
    target_unitig = updated.unitig(target)
    target_unitig.color_ids = sorted(colours)
    rows = {row.cfa_node_id: row for row in updated.cdbg.mapping if row.unitig_id == target}
    for uid in others:
        source = graph.unitig(uid)
        for old, new in zip(source.members, target_unitig.members):
            rows[new].color_ids = sorted(set(rows[new].color_ids).union(by_member[old].color_ids))
        for i, labels in enumerate(source.internal_edge_colors):
            current = target_unitig.internal_edge_colors[i]
            target_unitig.internal_edge_colors[i] = sorted(set(current).union(labels))
    if merged_weights:
        updated.colour_weights[target] = merged_weights
    updated.cdbg.color_weights = copy.deepcopy(snapshot["provenance"]["color_weights"])
    transfer.parallel_rows(destinations)
    updated.node_coverage[target] = coverage
    snapshot["collapsed_links"] = []
    snapshot["collapsed_coverage"] = {}
    inherited = [target]
    for unitig_id in ids:
        inherited.append(unitig_id)
        inherited.extend(updated.lineage.get(unitig_id, {}).get("parent_instances", []))
        parent = updated.lineage.get(unitig_id, {}).get("parent_instance")
        if parent:
            inherited.append(parent)
    for unitig_id in others:
        updated.node_coverage.pop(unitig_id, None)
        updated.lineage.pop(unitig_id, None)
        updated.colour_weights.pop(unitig_id, None)
    updated.lineage[target]["parent_instances"] = list(dict.fromkeys(inherited))
    _update_families(updated, id_set)
    _retarget_annotations(updated, other_set, target, prefer=target)
    edit = Edit(
        edit_id=edit_id,
        edit_type="merge",
        source_ids=tuple(ids),
        target_ids=(target,),
        reason=reason,
        payload=snapshot,
        proposal=proposal,
    )
    updated.validate()
    return updated, edit


def merge_adjacent(
    graph: AssemblyGraph,
    link_id: str,
    *,
    copy_graph: bool = True,
    union_colours: bool = False,
    allow_uncoloured: bool = False,
) -> tuple[AssemblyGraph, Edit]:
    """Collapse one link into a single unitig.

    The source must have only this outgoing link and the target only this
    incoming link. By default colours must be equal and non-empty.
    An explicit allow_uncoloured permits topology-only joins on graphs
    with no colour dictionary and no endpoint colours.
    ``union_colours`` keeps both colour sets on the joined unitig.
    The stored overlap is consumed. A missing overlap is refused.
    ``copy_graph`` is false when the caller already holds the only copy
    and can accept an in-place edit.
    """
    updated = graph if not copy_graph else graph.copy()
    seq_before = updated._seq
    link = updated.link(link_id)
    if link.overlap is None:
        raise ValueError(f"link {link_id} has no overlap")
    if link.orientation not in (None, "++"):
        raise ValueError(f"adjacent merge requires a ++ link, got {link.orientation}")
    if link.source == link.target:
        raise ValueError(f"adjacent merge refuses a self-loop: {link_id}")
    strand = link.orientation or "++"
    outgoing = [
        item
        for item in updated.cdbg.links
        if item.source == link.source and (item.orientation or "++")[0] == strand[0]
    ]
    incoming = [
        item
        for item in updated.cdbg.links
        if item.target == link.target and (item.orientation or "++")[1] == strand[1]
    ]
    if len(outgoing) != 1 or outgoing[0].link_id != link_id:
        raise ValueError(f"{link.source} is not a simple path into {link_id}")
    if len(incoming) != 1 or incoming[0].link_id != link_id:
        raise ValueError(f"{link.target} is not a simple path out of {link_id}")
    twin_orientation = _twin_orientation(strand)
    reverse_in = [
        item
        for item in updated.cdbg.links
        if item.target == link.source and (item.orientation or "++")[1] == twin_orientation[1]
    ]
    reverse_out = [
        item
        for item in updated.cdbg.links
        if item.source == link.target and (item.orientation or "++")[0] == twin_orientation[0]
    ]
    twin_ids_before = {
        item.link_id
        for item in updated.cdbg.links
        if item.source == link.target
        and item.target == link.source
        and (item.orientation or "++") == twin_orientation
    }
    reverse_target_in = [
        item
        for item in updated.cdbg.links
        if item.target == link.target and (item.orientation or "++")[1] == twin_orientation[1]
    ]
    reverse_source_out = [
        item
        for item in updated.cdbg.links
        if item.source == link.source and (item.orientation or "++")[0] == twin_orientation[0]
    ]
    reverse_links = reverse_in + reverse_out + reverse_target_in + reverse_source_out
    allowed_twins = set(twin_ids_before)
    forward_in = [
        item
        for item in updated.cdbg.links
        if item.target == link.source and (item.orientation or "++")[1] == strand[0]
    ]
    forward_out = [
        item
        for item in updated.cdbg.links
        if item.source == link.target and (item.orientation or "++")[0] == strand[1]
    ]
    for neighbour in (*forward_in, *forward_out):
        allowed_twins.update(
            item.link_id
            for item in updated.cdbg.links
            if item.source == neighbour.target
            and item.target == neighbour.source
            and (item.orientation or "++") == _twin_orientation(neighbour.orientation)
        )
    if len(twin_ids_before) > 1 or any(item.link_id not in allowed_twins for item in reverse_links):
        raise ValueError(f"{link_id} is not a simple path on the reverse strand")
    if reverse_links and not twin_ids_before:
        raise ValueError(f"{link_id} is missing its reverse twin")
    left = updated.unitig(link.source)
    right = updated.unitig(link.target)
    if allow_uncoloured and not updated.cdbg.colors and not left.color_ids and not right.color_ids:
        joined_colours = []
    elif union_colours:
        joined_colours = sorted(set(left.color_ids) | set(right.color_ids))
        if not joined_colours:
            raise ValueError("adjacent colour-union merge requires non-empty colours")
    else:
        if not left.color_ids or list(left.color_ids) != list(right.color_ids):
            raise ValueError("adjacent merge requires equal non-empty colours")
        joined_colours = list(left.color_ids)
    if link.overlap > len(right.sequence):
        raise ValueError(f"overlap on {link_id} is longer than the target")
    if link.overlap and left.sequence[-link.overlap :] != right.sequence[: link.overlap]:
        raise ValueError(f"link {link_id} overlap does not match the sequences")
    mismatched_twins = [
        item.link_id
        for item in updated.cdbg.links
        if item.link_id != link_id
        and item.source == link.target
        and item.target == link.source
        and (item.orientation or "++") == _twin_orientation(link.orientation)
        and item.overlap != link.overlap
    ]
    if mismatched_twins:
        raise ValueError(f"link {link_id} has a reverse twin with a different overlap")
    joined = left.sequence + right.sequence[link.overlap :]
    touched = {link.source, link.target}
    preview_twins = {
        item.link_id
        for item in updated.cdbg.links
        if item.link_id != link_id
        and item.source == link.target
        and item.target == link.source
        and (item.orientation or "++") == _twin_orientation(link.orientation)
        and item.overlap == link.overlap
    }
    for item in updated.cdbg.links:
        if item.link_id == link_id or item.link_id in preview_twins or not item.overlap:
            continue
        if item.source not in touched and item.target not in touched:
            continue
        orientation = item.orientation or "++"
        source_seq = joined if item.source in touched else updated.unitig(item.source).sequence
        target_seq = joined if item.target in touched else updated.unitig(item.target).sequence
        left_seq = _oriented_sequence(source_seq, orientation[0])
        right_seq = _oriented_sequence(target_seq, orientation[1])
        if left_seq[-item.overlap :] != right_seq[: item.overlap]:
            raise ValueError(f"link {item.link_id} overlap does not match the merged sequence")
    snapshot = {
        "unitigs": [copy.deepcopy(updated.unitig(unitig_id)) for unitig_id in touched],
        "mapping": [copy.deepcopy(row) for row in updated.cdbg.mapping if row.unitig_id in touched],
        "links": [
            copy.deepcopy(item)
            for item in updated.cdbg.links
            if item.source in touched or item.target in touched
        ],
        "node_coverage": {unitig_id: updated.node_coverage[unitig_id] for unitig_id in touched},
        "link_coverage": {
            item.link_id: updated.link_coverage[item.link_id]
            for item in updated.cdbg.links
            if item.source in touched or item.target in touched
        },
        "lineage": {unitig_id: dict(updated.lineage[unitig_id]) for unitig_id in touched},
        "colour_weights": {
            unitig_id: copy.deepcopy(updated.colour_weights[unitig_id])
            for unitig_id in touched
            if unitig_id in updated.colour_weights
        },
        "annotations": _snapshot_annotations(updated),
        "provenance": _snapshot_provenance(updated.cdbg),
    }
    coverage = (updated.node_coverage[link.source] + updated.node_coverage[link.target]) / 2.0
    inplace_backup = None
    if not copy_graph:
        touched_links = [
            item
            for item in updated.cdbg.links
            if item.source in touched or item.target in touched
        ]
        inplace_backup = {
            "unitig_ids": [unitig.unitig_id for unitig in updated.cdbg.unitigs],
            "unitigs": {unitig_id: copy.deepcopy(updated.unitig(unitig_id)) for unitig_id in touched},
            "link_ids": [item.link_id for item in updated.cdbg.links],
            "links": {item.link_id: copy.deepcopy(item) for item in touched_links},
            "mapping": [
                (index, copy.deepcopy(row))
                for index, row in enumerate(updated.cdbg.mapping)
                if row.unitig_id in touched
            ],
            "node_coverage": {unitig_id: updated.node_coverage[unitig_id] for unitig_id in touched},
            "link_coverage": {
                item.link_id: updated.link_coverage[item.link_id] for item in touched_links
            },
            "lineage": {unitig_id: dict(updated.lineage[unitig_id]) for unitig_id in touched},
            "colour_weights": {
                unitig_id: copy.deepcopy(updated.colour_weights[unitig_id])
                for unitig_id in touched
                if unitig_id in updated.colour_weights
            },
            "node_coverage_order": list(updated.node_coverage),
            "link_coverage_order": list(updated.link_coverage),
            "lineage_order": list(updated.lineage),
            "colour_weights_order": list(updated.colour_weights),
            "annotations": snapshot["annotations"] if snapshot["annotations"] else None,
            "provenance": snapshot["provenance"],
        }
    try:
        edit = _apply_adjacent_merge(
            updated,
            link=link,
            link_id=link_id,
            touched=touched,
            joined=joined,
            joined_colours=joined_colours,
            coverage=coverage,
            union_colours=union_colours,
            snapshot=snapshot,
        )
    except Exception:
        if inplace_backup is not None:
            _restore_inplace_merge(updated, inplace_backup)
            updated._seq = seq_before
        raise
    return updated, edit


def _restore_inplace_merge(graph: AssemblyGraph, backup: dict) -> None:
    """Put an in-place adjacent merge back in the original record order."""
    restored = {unitig.unitig_id: unitig for unitig in graph.cdbg.unitigs}
    restored.update(backup["unitigs"])
    graph.cdbg.unitigs = [restored[unitig_id] for unitig_id in backup["unitig_ids"]]
    present = {link.link_id: link for link in graph.cdbg.links}
    present.update(backup["links"])
    graph.cdbg.links = [present[link_id] for link_id in backup["link_ids"]]
    original_ids = set(backup["unitig_ids"])
    mapping = [
        row
        for row in graph.cdbg.mapping
        if row.unitig_id in original_ids and row.unitig_id not in backup["unitigs"]
    ]
    for index, row in backup["mapping"]:
        mapping.insert(index, row)
    graph.cdbg.mapping = mapping
    if backup["annotations"] is not None:
        graph.cdbg.annotations = backup["annotations"]
    _restore_provenance(graph.cdbg, backup.get("provenance"))
    graph.node_coverage = _ordered_restore(
        graph.node_coverage, backup["node_coverage"], backup["node_coverage_order"]
    )
    graph.link_coverage = _ordered_restore(
        graph.link_coverage, backup["link_coverage"], backup["link_coverage_order"]
    )
    graph.lineage = _ordered_restore(graph.lineage, backup["lineage"], backup["lineage_order"])
    graph.colour_weights = _ordered_restore(
        graph.colour_weights, backup["colour_weights"], backup["colour_weights_order"]
    )


def _ordered_restore(current: dict, restored: dict, order: list[str]) -> dict:
    """Rebuild ``current`` in ``order``, preferring values from ``restored``."""
    merged = dict(current)
    merged.update(restored)
    return {key: merged[key] for key in order if key in merged}


def _apply_adjacent_merge(
    updated: AssemblyGraph,
    *,
    link,
    link_id: str,
    touched: set[str],
    joined: str,
    joined_colours: list[int],
    coverage: float,
    union_colours: bool,
    snapshot: dict,
) -> Edit:
    """Mutate ``updated`` into the adjacent merge via MetaMetro ``EditProposal``."""
    merged_weights = ColourTransfer(updated).merged_unitigs([link.source, link.target], adjacent=True)
    edit_id = _remember(updated, "merge")
    reason = (
        f"merge adjacent union {link.source} {link.target}"
        if union_colours
        else f"merge adjacent {link.source} {link.target}"
    )
    twin_ids = {
        item.link_id
        for item in updated.cdbg.links
        if item.link_id != link_id
        and item.source == link.target
        and item.target == link.source
        and (item.orientation or "++") == _twin_orientation(link.orientation)
        and item.overlap == link.overlap
    }
    proposal_edits = [
        _graph_edit(f"{edit_id}-rt-{idx}", "remove_edge", twin_id, reason=reason)
        for idx, twin_id in enumerate(sorted(twin_id for twin_id in twin_ids if twin_id))
    ]
    proposal_edits.append(
        _graph_edit(
            f"{edit_id}-m",
            "merge_unitigs",
            link.source,
            secondary_target=link.target,
            parameters={"link_id": link_id},
            reason=reason,
        )
    )
    proposal = EditProposal(
        proposal_id=edit_id,
        edits=tuple(proposal_edits),
        source=PROPOSAL_SOURCE,
    )
    extra_non_forward = [
        item
        for item in updated.cdbg.links
        if item.link_id != link_id
        and item.link_id not in twin_ids
        and (item.source == link.source or item.target == link.target)
    ]
    empty_twins = {twin_id for twin_id in twin_ids if not twin_id}
    if extra_non_forward or empty_twins:
        staged_cdbg = copy.copy(updated.cdbg)
        hidden = {item.link_id for item in extra_non_forward} | empty_twins
        staged_cdbg.links = [item for item in updated.cdbg.links if item.link_id not in hidden]
        drop_weights_outside_colours(staged_cdbg, kind="cdbg")
        edited_cdbg = _apply_proposal(staged_cdbg, proposal)
    else:
        edited_cdbg = _apply_proposal(updated.cdbg, proposal)
    unitig_parents = edited_cdbg.metadata["edit_provenance"]["unitig_parents"]
    new_id = next(iter(unitig_parents))
    if extra_non_forward:
        for item in extra_non_forward:
            if item.link_id in twin_ids:
                continue
            cloned = copy.deepcopy(item)
            if cloned.source in touched:
                cloned.source = new_id
            if cloned.target in touched:
                cloned.target = new_id
            edited_cdbg.links.append(cloned)
    merged_unitig = next(u for u in edited_cdbg.unitigs if u.unitig_id == new_id)
    merged_unitig.color_ids = list(joined_colours)
    # Apply onto updated.cdbg in-place so copy_graph=False callers see the mutated object.
    updated.cdbg.unitigs = edited_cdbg.unitigs
    updated.cdbg.links = edited_cdbg.links
    updated.cdbg.mapping = edited_cdbg.mapping
    updated.cdbg.annotations = edited_cdbg.annotations
    updated.cdbg.metadata = edited_cdbg.metadata
    drop_weights_outside_colours(updated.cdbg, kind="cdbg")
    if merged_weights:
        updated.colour_weights[new_id] = merged_weights
    drop_ids = {link_id, *twin_ids}
    for drop_id in drop_ids:
        updated.link_coverage.pop(drop_id, None)
    inherited = []
    for unitig_id in touched:
        inherited.append(unitig_id)
        inherited.extend(updated.lineage.get(unitig_id, {}).get("parent_instances", []))
        parent = updated.lineage.get(unitig_id, {}).get("parent_instance")
        if parent:
            inherited.append(parent)
    for unitig_id in touched:
        updated.node_coverage.pop(unitig_id, None)
        updated.lineage.pop(unitig_id, None)
        updated.colour_weights.pop(unitig_id, None)
    updated.node_coverage[new_id] = coverage
    updated.lineage[new_id] = {
        "parent_instance": link.source,
        "parent_instances": list(dict.fromkeys(inherited)),
        "sequence_hash": sequence_hash(joined),
    }
    _update_families(updated, touched)
    _retarget_annotations(updated, touched, new_id, prefer=link.source)
    edit = Edit(
        edit_id=edit_id,
        edit_type="merge",
        source_ids=(link.source, link.target),
        target_ids=(new_id,),
        reason=reason,
        payload=snapshot,
        proposal=proposal,
    )
    _require_link_overlaps(
        updated,
        {
            item.link_id
            for item in updated.cdbg.links
            if item.source == new_id or item.target == new_id
        },
    )
    updated.validate()
    return edit


def _oriented_sequence(sequence: str, strand: str) -> str:
    if strand == "+":
        return sequence
    if strand == "-":
        return sequence.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]
    raise ValueError(f"strand must be + or -, got {strand}")


def _require_link_overlaps(graph: AssemblyGraph, link_ids: set[str] | None = None) -> None:
    """Refuse a merge that leaves a stored overlap unmatched."""
    for link in graph.cdbg.links:
        if link_ids is not None and link.link_id not in link_ids:
            continue
        if not link.overlap:
            continue
        orientation = link.orientation or "++"
        left = _oriented_sequence(graph.unitig(link.source).sequence, orientation[0])
        right = _oriented_sequence(graph.unitig(link.target).sequence, orientation[1])
        if left[-link.overlap :] != right[: link.overlap]:
            raise ValueError(f"link {link.link_id} overlap does not match the merged sequence")


def _collapse_parallel(graph: AssemblyGraph, only_link_ids: set[str] | None = None) -> None:
    """Sum coverage of links that share endpoints, orientation, and colours.

    ``only_link_ids`` limits the collapse to groups touched by a merge.
    """
    grouped: dict[tuple, list[Link]] = {}
    for link in graph.cdbg.links:
        key = (link.source, link.target, link.orientation, link.overlap, tuple(link.color_ids))
        grouped.setdefault(key, []).append(link)
    kept: list[Link] = []
    coverage: dict[str, float] = {}
    for links in grouped.values():
        if only_link_ids is not None and not any(link.link_id in only_link_ids for link in links):
            kept.extend(links)
            for link in links:
                coverage[link.link_id] = graph.link_coverage[link.link_id]
            continue
        head = links[0]
        total = sum(graph.link_coverage[link.link_id] for link in links)
        kept.append(head)
        coverage[head.link_id] = total
        for link in links[1:]:
            graph.link_coverage.pop(link.link_id, None)
    graph.cdbg.links = kept
    graph.link_coverage = coverage


def _resolve_split_colours(
    original_colors: list[int],
    n_groups: int,
    *,
    colour_masks: list[set[int] | list[int] | dict[int, int | bool]] | None = None,
    colour_weights: list[dict[int, float]] | None = None,
) -> tuple[list[list[int]], list[dict[int, float] | None]]:
    """Partition a unitig's colours across split groups by binary mask or [0, 1] weights."""
    if colour_masks is not None and colour_weights is not None:
        raise ValueError("pass at most one of colour_masks or colour_weights")
    orig_set = set(original_colors)
    if colour_masks is not None:
        if len(colour_masks) != n_groups:
            raise ValueError("colour_masks length must match groups")
        group_colors: list[list[int]] = []
        for mask in colour_masks:
            if isinstance(mask, dict):
                kept: set[int] = set()
                for cid, flag in mask.items():
                    if cid not in orig_set:
                        raise ValueError(f"colour {cid} not present on unitig")
                    if flag not in (0, 1, False, True):
                        raise ValueError(f"binary mask value for colour {cid} must be 0/1 or bool, got {flag!r}")
                    if flag:
                        kept.add(cid)
            else:
                kept = set(mask)
                unknown = kept - orig_set
                if unknown:
                    raise ValueError(f"mask colours not present on unitig: {sorted(unknown)}")
            group_colors.append([cid for cid in original_colors if cid in kept])
        return group_colors, [None] * n_groups
    if colour_weights is not None:
        if len(colour_weights) != n_groups:
            raise ValueError("colour_weights length must match groups")
        group_colors = []
        group_weights: list[dict[int, float] | None] = []
        for entry in colour_weights:
            parsed: dict[int, float] = {}
            for cid, weight in entry.items():
                if cid not in orig_set:
                    raise ValueError(f"colour {cid} not present on unitig")
                w = float(weight)
                if not (0.0 <= w <= 1.0):
                    raise ValueError(f"colour weight for {cid} must be in [0, 1], got {weight!r}")
                parsed[cid] = w
            group_colors.append([cid for cid in original_colors if parsed.get(cid, 0.0) > 0.0])
            group_weights.append(parsed)
        return group_colors, group_weights
    return [list(original_colors) for _ in range(n_groups)], [None] * n_groups


def paired_split_groups(
    graph: AssemblyGraph, uid: str, groups: list[list[str]], palette: set[int]
) -> list[list[str]] | None:
    """Match both ends only on a complete bijection of unique observed labels."""
    if any(len(group) != 1 for group in groups):
        return None
    wanted = {group[0] for group in groups}
    routes = [{}, {}]
    used = set()
    for link in graph.cdbg.links:
        if uid not in (link.source, link.target) or link.link_id in used:
            continue
        if link.source == link.target:
            return None
        ori = normalize_orientation(link.orientation)
        side = int(ori[0] == "+" if link.source == uid else ori[1] == "-")
        pair = _cut_twins(graph, link.link_id)
        used.update(pair)
        colours = palette.intersection(link.color_ids)
        if len(colours) != 1 or any(palette.intersection(graph.link(e).color_ids) != colours for e in pair):
            return None
        cid = next(iter(colours))
        if cid in routes[side]:
            return None
        routes[side][cid] = next((e for e in pair if e in wanted), link.link_id)
    if routes[0].keys() != routes[1].keys() or len(routes[0]) != len(groups):
        return None
    for side in (0, 1):
        if set(routes[side].values()) == wanted:
            mates = {lid: routes[1 - side][cid] for cid, lid in routes[side].items()}
            return [[lid, mates[lid]] for lid, in groups]
    return None


def split_groups_with_twins(graph: AssemblyGraph, groups: list[list[str]]) -> list[list[str]]:
    """Move a stored reverse-complement link with its forward representative."""
    expanded = []
    assigned = set()
    for group in groups:
        members = list(_with_twins(graph, tuple(group)))
        if assigned.intersection(members):
            raise ValueError("reverse twins must stay in the same split group")
        assigned.update(members)
        expanded.append(members)
    return expanded


def split_instance(
    graph: AssemblyGraph,
    instance_id: str,
    groups: list[list[str]],
    *,
    share_to: dict[str, tuple[int, ...]] | None = None,
    colour_masks: list[set[int] | list[int] | dict[int, int | bool]] | None = None,
    colour_weights: list[dict[int, float]] | None = None,
) -> tuple[AssemblyGraph, Edit]:
    """Replace one instance with one instance per link group.

    Each group lists representative links. Their reverse twins move with them. Incident links
    left out of every group are copied onto each new instance, with coverage
    split in proportion to the grouped link coverage. Optional ``colour_masks``
    (binary 0/1 masks) or ``colour_weights`` (per-colour weights in ``[0, 1]``)
    partition the original unitig's colours across the new instances.

    With `share_to` every ungrouped physical link needs an explicit tuple
    of destination group indices. Its reverse twin follows automatically.
    Only recipients share its coverage and proportional colour weights.
    """
    if len(groups) < 2:
        raise ValueError("split needs two groups")
    updated = graph.copy()
    unitig = updated.unitig(instance_id)
    named = [link_id for group in groups for link_id in group]
    if len(named) != len(set(named)):
        raise ValueError("a link cannot sit in two split groups")
    incident = [
        link.link_id
        for link in updated.cdbg.links
        if link.source == instance_id or link.target == instance_id
    ]
    unknown = [link_id for link_id in named if link_id not in incident]
    if unknown:
        raise ValueError(f"links are not incident to {instance_id}: {unknown}")
    if any(not group for group in groups):
        raise ValueError("split groups must be non-empty")
    weights = [sum(updated.link_coverage[lid] for lid in group) for group in groups]
    if not any(weights):
        weights = [1.0] * len(groups)
    groups = split_groups_with_twins(updated, groups)
    moved = {lid for group in groups for lid in group}
    leftover = [lid for lid in incident if lid not in moved]
    recipients = {}
    if share_to is not None:
        for lid, targets in share_to.items():
            if lid not in leftover:
                raise ValueError(f"{lid} must be an ungrouped incident link")
            if (len(targets) < 2 or any(type(i) is not int or not 0 <= i < len(groups) for i in targets)
                    or len(set(targets)) != len(targets)):
                raise ValueError("a shared link needs distinct valid destination indices")
            for twin in _cut_twins(updated, lid):
                if twin not in leftover or twin in recipients:
                    raise ValueError("a physical link can only be shared once")
                recipients[twin] = tuple(sorted(targets))
        if set(recipients) != set(leftover):
            raise ValueError("explicit routing must account for every incident link")
    weight_total = sum(weights)
    snapshot = {
        "unitig": copy.deepcopy(unitig),
        "mapping": [copy.deepcopy(row) for row in updated.cdbg.mapping if row.unitig_id == instance_id],
        "links": [copy.deepcopy(updated.link(link_id)) for link_id in incident],
        "node_coverage": updated.node_coverage[instance_id],
        "link_coverage": {link_id: updated.link_coverage[link_id] for link_id in incident},
        "lineage": dict(updated.lineage[instance_id]),
        "colour_weights": copy.deepcopy(updated.colour_weights.get(instance_id)),
        "annotations": _snapshot_annotations(updated),
        "provenance": _snapshot_provenance(updated.cdbg),
        "created": [],
    }
    orig_graph_id = str(updated.cdbg.metadata.get("graph_id", ""))
    group_colors, group_weights = _resolve_split_colours(
        list(unitig.color_ids),
        len(groups),
        colour_masks=colour_masks,
        colour_weights=colour_weights,
    )
    parent_coverage = updated.node_coverage[instance_id]
    new_ids: list[str] = []
    for weight, part_colors, part_weights in zip(weights, group_colors, group_weights):
        new_id = _copy_instance(updated, unitig, part_colors, parent_coverage * weight / weight_total)
        inherited = [instance_id, *updated.lineage.get(instance_id, {}).get("parent_instances", [])]
        parent_id = updated.lineage.get(instance_id, {}).get("parent_instance")
        if parent_id:
            inherited.append(parent_id)
        updated.lineage[new_id]["parent_instances"] = list(dict.fromkeys(inherited))
        if part_weights is not None:
            updated.colour_weights[new_id] = dict(part_weights)
        new_ids.append(new_id)
    snapshot["created"] = list(new_ids)
    edit_id = _remember(updated, "split")
    reason = f"split {instance_id}"
    proposal_edits: list[GraphEdit] = [
        _graph_edit(f"{edit_id}-re-{idx}", "remove_edge", link_id, reason=reason)
        for idx, link_id in enumerate(incident)
    ]
    proposal_edits.append(
        _graph_edit(f"{edit_id}-rn", "remove_node", instance_id, reason=reason)
    )
    planned_adds: list[dict] = []
    extra_non_forward_adds: list[dict] = []
    graph_type = str(updated.cdbg.metadata.get("graph_type", ""))
    add_idx = 0

    def _schedule_link(
        orig_link: Link,
        target_new_id: str,
        cov: float,
        preserve_id: str | None = None,
    ) -> None:
        nonlocal add_idx
        new_source = target_new_id if orig_link.source == instance_id else orig_link.source
        new_target = target_new_id if orig_link.target == instance_id else orig_link.target
        orient = normalize_orientation(orig_link.orientation)
        if orient == "++" or graph_type != "de_bruijn":
            params: dict = {"orientation": orient}
            if orient == "++" and orig_link.overlap is not None:
                params["overlap"] = orig_link.overlap
            elif orient == "++" and graph_type == "de_bruijn" and isinstance(updated.cdbg.k, int):
                params["overlap"] = updated.cdbg.k - 1
            ge = _graph_edit(
                f"{edit_id}-ae-{add_idx}",
                "add_edge",
                new_source,
                secondary_target=new_target,
                parameters=params,
                reason=reason,
            )
            add_idx += 1
            proposal_edits.append(ge)
            planned_adds.append(
                {
                    "edit": ge,
                    "origin": orig_link.link_id,
                    "preserve_id": preserve_id,
                    "overlap": orig_link.overlap,
                    "colors": list(orig_link.color_ids),
                    "coverage": cov,
                }
            )
        else:
            extra_non_forward_adds.append(
                {
                    "origin": orig_link.link_id,
                    "preserve_id": preserve_id,
                    "source": new_source,
                    "target": new_target,
                    "orientation": orient,
                    "overlap": orig_link.overlap,
                    "colors": list(orig_link.color_ids),
                    "coverage": cov,
                }
            )

    for new_id, group in zip(new_ids, groups):
        for link_id in group:
            _schedule_link(
                updated.link(link_id),
                new_id,
                updated.link_coverage[link_id],
                preserve_id=link_id,
            )
    link_fractions = {}
    for link_id in leftover:
        original = updated.link(link_id)
        total = updated.link_coverage[link_id]
        indices = recipients.get(link_id, tuple(range(len(new_ids))))
        shares = [weights[i] for i in indices]
        if not any(shares):
            shares = [1.0] * len(indices)
        subtotal = sum(shares)
        link_fractions[link_id] = shares
        for index, share in zip(indices, shares, strict=True):
            _schedule_link(
                original,
                new_ids[index],
                total * share / subtotal,
                preserve_id=link_id if index == indices[0] else None,
            )

    proposal = EditProposal(
        proposal_id=edit_id,
        edits=tuple(proposal_edits),
        source=PROPOSAL_SOURCE,
    )
    updated.cdbg = _apply_proposal(updated.cdbg, proposal)
    updated.cdbg.metadata["edit_provenance"]["parent_graph_id"] = orig_graph_id
    for new_id in new_ids:
        updated.cdbg.metadata["edit_provenance"]["unitig_parents"][new_id] = [instance_id]
    link_parents = updated.cdbg.metadata["edit_provenance"].setdefault("link_parents", {})
    link_by_id = {link.link_id: link for link in updated.cdbg.links}
    for link_id in incident:
        updated.link_coverage.pop(link_id, None)
    copied_links = {lid: [] for lid in incident}
    preserved_link_ids: set[str] = set()
    for info in planned_adds:
        added_id = _added_link_id(proposal, info["edit"])
        added_link = link_by_id[added_id]
        final_id = info["preserve_id"] or added_id
        if final_id != added_id:
            added_link.link_id = final_id
            if added_id in link_parents:
                link_parents[final_id] = link_parents.pop(added_id)
            preserved_link_ids.add(final_id)
        added_link.color_ids = list(info["colors"])
        added_link.overlap = info["overlap"]
        updated.link_coverage[final_id] = info["coverage"]
        copied_links[info["origin"]].append(final_id)
    for info in extra_non_forward_adds:
        added_id = info["preserve_id"] or updated.alloc_link_id()
        if info["preserve_id"]:
            preserved_link_ids.add(added_id)
        updated.cdbg.links.append(
            Link(
                link_id=added_id,
                source=info["source"],
                target=info["target"],
                orientation=info["orientation"],
                color_ids=list(info["colors"]),
                overlap=info["overlap"],
            )
        )
        updated.link_coverage[added_id] = info["coverage"]
        copied_links[info["origin"]].append(added_id)
    updated.cdbg.color_weights = copy.deepcopy(snapshot["provenance"]["color_weights"])
    if share_to is not None:
        snapshot["share_to"] = recipients
        snapshot["link_copies"] = copied_links
        for parent, copies in copied_links.items():
            for child in copies:
                link_parents[child] = parent
    ColourTransfer(updated).split(unitig, new_ids, weights, copied_links,
                                  link_fractions=link_fractions, explicit=colour_weights is not None)
    if colour_masks is not None or colour_weights is not None:
        drop_weights_outside_colours(updated.cdbg, kind="cdbg")
    if preserved_link_ids and snapshot["annotations"]:
        _restore_preserved_edge_cfa_annotations(updated.cdbg, snapshot["annotations"], preserved_link_ids)
    automatic = colour_masks is None and colour_weights is None
    _update_families(updated, {instance_id}, tuple(new_ids) if automatic else ())
    updated.node_coverage.pop(instance_id, None)
    updated.lineage.pop(instance_id, None)
    updated.colour_weights.pop(instance_id, None)
    _retarget_annotations(updated, {instance_id}, None)
    edit = Edit(
        edit_id=edit_id,
        edit_type="split",
        source_ids=(instance_id,),
        target_ids=tuple(new_ids),
        reason=reason,
        payload=snapshot,
        proposal=proposal,
    )
    updated.validate()
    return updated, edit


def split_unitig_boundary(
    graph: AssemblyGraph,
    unitig_id: str,
    cut_after: int,
) -> tuple[AssemblyGraph, Edit]:
    """Split a multi-member unitig at a CFA member boundary via MetaMetro ``split_unitig``."""
    updated = graph.copy()
    unitig = updated.unitig(unitig_id)
    incident = [
        link.link_id
        for link in updated.cdbg.links
        if link.source == unitig_id or link.target == unitig_id
    ]
    snapshot = {
        "unitig": copy.deepcopy(unitig),
        "mapping": [copy.deepcopy(row) for row in updated.cdbg.mapping if row.unitig_id == unitig_id],
        "links": [copy.deepcopy(updated.link(link_id)) for link_id in incident],
        "node_coverage": updated.node_coverage[unitig_id],
        "link_coverage": {link_id: updated.link_coverage[link_id] for link_id in incident},
        "lineage": dict(updated.lineage[unitig_id]),
        "colour_weights": copy.deepcopy(updated.colour_weights.get(unitig_id)),
        "annotations": _snapshot_annotations(updated),
        "provenance": _snapshot_provenance(updated.cdbg),
        "created": [],
    }
    edit_id = _remember(updated, "split")
    reason = f"split unitig {unitig_id} after member {cut_after}"
    proposal = EditProposal(
        proposal_id=edit_id,
        edits=(
            _graph_edit(
                f"{edit_id}-su",
                "split_unitig",
                unitig_id,
                parameters={"cut_after": cut_after},
                reason=reason,
            ),
        ),
        source=PROPOSAL_SOURCE,
    )
    updated.cdbg = _apply_proposal(updated.cdbg, proposal)
    unitig_parents = updated.cdbg.metadata["edit_provenance"]["unitig_parents"]
    created = [u.unitig_id for u in updated.cdbg.unitigs if u.unitig_id in unitig_parents]
    snapshot["created"] = list(created)
    parent_cov = snapshot["node_coverage"]
    inherited = [unitig_id, *snapshot["lineage"].get("parent_instances", [])]
    if snapshot["lineage"].get("parent_instance"):
        inherited.append(snapshot["lineage"]["parent_instance"])
    updated.node_coverage.pop(unitig_id, None)
    updated.lineage.pop(unitig_id, None)
    updated.colour_weights.pop(unitig_id, None)
    _update_families(updated, {unitig_id})
    for new_id in created:
        child = updated.unitig(new_id)
        updated.node_coverage[new_id] = parent_cov
        updated.lineage[new_id] = {
            "parent_instance": unitig_id,
            "parent_instances": list(dict.fromkeys(inherited)),
            "sequence_hash": sequence_hash(child.sequence),
        }
        if snapshot["colour_weights"] is not None:
            updated.colour_weights[new_id] = copy.deepcopy(snapshot["colour_weights"])
    for link_id in updated.cdbg.metadata["edit_provenance"].get("link_parents", {}):
        updated.link_coverage.setdefault(link_id, parent_cov)
    _retarget_annotations(updated, {unitig_id}, None)
    edit = Edit(
        edit_id=edit_id,
        edit_type="split",
        source_ids=(unitig_id,),
        target_ids=tuple(created),
        reason=reason,
        payload=snapshot,
        proposal=proposal,
    )
    updated.validate()
    return updated, edit


def restore_split(graph: AssemblyGraph, edit: Edit) -> AssemblyGraph:
    """Inverse of ``split_instance`` and ``split_unitig_boundary``."""
    if edit.edit_type != "split":
        raise ValueError(edit.edit_type)
    updated = graph.copy()
    created = set(edit.payload["created"])
    touched = {
        link.link_id
        for link in updated.cdbg.links
        if link.source in created or link.target in created
    }
    updated.cdbg.links = [link for link in updated.cdbg.links if link.link_id not in touched]
    for link_id in touched:
        updated.link_coverage.pop(link_id, None)
    for unitig_id in created:
        _drop_unitig(updated, unitig_id)
    unitig = copy.deepcopy(edit.payload["unitig"])
    updated.cdbg.unitigs.append(unitig)
    updated.cdbg.mapping.extend(copy.deepcopy(edit.payload["mapping"]))
    updated.cdbg.links.extend(copy.deepcopy(edit.payload["links"]))
    updated.node_coverage[unitig.unitig_id] = edit.payload["node_coverage"]
    updated.link_coverage.update(edit.payload["link_coverage"])
    updated.lineage[unitig.unitig_id] = dict(edit.payload["lineage"])
    if edit.payload.get("colour_weights") is not None:
        updated.colour_weights[unitig.unitig_id] = copy.deepcopy(edit.payload["colour_weights"])
    if "annotations" in edit.payload:
        updated.cdbg.annotations = copy.deepcopy(edit.payload["annotations"])
    _restore_provenance(updated.cdbg, edit.payload.get("provenance"))
    updated.validate()
    return updated


def _cut_twins(graph: AssemblyGraph, link_id: str) -> tuple[str, ...]:
    """Return ``link_id`` and its unique reverse-complement twin, when the graph stores one."""
    link = graph.link(link_id)
    want = (link.target, link.source, _twin_orientation(link.orientation))
    matches = [
        other.link_id
        for other in graph.cdbg.links
        if other.link_id != link_id
        and (other.source, other.target, normalize_orientation(other.orientation)) == want
        and other.overlap == link.overlap
    ]
    if len(matches) > 1:
        raise ValueError(f"link {link_id} has more than one reverse twin")
    if matches:
        reverse = graph.link(matches[0])
        claimants = [
            other.link_id
            for other in graph.cdbg.links
            if other.link_id != matches[0]
            and (other.source, other.target, normalize_orientation(other.orientation))
            == (reverse.target, reverse.source, _twin_orientation(reverse.orientation))
            and other.overlap == reverse.overlap
        ]
        if claimants != [link_id]:
            raise ValueError(f"link {link_id} does not have a unique reverse twin")
    return (link_id, *matches)


def cut_link(
    graph: AssemblyGraph,
    link_id: str,
    *,
    reason: str,
    removed: tuple[str, ...] | None = None,
) -> tuple[AssemblyGraph, Edit]:
    """Remove one link and its reverse-complement twin. Both unitigs stay.

    Unitig colours and coverage do not change. ``reason`` records the candidate
    signals that allowed the cut. ``removed`` is the already resolved link and
    twin ids; when omitted, the twin is resolved from the graph.
    """
    updated = graph.copy()
    removed = _cut_twins(updated, link_id) if removed is None else removed
    payload = {
        "links": [copy.deepcopy(updated.link(item)) for item in removed],
        "link_coverage": {item: updated.link_coverage[item] for item in removed},
        "link_ids": [link.link_id for link in updated.cdbg.links],
        "k": updated.cdbg.metadata.get("k"),
        "endpoint_sequences": {
            unitig_id: updated.unitig(unitig_id).sequence
            for item in removed
            for unitig_id in (updated.link(item).source, updated.link(item).target)
        },
        "annotations": _snapshot_annotations(updated),
        "provenance": _snapshot_provenance(updated.cdbg),
    }
    edit_id = _remember(updated, "debranch")
    named_removed = tuple(item for item in removed if item)
    proposal: EditProposal | None = None
    if named_removed:
        proposal = EditProposal(
            proposal_id=edit_id,
            edits=tuple(
                _graph_edit(f"{edit_id}-re-{idx}", "remove_edge", item, reason=reason)
                for idx, item in enumerate(named_removed)
            ),
            source=PROPOSAL_SOURCE,
        )
        updated.cdbg = _apply_proposal(updated.cdbg, proposal)
    drop_empty = {item for item in removed if not item}
    if drop_empty:
        updated.cdbg.links = [link for link in updated.cdbg.links if link.link_id not in drop_empty]
    for item in removed:
        updated.link_coverage.pop(item, None)
    _retarget_annotations(updated, set(), None)
    edit = Edit(
        edit_id=edit_id,
        edit_type="debranch",
        source_ids=removed,
        target_ids=(),
        reason=reason,
        payload=payload,
        proposal=proposal,
    )
    updated.validate()
    return updated, edit


def restore_debranch(graph: AssemblyGraph, edit: Edit) -> AssemblyGraph:
    """Put back the link and twin removed by ``cut_link``."""
    if edit.edit_type != "debranch":
        raise ValueError(edit.edit_type)
    updated = graph.copy()
    restored = {link.link_id: link for link in updated.cdbg.links}
    for link in edit.payload["links"]:
        restored[link.link_id] = copy.deepcopy(link)
    order = edit.payload.get("link_ids", [link.link_id for link in updated.cdbg.links])
    updated.cdbg.links = [restored[link_id] for link_id in order if link_id in restored]
    updated.link_coverage.update(edit.payload["link_coverage"])
    if "annotations" in edit.payload:
        updated.cdbg.annotations = copy.deepcopy(edit.payload["annotations"])
    _restore_provenance(updated.cdbg, edit.payload.get("provenance"))
    updated.validate()
    return updated


def revert(graph: AssemblyGraph, edit: Edit) -> AssemblyGraph:
    """Apply the inverse edit."""
    if edit.edit_type == "split_merge":
        split, merge = edit.payload["parts"]
        return revert(revert(graph, merge), split)
    if edit.edit_type == "pop":
        return restore_pop(graph, edit)
    if edit.edit_type == "duplicate":
        original = edit.payload["original"]
        merged, _merge_edit = merge_instances(graph, list(edit.target_ids), original)
        saved = {
            (row.cfa_node_id, row.ordinal): list(row.color_ids)
            for row in edit.payload.get("mapping", [])
        }
        for row in merged.cdbg.mapping:
            if row.unitig_id != original:
                continue
            colours = saved.get((row.cfa_node_id, row.ordinal))
            if colours is not None:
                row.color_ids = colours
        if "annotations" in edit.payload:
            merged.cdbg.annotations = copy.deepcopy(edit.payload["annotations"])
        _restore_provenance(merged.cdbg, edit.payload.get("provenance"))
        if edit.payload.get("original_weights") is not None:
            merged.colour_weights[original] = copy.deepcopy(edit.payload["original_weights"])
        merged.validate()
        return merged
    if edit.edit_type == "split":
        return restore_split(graph, edit)
    if edit.edit_type == "merge":
        return _restore_merge(graph, edit)
    if edit.edit_type == "debranch":
        return restore_debranch(graph, edit)
    raise ValueError(edit.edit_type)


def _restore_merge(graph: AssemblyGraph, edit: Edit) -> AssemblyGraph:
    updated = graph.copy()
    payload = edit.payload
    target = edit.target_ids[0]
    _drop_unitig(updated, target)
    owned = {link.link_id for link in payload["links"]}
    owned.update(link.link_id for link in payload.get("collapsed_links", []))
    owned.update(payload.get("created_links", []))
    if target not in edit.source_ids:
        owned.update(
            link.link_id
            for link in updated.cdbg.links
            if link.source == target or link.target == target
        )
    updated.cdbg.links = [link for link in updated.cdbg.links if link.link_id not in owned]
    for link_id in owned:
        updated.link_coverage.pop(link_id, None)
    updated.cdbg.unitigs.extend(copy.deepcopy(payload["unitigs"]))
    updated.cdbg.mapping.extend(copy.deepcopy(payload["mapping"]))
    updated.cdbg.links.extend(copy.deepcopy(payload["links"]))
    updated.node_coverage.update(payload["node_coverage"])
    updated.link_coverage.update(payload["link_coverage"])
    updated.lineage.update({key: dict(value) for key, value in payload["lineage"].items()})
    present = {link.link_id for link in updated.cdbg.links}
    for link in payload.get("collapsed_links", []):
        if link.link_id not in present:
            updated.cdbg.links.append(copy.deepcopy(link))
            updated.link_coverage[link.link_id] = payload["collapsed_coverage"][link.link_id]
    for unitig_id, weights in payload.get("colour_weights", {}).items():
        updated.colour_weights[unitig_id] = copy.deepcopy(weights)
    if "annotations" in payload:
        updated.cdbg.annotations = copy.deepcopy(payload["annotations"])
    _restore_provenance(updated.cdbg, payload.get("provenance"))
    updated.validate()
    return updated
