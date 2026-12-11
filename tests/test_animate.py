"""Pinned-layout animation of iterative splits."""

from __future__ import annotations

from pathlib import Path

import pytest

from bubbleblower.animate import animate_states, colour_partition_states, fork_resolution_states, layout_states
from bubbleblower.fixtures import strain_bubble
from bubbleblower.graph import records_to_tocumg
from bubbleblower.search import greedy_search

pytestmark = pytest.mark.mandatory


def test_greedy_records_a_frame_after_each_accepted_edit() -> None:
    """The optional frame list starts at the input and grows once per edit."""
    frames: list = []
    result = greedy_search(strain_bubble(), max_iterations=5, frames=frames)
    assert len(frames) == len(result.edits) + 1
    assert frames[0].member_ids() == strain_bubble().member_ids()
    assert frames[-1].member_ids() == result.graph.member_ids()


def test_colour_partition_splits_the_strain_bubble(tmp_path: Path) -> None:
    """Different taxon colours on the two branches split the shared source."""
    frames, edits = colour_partition_states(strain_bubble(), namespace="sample")
    assert edits
    assert edits[0].edit_type == "split"
    assert len(frames) == len(edits) + 1
    layouts = layout_states(frames, edits, seed=0)
    moved = set(edits[0].source_ids) | set(edits[0].target_ids)
    for node_id in layouts[0]:
        if node_id in layouts[1] and node_id not in moved and node_id not in _neighbours(frames[1], moved):
            assert layouts[1][node_id] == layouts[0][node_id]
    gif = animate_states(frames, edits, tmp_path / "strain.gif", namespace="sample", seconds=5.0)
    assert gif.is_file()
    assert gif.stat().st_size > 0


def test_fork_resolution_splits_every_outgoing_fork() -> None:
    """Two separate out-degree-2 nodes are both split, and none remain."""
    graph = records_to_tocumg(
        graph_id="two_forks",
        colors=[
            {"color_id": "0", "namespace": "type", "value": "residential"},
            {"color_id": "1", "namespace": "type", "value": "cycleway"},
        ],
        nodes=[
            {"id": "S", "sequence": "AAAAAA", "colors": [0], "coverage": 1.0},
            {"id": "A", "sequence": "CCCCCC", "colors": [0], "coverage": 1.0},
            {"id": "B", "sequence": "GGGGGG", "colors": [1], "coverage": 1.0},
            {"id": "P", "sequence": "TTTTTT", "colors": [0], "coverage": 1.0},
            {"id": "C", "sequence": "ACACAC", "colors": [0], "coverage": 1.0},
            {"id": "D", "sequence": "GTGTGT", "colors": [1], "coverage": 1.0},
        ],
        links=[
            {"id": "eSA", "source": "S", "target": "A", "colors": [0], "coverage": 1.0},
            {"id": "eSB", "source": "S", "target": "B", "colors": [1], "coverage": 1.0},
            {"id": "ePC", "source": "P", "target": "C", "colors": [0], "coverage": 1.0},
            {"id": "ePD", "source": "P", "target": "D", "colors": [1], "coverage": 1.0},
        ],
    )
    frames, edits = fork_resolution_states(graph)
    assert len(edits) == 2
    assert len(frames) == 3
    from bubbleblower.animate import _incident_ids

    outgoing, incoming = _incident_ids(frames[-1])
    assert all(len(links) <= 1 for links in outgoing.values())
    assert all(len(links) <= 1 for links in incoming.values())


def test_fork_resolution_splits_an_incoming_junction() -> None:
    """A node with two incoming links and one outgoing link is split too."""
    graph = records_to_tocumg(
        graph_id="in_fork",
        colors=[{"color_id": "0", "namespace": "type", "value": "residential"}],
        nodes=[
            {"id": "A", "sequence": "AAAAAA", "colors": [0], "coverage": 1.0},
            {"id": "B", "sequence": "CCCCCC", "colors": [0], "coverage": 1.0},
            {"id": "S", "sequence": "GGGGGG", "colors": [0], "coverage": 1.0},
            {"id": "T", "sequence": "TTTTTT", "colors": [0], "coverage": 1.0},
        ],
        links=[
            {"id": "eAS", "source": "A", "target": "S", "colors": [0], "coverage": 1.0},
            {"id": "eBS", "source": "B", "target": "S", "colors": [0], "coverage": 1.0},
            {"id": "eST", "source": "S", "target": "T", "colors": [0], "coverage": 1.0},
        ],
    )
    frames, edits = fork_resolution_states(graph)
    assert len(edits) == 1
    assert len(frames) == 2
    from bubbleblower.animate import _incident_ids

    outgoing, incoming = _incident_ids(frames[-1])
    assert all(len(links) <= 1 for links in outgoing.values())
    assert all(len(links) <= 1 for links in incoming.values())


def test_relax_leaves_a_distant_node_fixed() -> None:
    """A node outside the free set keeps its coordinate."""
    from bubbleblower.animate import _relax

    positions = {"a": (0.0, 0.0), "b": (1.0, 0.0), "c": (3.0, 0.0)}
    relaxed = _relax(positions, [("a", "b"), ("b", "c")], {"a"})
    assert relaxed["c"] == positions["c"]
    assert relaxed["b"] == positions["b"]


def _neighbours(graph, seeds: set[str]) -> set[str]:
    found: set[str] = set()
    for link in graph.cdbg.links:
        if link.source in seeds or link.target in seeds:
            found.add(link.source)
            found.add(link.target)
    return found


def test_edge_labels_colour_edges_without_a_colour_layer(tmp_path: Path, monkeypatch) -> None:
    """Gold labels from outside the graph colour the edges and are not written onto it (#1210)."""
    import bubbleblower.animate as animate

    frames, edits = colour_partition_states(strain_bubble(), namespace="sample")
    colours_before = [list(frame.cdbg.colors or []) for frame in frames]
    links = [link.link_id for link in frames[0].cdbg.links]
    labels = {links[0]: ("primary",), links[1]: ("primary", "service")}
    seen: dict = {}

    def capture(pictures, palette, namespace, label_of, *args, **kwargs):
        seen["palette"] = palette
        seen["namespace"] = namespace
        seen["labels"] = {link.link_id: label_of(graph, link) for graph, _ in pictures for link in graph.cdbg.links}
        Path(args[-1]).write_bytes(b"x")

    monkeypatch.setattr(animate, "_write_animation", capture)
    animate_states(frames, edits, tmp_path / "gold.gif", namespace="road type", edge_labels=labels, seconds=1.0)
    assert seen["namespace"] == "road type"
    assert set(seen["palette"]) == {"primary", "service", "Other", "No label"}
    assert seen["labels"][links[0]] == "primary"
    assert seen["labels"][links[1]] == "Other"
    assert all(seen["labels"][link_id] == "No label" for link_id in links[2:])
    assert [list(frame.cdbg.colors or []) for frame in frames] == colours_before


def test_edge_labels_write_a_gif(tmp_path: Path) -> None:
    frames, edits = colour_partition_states(strain_bubble(), namespace="sample")
    labels = {link.link_id: ("primary",) for link in frames[0].cdbg.links}
    gif = animate_states(frames, edits, tmp_path / "gold.gif", namespace="not_a_layer", edge_labels=labels, seconds=1.0)
    assert gif.is_file() and gif.stat().st_size > 0
    with pytest.raises(ValueError, match="not on the graph"):
        animate_states(frames, edits, tmp_path / "layer.gif", namespace="not_a_layer", seconds=1.0)


def test_render_roxel_passes_gold_type_edge_labels_and_separates_no_label(tmp_path, monkeypatch) -> None:
    """Smoke test for figures/resolution/render_roxel.py (kills A2 and A3) and legend separation (#1215)."""
    import importlib.util
    from metametro.formats.cfa.io import dump_cfa
    from metametro.formats.cfa.model import CfaGraph

    bench = tmp_path / "roxel"
    cfa = CfaGraph(
        metadata={
            "schema_version": "1.0",
            "graph_id": "roxel_tiny",
            "graph_type": "repeat",
            "contract": "metagenome_to_graph",
            "contract_version": "1.0",
            "features": {"node": {"color_set": "color_set"}, "edge": {"orientation": "orientation", "color_set": "color_set"}},
        },
        sequences={"n1": "ACGT", "n2": "TGCA", "n3": "GCTA"},
        nodes=[
            {"node_id": "n1", "color_set": ""},
            {"node_id": "n2", "color_set": ""},
            {"node_id": "n3", "color_set": ""},
        ],
        edges=[
            {"edge_id": "e1", "source": "n1", "target": "n2", "orientation": "++", "color_set": ""},
            {"edge_id": "e2", "source": "n1", "target": "n3", "orientation": "++", "color_set": ""},
        ],
        colors=[],
        node_header=["node_id", "color_set"],
        edge_header=["edge_id", "source", "target", "orientation", "color_set"],
    )
    dump_cfa(cfa, bench / "cfa")
    gt = bench / "ground_truth"
    gt.mkdir(parents=True, exist_ok=True)
    (gt / "type_nodes.tsv").write_text("node_id\ttype\n", encoding="utf-8")
    (gt / "type_edges.tsv").write_text("edge_id\ttype\ne1\tunclassified\n", encoding="utf-8")

    spec = importlib.util.spec_from_file_location(
        "render_roxel", Path(__file__).resolve().parents[1] / "figures" / "resolution" / "render_roxel.py"
    )
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    captured: dict = {}

    def _fake_animate(frames, edits, out, **kwargs):
        captured["frames"] = frames
        captured["edits"] = edits
        captured["kwargs"] = kwargs
        from bubbleblower.animate import _label_palette, _pick_label

        labels = kwargs["edge_labels"]
        vals = {v for vals_t in labels.values() for v in vals_t}
        palette = _label_palette(vals, kwargs["namespace"])
        captured["palette"] = palette
        captured["e1_label"] = _pick_label(list(labels.get("e1", ())))
        captured["e2_label"] = _pick_label(list(labels.get("e2", ())))

    monkeypatch.setattr(mod, "animate_states", _fake_animate)
    out = tmp_path / "roxel.gif"
    assert mod.main(["--cfa", str(bench / "cfa"), "--out", str(out), "--seconds", "1.0"]) == 0
    assert captured["kwargs"]["namespace"] == "type"
    assert captured["kwargs"]["edge_labels"] == {"e1": ("unclassified",)}
    assert captured["e1_label"] == "unclassified"
    assert captured["e2_label"] == "No label"
    assert "unclassified" in captured["palette"]
    assert "No label" in captured["palette"]
    assert "Unclassified" not in captured["palette"]
