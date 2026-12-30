"""Search variants and contracted output tables."""

from __future__ import annotations

import inspect
import sys
from pathlib import Path

import pytest
from metametro.contracts.colouring import WEIGHTED_POLICY

from bubbleblower.edits import merge_adjacent
from bubbleblower.fixtures import error_bubble
from bubbleblower.graph import records_to_tocumg
from bubbleblower.pipeline import load_assembly
from bubbleblower.report import write_result
from bubbleblower.search import beam_search, greedy_search, mcmc_search

pytestmark = pytest.mark.mandatory


def test_beam_and_mcmc_do_not_lose_score() -> None:
    graph = error_bubble()
    greedy = greedy_search(graph, max_iterations=5)
    beam = beam_search(graph, beam_width=4, max_iterations=5)
    chain = mcmc_search(graph, n_steps=15, seed=1)
    assert greedy.scores[-1].total > greedy.scores[0].total
    assert beam.scores[-1].total >= greedy.scores[0].total
    assert chain.scores[-1].total >= chain.scores[0].total - 1e-6
    assert greedy.edits
    assert greedy.edits[0].edit_type == "pop"
    assert greedy.edits[0].bubble_id
    assert beam.scores[-1].total > beam.scores[0].total
    assert "E" not in beam.graph.member_ids()
    assert "E" not in greedy.graph.member_ids()


def _unitig_chain(count: int):
    nodes = []
    links = []
    for index in range(count):
        nodes.append(
            {
                "id": f"N{index}",
                "sequence": "ACGTACGT",
                "colors": [0],
                "coverage": 10.0,
            }
        )
        if index:
            links.append(
                {
                    "id": f"e{index}",
                    "source": f"N{index - 1}",
                    "target": f"N{index}",
                    "colors": [0],
                    "coverage": 10.0,
                }
            )
    graph = records_to_tocumg(
        graph_id="beam_chain",
        colors=[{"color_id": "0", "namespace": "sample", "value": "taxon_1"}],
        nodes=nodes,
        links=links,
    )
    for link in graph.cdbg.links:
        link.overlap = 0
    return graph


def test_beam_round_never_keeps_the_same_state_twice() -> None:
    source, start = inspect.getsourcelines(beam_search)
    beam_line = start + next(
        index for index, line in enumerate(source) if line.strip().startswith("beam = [")
    )
    rounds: list[tuple[list[int], list[int]]] = []

    def tracer(frame, event, _arg):
        if event == "line" and frame.f_code is beam_search.__code__ and frame.f_lineno == beam_line:
            chosen = frame.f_locals["chosen"]
            rounds.append(([item[1] for item in chosen], [id(item[3]) for item in chosen]))
        return tracer

    previous = sys.gettrace()
    sys.settrace(tracer)
    try:
        beam_search(
            _unitig_chain(2),
            beam_width=3,
            max_iterations=3,
            min_score_gain=-3,
            max_runtime_s=None,
        )
    finally:
        sys.settrace(previous)
    assert rounds
    for state_ids, graph_ids in rounds:
        assert len(state_ids) == len(set(state_ids))
        assert len(graph_ids) == len(set(graph_ids))


def test_result_tables_round_trip_coverage(tmp_path: Path) -> None:
    result = greedy_search(error_bubble(), max_iterations=4)
    write_result(result, tmp_path)
    assert (tmp_path / "bubble_results.tsv").is_file()
    assert (tmp_path / "edit_history.tsv").is_file()
    assert (tmp_path / "state_scores.tsv").is_file()
    loaded = load_assembly(tmp_path / "resolved")
    assert loaded.node_coverage.keys() == result.graph.node_coverage.keys()
    for unitig_id, coverage in result.graph.node_coverage.items():
        assert loaded.node_coverage[unitig_id] == pytest.approx(coverage)
    header, *rows = (tmp_path / "bubble_results.tsv").read_text(encoding="utf-8").splitlines()
    columns = header.split("\t")
    assert "selected_edit" in columns
    edit_col = columns.index("selected_edit")
    assert any(row.split("\t")[edit_col] == "pop" for row in rows)
    history_header = (tmp_path / "edit_history.tsv").read_text(encoding="utf-8").splitlines()[1].split("\t")
    assert history_header[1] != history_header[2] or history_header[9] == "no"


def test_state_scores_separate_forks_bubbles_and_colour(tmp_path: Path) -> None:
    """state_scores.tsv reports forks, detected bubbles, and the colour term apart."""
    result = greedy_search(error_bubble(), max_iterations=4)
    write_result(result, tmp_path)
    header, first, *_rest = (tmp_path / "state_scores.tsv").read_text(encoding="utf-8").splitlines()
    columns = header.split("\t")
    assert {"colour_score", "n_forks", "n_bubbles"} <= set(columns)
    row = dict(zip(columns, first.split("\t")))
    assert int(row["n_bubbles"]) == 1
    assert int(row["n_forks"]) >= 1
    assert float(row["colour_score"]) == pytest.approx(result.scores[0].colour)
    last = dict(zip(columns, (tmp_path / "state_scores.tsv").read_text(encoding="utf-8").splitlines()[-1].split("\t")))
    assert int(last["n_bubbles"]) == 0

def test_read_support_term_in_score_and_state_scores(tmp_path: Path) -> None:
    """Attached read support contributes to S(G) and is written to state_scores.tsv."""
    from bubbleblower.detect import detect_bubbles
    from bubbleblower.edits import pop_branch
    from bubbleblower.score import read_support_score, score_graph

    base = error_bubble()
    base_score = score_graph(base)
    assert base_score.read_support == 0.0

    supported = base.copy()
    bubble = detect_bubbles(supported)[0]
    branch_index, branch = next(
        (idx, br)
        for idx, br in enumerate(bubble.branches)
        if any(supported.node_coverage[uid] <= 5.0 for uid in br.path)
    )
    branch_links = list(branch.links)
    assert branch_links
    supported.read_support = {lid: 25.0 for lid in branch_links}

    with_reads = score_graph(supported)
    assert with_reads.read_support == pytest.approx(read_support_score(supported))
    assert with_reads.read_support > 0.0
    assert with_reads.total == pytest.approx(base_score.total + with_reads.read_support)

    popped, _edit = pop_branch(supported, bubble, branch_index)
    assert read_support_score(popped) == 0.0

    result = greedy_search(supported, max_iterations=4)
    write_result(result, tmp_path)
    header, first, *_rest = (tmp_path / "state_scores.tsv").read_text(encoding="utf-8").splitlines()
    columns = header.split("\t")
    assert "read_support_score" in columns
    row = dict(zip(columns, first.split("\t")))
    assert float(row["read_support_score"]) == pytest.approx(result.scores[0].read_support)


@pytest.mark.parametrize("overlap,expected", [(0, (0.5, 0.5)), (4, (0.54, 0.46))])
def test_adjacent_order_changes_numeric_evidence_on_overlapping_sequences(overlap, expected):
    graph = _unitig_chain(3)
    for link in graph.cdbg.links:
        link.overlap = overlap
    graph.colour_policies["sample"] = WEIGHTED_POLICY
    for i, weight in enumerate((0.1, 0.5, 0.9)):
        graph.colour_weights[graph.unitig_id_for_member(f"N{i}")] = {0: weight}
    for order, value in zip([("e1", "e2"), ("e2", "e1")], expected):
        state = graph
        for lid in order:
            state, _ = merge_adjacent(state, lid)
        joined, = state.cdbg.unitigs
        assert joined.sequence == "ACGT" * (6 - overlap // 2)
        assert state.colour_weights[joined.unitig_id][0] == pytest.approx(value)
