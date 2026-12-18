"""Search variants and contracted output tables."""

from __future__ import annotations

from pathlib import Path

import pytest

from bubbleblower.fixtures import error_bubble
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
