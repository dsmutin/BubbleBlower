"""Repeat-aware routing and rollback on small exact graph cases."""

from itertools import product
from pathlib import Path
import runpy

import pytest

from bubbleblower.edits import revert, split_instance
from bubbleblower.graph import records_to_tocumg, semantic_signature
from bubbleblower.junction import _arms
from bubbleblower.repeat_routes import crossing_words, repeat_plans, spanning_counts
from bubbleblower.sequence_search import repeat_split, sequence_search, through_pairs

pytestmark = pytest.mark.mandatory


def fixture(module, name):
    return runpy.run_path(str(Path(__file__).with_name(module)))[name]()


def test_shared_arm_preserves_crossings_twin_coverage_and_reverts():
    graph = fixture('test_route_mcts.py', '_graph')
    ids = graph.unitig_id_for_member
    pairs = {frozenset((ids(a), ids(b))): 5 for a,b in ('ad','bd','be','cf')}
    result = repeat_plans(_arms(graph, ids('x')), pairs)
    plan = next(p for p in result.plans if p.copies == 1 and p.kept == pairs.keys())
    child, edit = split_instance(graph, ids('x'), list(map(list,plan.groups)), share_to=dict(plan.shared))
    assert through_pairs(graph, child, ids('x'), [edit]) == set(pairs)
    assert len(edit.payload['share_to']) == 2  # forward plus reciprocal
    for lid, targets in edit.payload['link_copies'].items():
        assert sum(child.link_coverage[t] for t in targets) == pytest.approx(graph.link_coverage[lid])
    assert semantic_signature(revert(child, edit)) == semantic_signature(graph)


def test_full_four_by_four_refuses_and_missing_corner_can_share():
    sides = ({x:x for x in 'abcd'}, {x:x for x in 'efgh'})
    counts = {frozenset(pair):4 for pair in product(*sides)}
    assert repeat_plans(sides, counts).reason == 'all_protected'
    del counts[frozenset('ah')]
    assert repeat_plans(sides, counts, max_extra=2).reason == 'copy_limit'
    choice = repeat_plans(sides, counts, max_extra=3)
    assert choice.plans and all(p.kept == counts.keys() and p.copies == 3 for p in choice.plans)
    assert repeat_plans(sides, counts, required=[('a','h')]).reason == 'all_protected'


def test_direct_partial_split_and_instance_cap():
    g = fixture('test_route_mcts.py', '_graph')
    uid = g.unitig_id_for_member
    counts = {frozenset((uid(a), uid(b))): 6 for a,b in ('ad','ae','bd','bf','ce','cf')}
    out = repeat_split(g, uid('x'), counts, max_extra=3)
    assert out.selected == 0 and not out.abstention
    assert through_pairs(g, out.graph, uid('x'), out.edits) == counts.keys()
    assert out.trace[0]['copies'] == 3
    assert all(len(targets) == 2 for targets in out.edits[0].payload['share_to'].values())
    assert semantic_signature(revert(out.graph, out.edits[0])) == semantic_signature(g)
    refused = repeat_split(g, uid('x'), counts, max_extra=3, max_instances=len(g.cdbg.unitigs))
    assert refused.abstention == 'instance_limit'
    assert not refused.edits and semantic_signature(refused.graph) == semantic_signature(g)


@pytest.mark.parametrize('policy', ['beam','mcts'])
def test_abstain_without_depth_and_take_supported_two_step_improvement(policy):
    graph = fixture('test_continuity.py','_junction')
    uid = graph.unitig_id_for_member
    pairs = {frozenset((uid(x),uid(y))) for x,y in ('LA','RB')}
    orig = semantic_signature(graph)
    for counts, reason in [({}, 'no_spans'), (dict.fromkeys(pairs,2), 'all_protected')]:
        result = sequence_search(graph, uid('S'), policy=policy, spanning=counts)
        assert not result.attempts and not result.edits and result.selected is None
        assert result.abstention == reason
        assert semantic_signature(result.graph) == orig
    good = sequence_search(graph, uid('S'), policy=policy, spanning=dict.fromkeys(pairs,3), depth=2)
    assert good.abstention is None and good.edits[0].edit_type == 'split'
    assert through_pairs(graph, good.graph, uid('S'), good.edits) == pairs
    assert semantic_signature(graph) == orig
    rejected = sequence_search(graph, uid('S'), spanning=dict.fromkeys(pairs,3), min_gain=1e6)
    assert rejected.abstention == 'no_eligible_endpoint'
    assert not rejected.edits and semantic_signature(rejected.graph) == orig


def test_read_evidence_orientation_and_per_read_deduplication():
    graph = records_to_tocumg(
        graph_id='paths', colors=[],
        nodes=[dict(id=k, sequence=v, coverage=10, colors=[]) for k,v in
               dict(L='GTAC', R='AGAC', S='ACCG', A='CGTT', B='GGCG').items()],
        links=[dict(id=a+b, source=a, target=b, orientation=strand, colors=[], coverage=5)
               for a,b,strand in [('L','S','++'), ('R','S','++'), ('S','A','++'), ('S','B','+-')]])
    for link in graph.cdbg.links:
        link.overlap = 2
    words = crossing_words(graph,graph.unitig_id_for_member('S'))
    assert len(words) == 4
    ids = graph.unitig_id_for_member
    counts = spanning_counts(words, ['TACCGTTACCGT','ACGGTA','GACCGC','ACCG'])
    assert counts == {frozenset((ids('L'),ids('A'))):2, frozenset((ids('R'),ids('B'))):1}
    graph.unitig(ids('L')).sequence = 'GGAC'
    assert crossing_words(graph, ids('S')) == {}


def test_capacity_applies_before_width():
    sides = ({x:x for x in 'abc'}, {x:x for x in 'def'})
    counts = {frozenset(pair):4 for pair in ('ad', 'be', 'cf')}
    plan, = repeat_plans(sides, counts, width=1, max_groups=2).plans
    assert len(plan.groups) == 2 and plan.kept > counts.keys()


@pytest.mark.parametrize('left,right', [('ab','cd'), ('ab','cde'), ('abc','def')])
def test_every_small_binary_evidence_matrix(left, right):
    pairs = list(map(frozenset, product(left, right)))
    sides = ({x:x for x in left}, {x:x for x in right})
    for values in product([0, 3], repeat=len(pairs)):
        counts = dict(zip(pairs, values))
        observed = {p for p, n in counts.items() if n}
        weak = set(left + right) - set().union(*observed)
        for cap in (0, 1, 6):
            decision = repeat_plans(sides, counts, width=100, max_extra=cap)
            assert decision.protected == observed | {p for p in pairs if weak & p}
            for plan in decision.plans:
                blocks = [set(g) for g in plan.groups]
                for v, destinations in plan.shared:
                    for i in destinations:
                        blocks[i].add(v)
                assert set.union(*blocks) == set(left + right)
                assert all(g & set(left) and g & set(right) for g in blocks)
                assert sum(map(len, blocks)) - len(left + right) == plan.copies <= cap
                assert {frozenset(ab) for g in blocks for ab in
                        product(g & set(left), g & set(right))} == plan.kept
                assert decision.protected <= plan.kept < set(pairs)


@pytest.mark.parametrize('counts', [{frozenset('ab'):3}, {frozenset('ac'):-1}, {frozenset('ad'):True}])
def test_bad_spanning_counts_fail_early(counts):
    with pytest.raises(ValueError):
        repeat_plans(({'a':'a','b':'b'},{'c':'c','d':'d'}),counts)
