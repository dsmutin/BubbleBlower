"""Verify independent scoring on tiny in-memory examples."""
import runpy
from pathlib import Path

import pytest

from bubbleblower.edits import split_instance, merge_adjacent
from bubbleblower.graph import records_to_tocumg, semantic_signature
from bubbleblower.ml_launch import load_default_launch_gcn
from bubbleblower.sequence_search import sequence_search
from scripts.reference_replay import contexts
from scripts.reference_score import score, references
from scripts.reference_summary import summary

pytestmark = pytest.mark.mandatory


@pytest.mark.parametrize('policy', ['beam', 'mcts'])
def test_learned_order_is_bounded_and_preserves_guides(policy):
    graph = runpy.run_path(str(Path(__file__).with_name('test_continuity.py')))['_junction']()
    uid = graph.unitig_id_for_member
    pairs = {frozenset((uid(x), uid(y))) for x, y in ('LA', 'RB')}
    opts = dict(policy=policy, support=pairs, depth=2, budget=40)
    signature = semantic_signature(graph)
    parent = sequence_search(graph, uid('S'), **opts)
    result = sequence_search(graph, uid('S'), ml_model=load_default_launch_gcn(), **opts)
    assert parent.inference_states == parent.reordered_states == 0
    assert result.inference_states >= 1
    assert 0 <= result.reordered_states <= result.inference_states
    assert result.attempts <= 40
    assert all(t['veto'] for t in result.trace if t['lost'])
    assert result.selected is not None
    assert result.trace[result.selected]['lost'] == 0
    assert semantic_signature(graph) == signature


def test_crossings_survive_join_and_handle_reverse_links():
    seq = dict(L='GTAC', R='ATAC', S='ACCG', A='CGTT', B='GGCG')
    graph = records_to_tocumg(
        graph_id='paths', colors=[],
        nodes=[dict(id=k, sequence=v, coverage=10, colors=[]) for k, v in seq.items()],
        links=[dict(id=a+b, source=a, target=b, orientation=strand, colors=[], coverage=5)
               for a, b, strand in [('L','S','++'), ('R','S','++'), ('S','A','++'), ('S','B','+-')]])
    for link in graph.cdbg.links:
        link.overlap = 2
    assert len(contexts(graph, 'ACCG')) == 2  # both left flanks are T
    child, _ = split_instance(graph, graph.unitig_id_for_member('S'), [['LS','SA'], ['RS','SB']])
    out, _ = merge_adjacent(child, 'LS', allow_uncoloured=True)
    assert contexts(out, 'ACCG') == contexts(child, 'ACCG') == contexts(graph, 'CGGT')
    out.cdbg.links[0].overlap = None
    with pytest.raises(ValueError, match='unverified overlap'):
        contexts(out, 'ACCG')


def test_count_reference_paths_missing_from_parent_and_kmer_losses():
    parent = dict(uid='root', crossings=['AAAC', 'AAAG'], signature='a',
                  shape=dict(branch_excess=2, isolated=0))
    trial = dict(parent, crossings=['AAAG'], signature='b', ops=['split'])
    row, = score([trial], {'root':parent}, {'a':{'A','C'}, 'b':{'C','T'}}, {'A','AAAC','AAAT'})
    assert (row['gold'], row['available'], row['tp'], row['fp'], row['fn']) == (2,1,0,1,2)
    assert row['added_absent'] == row['lost_true'] == 1


def test_reference_inventory_fails_closed(tmp_path):
    p = tmp_path / 'counts.csv'
    p.write_text('taxid,N_sample\nGCF_1.2,1\n')
    with pytest.raises(ValueError, match='differs'):
        references(tmp_path, p)


def test_summary_counts_crossings_per_site_but_contigs_per_search():
    fields = dict(cohort='test', component='component', signature='s', changed='0',
                  branches='0', isolates='0', added_true='0', added_absent='0',
                  lost_true='0', lost_absent='0', gold='3', available='2', possible='4',
                  tp='2', fn='1', fp='2', retained='2', exact='0', degree='4',
                  scope='control', method='retain', backend='fixed', attempts='',
                  inference='', reordered='')
    controls = [dict(fields, uid=u) for u in ('a', 'b')]
    other = [dict(r, method='beam', scope='global', backend='coverage', added_true='5')
             for r in controls]
    keep, beam = summary(controls + other, 'test', 42)
    assert keep['f1'] == round(4/7, 6)
    assert (beam['tp'], beam['trials'], beam['sites'], beam['added_true']) == (4,1,2,5)
    with pytest.raises(ValueError, match='incomplete panel'):
        list(summary(controls + other[:1], 'test', 42))
