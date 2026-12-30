"""Freeze predictions without opening reference sequences. See docs/reference-replay.md."""
import argparse
from collections import Counter, defaultdict
from dataclasses import asdict
from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter

from metametro.formats.cfa.io import load_cfa
from metametro.contracts.assembly import fastg_to_cfa, read_fastq

from bubbleblower.contigs import contig_sequences
from bubbleblower.detect import detect_bubbles
from bubbleblower.edits import revert
from bubbleblower.graph import semantic_signature
from bubbleblower.junction import _arms, junction_beam
from bubbleblower.ml_launch import load_launch_gcn
from bubbleblower.modes import resolve_mode
from bubbleblower.repeat_routes import crossing_words
from bubbleblower.search import greedy_search, beam_search, mcmc_search, _classify_and_launch
from bubbleblower.sequence_search import sequence_search, through_pairs, repeat_split
from bubbleblower.structure import _edges, structure
from scripts.replay_multik import _components, _component

CLASSIFIERS = ('coverage', 'gcn_pyg', 'multimodal', 'gcn_numpy')


def digest(path):
    """Fingerprint a file in bounded memory."""
    h = sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1048576), b''):
            h.update(chunk)
    return h.hexdigest()


def reverse(s):
    """Return the opposite strand."""
    return s.translate(str.maketrans('ACGTN', 'TGCAN'))[::-1]


def contexts(g, centre):
    """Spell one extra base per side through all occurrences, including joins."""
    flanks = defaultdict(set)
    sequences = {u.unitig_id: u.sequence.upper() for u in g.cdbg.unitigs}
    for a, b, overlap in _edges(g):
        for (u, i), (v, j) in [(a, b), (b, a)]:
            s = sequences[v] if j == 0 else reverse(sequences[v])
            t = sequences[u] if i == 1 else reverse(sequences[u])
            if overlap is None or not 0 < overlap < min(len(s), len(t)) or t[-overlap:] != s[:overlap]:
                raise ValueError(f"unverified overlap at {u} {v}")
            base = s[overlap]
            flanks[u, i].add(base if i == 1 else reverse(base))
    words = set()
    for u, s in sequences.items():
        for query in {centre, reverse(centre)}:
            i = s.find(query)
            while i >= 0:
                j = i + len(query)
                left = s[i-1] if i else flanks[u, 0]
                right = s[j] if j < len(s) else flanks[u, 1]
                for x in left:
                    for y in right:
                        word = x + query + y
                        words.add(min(word, reverse(word)))
                i = s.find(query, i+1)
    return sorted(words)


def inputs(args):
    """Select complete components and fixed focus IDs before any search."""
    if args.profile:
        profile = json.loads(args.profile.read_text())
        if digest(args.graph) != profile['sha256']['21']:
            raise ValueError("unexpected FASTG revision")
        cfa = fastg_to_cfa(args.graph, k=21, graph_id='initial')
        sites = {r['uid']: sum(map(len, r['flows'])) for r in profile['sites']}
    else:
        cfa = load_cfa(args.graph)
        if cfa.labels or {c['namespace'] for c in cfa.colors} != {'sample'}:
            raise ValueError('only sample colours and no labels expected')
        sites = None
    parts = _components(cfa)
    grouped = defaultdict(list)
    if sites is None:
        for part in sorted(set(map(frozenset, parts.values())), key=lambda p: (-len(p), min(p))):
            if len(part) > getattr(args, 'limit', 500):
                continue
            g = _component(cfa, part)
            for u in g.cdbg.unitigs:
                arms = _arms(g, u.unitig_id)
                if arms and len(u.members) == 1:
                    grouped[min(part)].append((u.members[0], sum(map(len, arms))))
        # All degree five or higher, first four degree-four controls per component.
        for key, rows in grouped.items():
            take = None if getattr(args, 'all_sites', False) else 4
            grouped[key] = sorted(r for r in rows if r[1] > 4) + sorted(r for r in rows if r[1] == 4)[:take]
    else:
        controls = 0
        for uid, degree in sorted(sites.items()):
            if len(parts[uid]) > getattr(args, 'limit', 500) or degree < 5 or (degree == 5 and controls >= 4):
                continue
            controls += degree == 5
            grouped[min(parts[uid])].append((uid, degree))
    if not grouped:
        raise ValueError('empty cohort')
    for key, rows in grouped.items():
        if getattr(args, 'focus', None):
            rows = [(u, d) for u, d in rows if u == args.focus]
            if not rows:
                continue
        g = _component(cfa, parts[key])
        g.validate()
        yield key, g, rows


def read_counts(words, paths):
    """Scan input reads in both orientations. No identifiers enter the counts."""
    import ahocorasick
    counts = Counter()
    if not words:
        return counts
    matcher = ahocorasick.Automaton()
    for word in sorted(words):
        matcher.add_word(word, word)
        matcher.add_word(reverse(word), word)
    matcher.make_automaton()
    for path in paths:
        for _, seq in read_fastq(path, allow_interleaved=True):
            counts.update({w for _, w in matcher.iter(seq)})
    return counts


def whole(g, name, mode, model, args):
    """Apply one of the six CLI strategies under a transaction limit."""
    opts = dict(max_runtime_s=None, mode=mode, ml_model=model, max_debranch=0)
    if name == 'mcmc':
        return mcmc_search(g, seed=args.seed, n_steps=args.steps, **opts)
    if name == 'beam':
        return beam_search(g, beam_width=4, max_iterations=args.steps, **opts)
    return greedy_search(g, ranking='global' if name == 'greedy' else name,
                         max_iterations=args.steps, **opts)


def predict(args):
    """Emit one JSON object per trial. These rows contain private graph sequences."""
    model = load_launch_gcn(args.checkpoint)
    if model.backend != 'pyg':
        raise ValueError("expected a PyG checkpoint")
    matched = {}
    if getattr(args, 'match', None):
        if args.panel != 'repeat':
            raise ValueError('budget matching requires the repeat panel')
        with args.match.open() as f:
            for line in f:
                row = json.loads(line)
                if row['scope'] == 'local' and row['method'] == 'beam':
                    matched[row['uid'], row['backend']] = row['attempts']
        if not matched:
            raise ValueError('no beam budgets')
    cohort = inputs(args)
    aware = args.panel in ('aware', 'direct')
    if aware:
        if not args.reads or len({p.resolve() for p in args.reads}) != len(args.reads):
            raise ValueError('supply distinct input FASTQ files')
        cohort = list(cohort)
        words = {u: crossing_words(g, g.unitig_id_for_member(u))
                 for _, g, rows in cohort for u, _ in rows}
        counts = read_counts(set().union(*words.values()), args.reads)
    for component, g, rows in cohort:
        if component in args.skip_component:
            continue
        parent = semantic_signature(g)
        bubbles = detect_bubbles(g)
        if args.panel == 'launches':
            for mode in args.classifiers:
                _, calls = _classify_and_launch(g, bubbles, mode, model if mode == 'gcn_pyg' else None)
                counts = Counter(d.action for d in calls.values())
                yield dict(component=component, units=len(g.cdbg.unitigs), backend=mode,
                           bubbles=len(bubbles), calls=len(calls),
                           **{key: counts[key] for key in ('none', 'split', 'merge')})
            continue
        ctr = {u: g.unitig_id_for_member(u) for u, _ in rows}
        cache = {}

        def record(scope, name, backend, h, start, result=None, focus=None, extra=None):
            elapsed = perf_counter() - start
            h.validate()
            if semantic_signature(g) != parent:
                raise RuntimeError("parent mutated")
            signature = sha256(repr(semantic_signature(h)).encode()).hexdigest()
            if signature not in cache:
                cache[signature] = ([s for _, s in contig_sequences(h)], {})
            sequences, crossings = cache[signature]
            for u, d in rows:
                if focus is not None and u != focus:
                    continue
                if u not in crossings:
                    crossings[u] = contexts(h, g.unitig(ctr[u]).sequence.upper())
                yield dict(component=component, uid=u, degree=d, units=len(g.cdbg.unitigs),
                           bubbles=len(bubbles), scope=scope, method=name, backend=backend,
                           seconds=elapsed, signature=signature, shape=asdict(structure(h)),
                           ops=[e.edit_type for e in result.edits] if result is not None else None,
                           attempts=getattr(result, 'attempts', None),
                           inference=getattr(result, 'inference_states', None),
                           reordered=getattr(result, 'reordered_states', None),
                           crossings=crossings[u], contigs=sequences, **(extra or {}))

        yield from record('control', 'retain', 'fixed', g, perf_counter())
        if args.panel in ('global', 'both'):
            for mode in args.classifiers:
                for name in ('greedy', 'component', 'balanced', 'continuity', 'beam', 'mcmc'):
                    t = perf_counter()
                    res = whole(g, name, mode, model if mode == 'gcn_pyg' else None, args)
                    yield from record('global', name, mode, res.graph, t, res)
            for name in (() if args.skip_fixed else ('colour_pop', 'colour_topology', 'kmer_divergence')):
                t = perf_counter()
                h = resolve_mode(g, name)
                yield from record('control', name, 'fixed', h, t)
        if args.panel in ('local', 'both', 'repeat', 'aware', 'paths', 'direct'):
            for u, d in rows:
                uid = ctr[u]
                sides = _arms(g, uid)
                if not sides or sum(map(len, sides)) != d:
                    raise ValueError('junction changed during compaction')
                for routing in (('exclusive', 'shared', 'mcts') if args.panel in ('local', 'both') else ()):
                    t = perf_counter()
                    r = junction_beam(g, uid, routing=routing, seed=args.seed, max_trials=args.budget)
                    yield from record('routing', routing, 'fixed', r.graph, t, r, u)
                policies = ('mcts',) if args.panel == 'repeat' else ('beam', 'mcts')
                if args.panel == 'direct':
                    policies = ('split',)
                for policy in policies:
                    for net in ((None,) if policy == 'split' else (None, model)):
                        t = perf_counter()
                        backend = 'pyg' if net else 'plain'
                        budget = matched[u,backend] if matched else args.budget
                        spans = {pair: counts[w] for w, pair in words[u].items()} if aware else None
                        if policy == 'split':
                            r = repeat_split(g, uid, spans, min_depth=args.min_depth,
                                             max_instances=args.limit+24, max_extra=args.max_extra)
                        else:
                            r = sequence_search(g, uid, policy=policy, depth=args.depth, width=4,
                                                seed=args.seed, budget=budget, max_instances=args.limit+24,
                                                spanning=spans, min_depth=args.min_depth,
                                                max_extra=args.max_extra if aware else 2,
                                                objective='length', allow_completed_components=True,
                                                allow_uncoloured=not g.cdbg.colors, ml_model=net)
                        extra = {}
                        if aware:
                            kept = through_pairs(g, r.graph, uid, r.edits)
                            if not r.repeat.protected <= kept:
                                raise RuntimeError('protected crossing lost')
                            restored = r.graph
                            for edit in reversed(r.edits):
                                restored = revert(restored, edit)
                            if semantic_signature(restored) != parent:
                                raise RuntimeError('rollback failed')
                            first = r.edits[0] if r.edits else None
                            extra = dict(spans=sum(spans.values()), seen=sum(n > 0 for n in spans.values()),
                                         protected=len(r.repeat.protected), pairs=len(kept),
                                         plans=len(r.repeat.plans),
                                         shared_plans=sum(bool(p.shared) for p in r.repeat.plans),
                                         shared=int(bool(first and first.payload.get('share_to'))),
                                         outcome=r.abstention or 'edited')
                        yield from record('aware' if aware else 'local', policy, backend,
                                          r.graph, t, r, u, extra)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('graph', type=Path)
    parser.add_argument('checkpoint', type=Path)
    parser.add_argument('--profile', type=Path)
    parser.add_argument('--match', type=Path, help='Cap MCTS by per-site beam attempts in frozen JSONL.')
    parser.add_argument('--steps', type=int, default=3)
    parser.add_argument('--depth', type=int, default=6)
    parser.add_argument('--budget', type=int, default=48)
    parser.add_argument('--seed', type=int, default=42)
    parser.add_argument('--panel', choices=('local', 'global', 'both', 'repeat', 'launches', 'aware', 'paths', 'direct'),
                        default='both', help='Repeat runs only MCTS. Launches audits initial classifiers.')
    parser.add_argument('--reads', type=Path, nargs='+', help='Original FASTQ files for the aware panel.')
    parser.add_argument('--min-depth', type=int, default=3)
    parser.add_argument('--max-extra', type=int, default=12, help='Extra physical links in the aware panel.')
    parser.add_argument('--limit', type=int, default=500, help='Maximum size of the intact input component.')
    parser.add_argument('--focus', help='Run one preselected CFA site per shard.')
    parser.add_argument('--all-sites', action='store_true', help='Include all CFA degree-four sites.')
    parser.add_argument('--classifiers', choices=CLASSIFIERS, nargs='+', default=CLASSIFIERS)
    parser.add_argument('--skip-fixed', action='store_true', help='Skip fixed heuristics for sharded runs.')
    parser.add_argument('--skip-component', action='append', default=[],
                        help='Skip a component already completed in another shard.')
    args = parser.parse_args()
    emitted = False
    for row in predict(args):
        emitted = True
        print(json.dumps(row, allow_nan=False, separators=(',', ':')), flush=True)
    if not emitted:
        parser.error('no eligible focus in the selected cohort')


if __name__ == '__main__':
    main()
