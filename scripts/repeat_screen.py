"""Compare local crossing plans at fixed evidence. No edit trajectories or graph scores."""

import argparse
import csv
from itertools import product
import json
from pathlib import Path

from bubbleblower.junction import _arms
from bubbleblower.repeat_routes import crossing_words, repeat_plans
from scripts.reference_replay import inputs, read_counts
from scripts.reference_score import canonical, match_references, references


def screen(args):
    cohort = list(inputs(args))
    sites = {}
    for component, g, rows in cohort:
        for uid, degree in rows:
            focus = g.unitig_id_for_member(uid)
            sides = _arms(g, focus)
            words = crossing_words(g, focus)
            if len(words) != len(sides[0]) * len(sides[1]):
                raise ValueError(f'not uniquely scorable at {uid}')
            sites[uid] = (component, degree, sides, words)
    counts = read_counts({w for _, _, _, words in sites.values() for w in words}, args.reads)
    for uid, (component, degree, sides, words) in sites.items():
        by_pair = {pair: word for word, pair in words.items()}
        grid = [by_pair[frozenset(ab)] for ab in product(*(sorted(s.values()) for s in sides))]
        spans = {pair: counts[word] for word, pair in words.items()}
        plans = {}
        for cap in (0, 12):
            decision = repeat_plans(sides, spans, max_extra=cap)
            plan = decision.plans[0] if decision.plans else None
            plans[cap] = dict(mask=''.join('1' if not plan or words[w] in plan.kept else '0'
                                           for w in grid),
                              copies=plan.copies if plan else 0,
                              reason=decision.reason)
        yield dict(uid=uid, component=component, degree=degree, left=len(sides[0]),
                   words=grid, counts=[counts[w] for w in grid], plans=plans)


def evaluate(args):
    with args.predictions.open() as f:
        rows = [json.loads(line) for line in f]
    queries = {}
    for r in rows:
        centre, = {canonical(w[1:-1]) for w in r['words']}
        queries[r['uid']] = {canonical(x+centre+y) for x, y in product('ACGT', repeat=2)}
    hits = match_references(references(args.folder, args.abundance), set().union(*queries.values()))
    for r in rows:
        gold = queries[r['uid']] & hits
        grid = r.pop('words')
        truth = ''.join('1' if w in gold else '0' for w in grid)
        plans = r.pop('plans')
        r['counts'] = ','.join(map(str, r['counts']))
        plans['retain'] = dict(mask='1'*len(grid), copies=0, reason='control')
        for cap, plan in plans.items():
            kept = {w for w, flag in zip(grid, plan['mask']) if flag == '1'}
            yield dict(**r, cap=cap, **plan, truth=truth, gold=len(gold),
                       tp=len(kept & gold), fp=len(kept-gold), fn=len(gold-kept))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest='mode', required=True)
    plan = modes.add_parser('plan')
    plan.add_argument('graph', type=Path)
    plan.add_argument('--profile', type=Path)
    plan.add_argument('--reads', type=Path, nargs='+', required=True)
    plan.add_argument('--limit', type=int, default=500)
    plan.add_argument('--all-sites', action='store_true', help='Include all CFA degree-four sites.')
    score = modes.add_parser('score')
    score.add_argument('folder', type=Path)
    score.add_argument('predictions', type=Path)
    score.add_argument('output', type=Path)
    score.add_argument('--abundance', type=Path)
    args = parser.parse_args()
    if args.mode == 'plan':
        if len(set(p.resolve() for p in args.reads)) != len(args.reads):
            parser.error('duplicate FASTQ input')
        for r in screen(args):
            print(json.dumps(r))
    else:
        results = list(evaluate(args))
        with args.output.open('w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=list(results[0]), delimiter='\t')
            writer.writeheader()
            writer.writerows(results)


if __name__ == '__main__':
    main()
