"""Aggregate reference_score TSVs and validate matched runs without sequence data."""
from collections import defaultdict
import argparse
import csv
from pathlib import Path


def read(path):
    """Load a single community's frozen results."""
    with path.open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def ratio(a, b):
    return round(a / b, 6) if b else None


def f1(r):
    return ratio(2*int(r['tp']), 2*int(r['tp']) + int(r['fp']) + int(r['fn']))


def summary(rows, group, seed):
    """Count crossings per focus and sequence deltas once per distinct search."""
    groups = defaultdict(dict)
    for r in rows:
        key = r['scope'], r['method'], r['backend']
        site = r['cohort'], r['uid']
        if site in groups[key] or int(r['tp']) + int(r['fn']) != int(r['gold']):
            raise ValueError(f'bad key or count {key} {site}')
        groups[key][site] = r
    base = groups['control','retain','fixed']
    if not base:
        raise ValueError('missing unedited controls')
    for (scope, method, backend), data in sorted(groups.items()):
        if data.keys() != base.keys():
            raise ValueError(f'incomplete panel {scope} {method} {backend}')
        trials = {}
        for site, r in data.items():
            if any(r[k] != base[site][k] for k in ('gold','available','possible','degree','component')):
                raise ValueError(f'denominator drift {site}')
            key = site if scope in ('local', 'routing') else (r['cohort'], r['component'])
            if key in trials and trials[key]['signature'] != r['signature']:
                raise ValueError('inconsistent component-level result')
            trials[key] = r
        cross = {k: sum(int(r[k]) for r in data.values()) for k in
                 ('tp','fp','fn','gold','available','retained')}
        tp, fp, fn = (cross[k] for k in ('tp','fp','fn'))
        out = dict(group=group, seed=seed, scope=scope, method=method, backend=backend,
                   sites=len(data), trials=len(trials), **cross,
                   precision=ratio(tp, tp+fp), recall=ratio(tp, tp+fn), f1=ratio(2*tp, 2*tp+fp+fn),
                   preserved=ratio(cross['retained'], cross['available']),
                   exact=sum(int(r['exact']) for r in data.values() if int(r['gold'])),
                   supported=sum(int(r['gold']) > 0 for r in data.values()))
        for k in ('changed','branches','isolates','added_true','added_absent','lost_true','lost_absent',
                  'attempts','inference','reordered'):
            out[k] = (sum(int(r[k]) for r in trials.values())
                      if all(r[k] != '' for r in trials.values()) else None)
        out['infer_sites'] = sum(int(r['inference']) > 0 for r in data.values()) if scope == 'local' else None
        out['order_sites'] = sum(int(r['reordered']) > 0 for r in data.values()) if scope == 'local' else None
        out['pyg_changed'] = out['wins'] = out['losses'] = None
        if backend in ('pyg','gcn_pyg'):
            ref = groups[scope,method,'plain' if backend == 'pyg' else 'coverage']
            out['pyg_changed'] = sum(r['signature'] != ref[s]['signature'] for s,r in data.items())
            pairs = [(f1(r),f1(ref[s])) for s,r in data.items() if int(r['gold'])]
            out['wins'] = sum(x > y for x,y in pairs)
            out['losses'] = sum(x < y for x,y in pairs)
        yield out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder', type=Path)
    parser.add_argument('cohorts', nargs='+')
    parser.add_argument('--seed', type=int, default=42)
    parser.add_argument('--matched', action='store_true', help='Check a seed-42 budget-matched repeat.')
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    if args.matched and args.seed != 42:
        parser.error('the matched panel uses seed 42')
    suffix = '_matched' if args.matched else ('' if args.seed == 42 else '_s'+str(args.seed))
    rows = []
    for cohort in args.cohorts:
        raw = read(args.folder / f'{cohort}{suffix}.tsv')
        if suffix:
            primary = read(args.folder / f'{cohort}.tsv')
            def control(x):
                return {r['uid']:r['signature'] for r in x if r['method']=='retain'}
            if control(primary) != control(raw):
                raise ValueError(f'changed parents in {cohort}')
            if args.matched:
                limits = {(r['uid'], r['backend']): int(r['attempts']) for r in primary
                          if r['scope'] == 'local' and r['method'] == 'beam'}
                for r in raw:
                    if r['method'] == 'mcts' and int(r['attempts']) > limits[r['uid'], r['backend']]:
                        raise ValueError('MCTS exceeded the beam budget')
        rows.extend(dict(r,cohort=cohort) for r in raw)
    groups = {c: [r for r in rows if r['cohort']==c] for c in args.cohorts}
    archive = [r for r in rows if r['cohort'] != 'phage']
    if archive:
        groups['archive'] = archive
        groups['archive6'] = [r for r in archive if int(r['degree']) >= 6]
    with args.out.open('w', newline='') as f:
        writer = None
        for group, part in groups.items():
            if not part:
                continue
            stats = list(summary(part,group,args.seed))
            if len(stats) != (3 if suffix else 35):
                raise ValueError(f'incomplete method list in {group}')
            if writer is None:
                writer = csv.DictWriter(f, fieldnames=list(stats[0]), delimiter='\t')
                writer.writeheader()
            writer.writerows(stats)


if __name__ == '__main__':
    main()
