"""Score frozen graph predictions against separate simulator FASTA records."""
import argparse
import csv
import json
from pathlib import Path
from itertools import product

from scripts.reference_replay import digest, reverse


def canonical(s):
    """Treat opposite strands of a DNA word as one observation."""
    return min(s, reverse(s))


def catalogue(paths):
    """Read only frozen predictions. Deduplicate identical retain controls."""
    observations = {}
    endpoints = {}
    for path in paths:
        with path.open() as f:
            for line in f:
                r = json.loads(line)
                name = (r['uid'], r['scope'], r['method'], r['backend'])
                signature = r['signature']
                contigs = r.pop('contigs')
                if signature not in endpoints:
                    endpoints[signature] = {
                        canonical(seq[i:i+51]) for seq in contigs for i in range(len(seq)-50)}
                if name in observations:
                    old = observations[name]
                    if (r['method'] != 'retain' or old['signature'] != signature
                            or old['crossings'] != r['crossings']):
                        raise ValueError(f"duplicate record {name}")
                else:
                    observations[name] = r
    if not observations:
        raise ValueError('no observations')
    parents = {r['uid']: r for r in observations.values() if r['method'] == 'retain'}
    queries = set()
    for r in observations.values():
        p = parents[r['uid']]
        if r['component'] != p['component'] or r['degree'] != p['degree']:
            raise ValueError('parent mismatch')
        if not p['crossings']:
            raise ValueError('empty starting crossing set')
        words = endpoints[r['signature']]
        before = endpoints[p['signature']]
        queries.update(words ^ before)
        queries.update(r['crossings'])
    for p in parents.values():
        centre, = {canonical(s[1:-1]) for s in p['crossings']}
        queries.update(canonical(x+centre+y) for x, y in product('ACGT', repeat=2))
    return list(observations.values()), parents, endpoints, queries


def match_references(paths, queries):
    """Stream FASTA records, keeping arbitrary line wraps and record boundaries separate."""
    import ahocorasick

    if not queries or not paths:
        raise ValueError('empty query or reference set')
    automaton = ahocorasick.Automaton()
    for key in queries:
        if set(key) - set('ACGT') or canonical(key) != key:
            raise ValueError('expected canonical unambiguous DNA')
        automaton.add_word(key, key)
        automaton.add_word(reverse(key), key)
    automaton.make_automaton()
    found = set()
    for path in paths:
        reader = None
        length = 0
        with path.open('rt', encoding='ascii') as f:
            for line in f:
                if line.startswith('>'):
                    if reader is not None and not length:
                        raise ValueError(f'empty record in {path.name}')
                    reader = automaton.iter('')
                    length = 0
                elif line.strip():
                    if reader is None:
                        raise ValueError(f'missing FASTA header in {path.name}')
                    fragment = line.strip().upper()
                    length += len(fragment)
                    reader.set(fragment, False)
                    found.update(key for _, key in reader)
        if not length:
            raise ValueError(f'empty reference {path.name}')
    return found


def references(folder, abundance):
    """Verify that the expected simulated genomes and the FASTA stems agree."""
    paths = sorted(folder.glob('*.fna'))
    if abundance:
        with abundance.open() as f:
            taxa = [r['taxid'].split('.')[0] for r in csv.DictReader(f) if int(r['N_sample']) > 0]
        if sorted(taxa) != [p.stem for p in paths]:
            raise ValueError("simulator FASTA set differs from abundance manifest")
    elif {p.stem for p in paths} != {'T1','T3','T4','T5','T7'}:
        raise ValueError('supply the simulation abundance manifest')
    return paths


def score(rows, parents, endpoints, found):
    """Report each site and trial. Drop sequences from the public output."""
    for r in rows:
        p = parents[r['uid']]
        options = set(p['crossings'])
        pred = set(r['crossings'])
        centre = canonical(next(iter(options))[1:-1])
        true = {canonical(x+centre+y) for x, y in product('ACGT', repeat=2)} & found
        before = endpoints[p['signature']]
        after = endpoints[r['signature']]
        added, lost = after - before, before - after
        out = {k: v for k, v in r.items() if k not in ('crossings', 'shape', 'ops')}
        out.update(changed=int(r['signature'] != p['signature']), possible=len(options),
                   gold=len(true), available=len(true & options),
                   tp=len(pred & true), fp=len(pred - true), fn=len(true - pred),
                   retained=len(pred & true & options), exact=int(pred == true),
                   added_true=len(added & found), added_absent=len(added - found),
                   lost_true=len(lost & found), lost_absent=len(lost - found),
                   branches=p['shape']['branch_excess'] - r['shape']['branch_excess'],
                   isolates=r['shape']['isolated'] - p['shape']['isolated'],
                   operations=' '.join(r['ops']) if r['ops'] is not None else None)
        yield out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('predictions', nargs='+', type=Path)
    parser.add_argument('--abundance', type=Path)
    args = parser.parse_args()
    paths = references(args.folder, args.abundance)
    rows, parents, endpoints, queries = catalogue(args.predictions)
    hits = match_references(paths, queries)
    results = list(score(rows, parents, endpoints, hits))
    with args.output.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(dict.fromkeys(k for row in results for k in row)),
                                delimiter='\t')
        writer.writeheader()
        writer.writerows(results)
    files = paths + args.predictions + ([args.abundance] if args.abundance else [])
    args.output.with_suffix('.hashes.json').write_text(
        json.dumps({p.name: digest(p) for p in files}, indent=2)+'\n')


if __name__ == '__main__':
    main()
