"""compare_tables.py <prefix A> <prefix B>: how far two runs of segment detection on the same samples agree.
Bases called duplicated (and inbred) in both, over those in A and those in B; samples whose trust differs; largest differences."""
import sys
from collections import defaultdict
def rows(path):
    with open(path) as lines:
        head = next(lines).rstrip('\n').split('\t')
        for line in lines: yield dict(zip(head, line.rstrip('\n').split('\t')))
def segments(prefix, kind):
    found = defaultdict(list)
    for r in rows(f'{prefix}.{kind}.tsv'): found[r['sample'], r['contig']].append((int(r['first']), int(r['last']) + 1))
    return found
def length(s): return sum(b - a for a, b in s)
def common(x, y):
    i = j = total = 0
    while i < len(x) and j < len(y):
        total += max(0, min(x[i][1], y[j][1]) - max(x[i][0], y[j][0]))
        if x[i][1] < y[j][1]: i += 1
        else: j += 1
    return total
a, b = sys.argv[1:3]; out = []
for kind in ('duplicated', 'inbred'):
    x, y = segments(a, kind), segments(b, kind)
    la, lb = sum(map(length, x.values())), sum(map(length, y.values()))
    both = sum(common(x[k], y[k]) for k in x.keys() & y.keys())
    out.append(f'{kind}: A {la/1e6:.2f} Mb in {sum(map(len, x.values()))}, B {lb/1e6:.2f} in {sum(map(len, y.values()))}, both {100*both/max(la,1):.1f}% of A {100*both/max(lb,1):.1f}% of B')
x, y = ({r['sample']: r for r in rows(f'{p}.samples.tsv')} for p in (a, b))
trust = [s for s in x if x[s]['trusted'] != y[s]['trusted']]
worst = max(x, key=lambda s: abs(float(x[s]['inbreeding']) - float(y[s]['inbreeding'])))
out.append(f"trusted {sum(r['trusted'] == 'true' for r in x.values())} and {sum(r['trusted'] == 'true' for r in y.values())}, differ {trust[:5]}; F differs most in {worst} {x[worst]['inbreeding']} {y[worst]['inbreeding']}")
print(' | '.join(out))
