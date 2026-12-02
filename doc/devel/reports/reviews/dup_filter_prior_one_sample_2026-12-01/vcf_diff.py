"""Compare two VCFs record by record: which fields moved, PARALOG_POST change size, FILTER changes."""
import sys
def recs(p):
    out = {}
    for line in open(p):
        if line.startswith('#'): continue
        f = line.rstrip('\n').split('\t')
        out[(f[0], f[1], f[3], f[4])] = f
    return out
def info(s):
    d = {}
    for kv in s.split(';'):
        k, _, v = kv.partition('=')
        d[k] = v
    return d
a, b = recs(sys.argv[1]), recs(sys.argv[2])
assert a.keys() == b.keys()
moved = 0; maxd = 0; filt = 0; other = 0; keys=set()
for k in a:
    if a[k] == b[k]: continue
    moved += 1
    fa, fb = a[k], b[k]
    if fa[6] != fb[6]: filt += 1; print('FILTER', k, fa[6], fb[6])
    ia, ib = info(fa[7]), info(fb[7])
    for key in set(ia) | set(ib):
        if ia.get(key) != ib.get(key):
            keys.add(key)
            if key == 'PARALOG_POST':
                maxd = max(maxd, abs(float(ia[key]) - float(ib[key])))
    if fa[:6] + fa[8:] != fb[:6] + fb[8:]: other += 1
print(f'{sys.argv[2]}: {len(a)} records, {moved} changed, INFO keys changed {sorted(keys)}, '
      f'max |dPARALOG_POST| {maxd:.6f}, FILTER changed {filt}, other columns changed {other}')
