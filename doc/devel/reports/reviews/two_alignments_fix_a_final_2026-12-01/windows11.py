"""Records overlapping each of the 11 tomato windows the hidden-paralog filter dropped, per build.
usage: windows11.py <windows.tsv> name=calls.vcf.gz ..."""
import gzip, sys
wins = [l.split('\t')[:3] for l in open(sys.argv[1])]
wins = [(c, int(s), int(e)) for c, s, e in wins]
for arg in sys.argv[2:]:
    name, path = arg.split('=')
    print(f'### {name}')
    hits = {w: [] for w in wins}
    for line in gzip.open(path, 'rt'):
        if line[0] == '#': continue
        f = line.rstrip('\n').split('\t')
        c, p = f[0], int(f[1]); end = p + len(f[3]) - 1
        for w in wins:
            if w[0] == c and p <= w[2] + 1 and end >= w[1] - 1:
                carriers = sum(1 for g in f[9:] if any(a not in '0./' for a in g.split(':')[0].replace('|','/').split('/')))
                info = dict(kv.split('=', 1) for kv in f[7].split(';') if '=' in kv)
                hits[w].append(f"{p} {f[3][:24]}>{f[4][:40]} {f[6]} QUAL={f[5]} carriers={carriers} LR={info.get('PARALOG_LR','.')} {'STR' if 'RU' in info else ''}")
    for w in wins:
        print(f'{w[0]}:{w[1]}-{w[2]}')
        for h in hits[w]: print('   ', h)
        if not hits[w]: print('    (no record)')
