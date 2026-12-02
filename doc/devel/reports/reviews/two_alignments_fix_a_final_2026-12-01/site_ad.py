import gzip, sys
pos = {(a.split(':')[0], int(a.split(':')[1])) for a in sys.argv[1].split(',')}
for arg in sys.argv[2:]:
    name, path = arg.split('=')
    for line in gzip.open(path, 'rt'):
        if line.startswith('#CHROM'): names = line.split('\t')[9:]
        if line[0] == '#': continue
        f = line.rstrip('\n').split('\t')
        if (f[0], int(f[1])) in pos:
            fmt = f[8].split(':'); iad = fmt.index('AD'); idp = fmt.index('DP') if 'DP' in fmt else None
            cells = []
            for g in f[9:]:
                p = g.split(':')
                if p[iad] not in ('.', '0,0', '0', '0,0,0'):
                    cells.append(f"{p[0]}:{p[iad]}" + (f"/{p[idp]}" if idp is not None else ''))
            print(name, f[1], f[3][:10], f[4][:20], ' '.join(cells[:40]))
