# sitecmp_inside.py <regions.bed> <sites.tsv>...: better/worse counts of sitecmp.py's sites, split by
# whether the site lies wholly inside one benchmark region (where the truth is complete) or crosses an edge.
import bisect, collections, sys
regs = collections.defaultdict(list)
for line in open(sys.argv[1]):
    c, s, e = line.split()[:3]
    regs[c].append((int(s), int(e)))
for c in regs:
    regs[c].sort()
for path in sys.argv[2:]:
    n = collections.Counter()
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        c, s, e, verdict = f[0], int(f[1]) - 1, int(f[2]), f[3]
        rs = regs[c]
        i = bisect.bisect_right(rs, (s, 10**12)) - 1
        inside = any(r[0] <= s and e <= r[1] for r in rs[max(0, i - 1):i + 2])
        n[("inside" if inside else "edge", verdict)] += 1
    print(path.split("/")[-1], " ".join(f"{k[0]}:{k[1]}={v}" for k, v in sorted(n.items())))
