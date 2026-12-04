"""Classify indel false calls by the net length of each haplotype, call vs truth, in a window.

usage: uv run haplen.py <depth_dir> <caller> [rows_out]
"""
import gzip, sys, collections, bisect

D, CALLER = sys.argv[1], sys.argv[2]
TRUTH = "/Users/jose/devel/pop_var_caller/tmp/dv_gap/data/truth/hg002_tr/truth.vcf.gz"
base = f"{D}/{CALLER}/score_HG002/" if not CALLER.startswith("/") else CALLER.rstrip("/") + "/"


def recs(path):
    with gzip.open(path, "rt") as fh:
        for l in fh:
            if l[0] != "#":
                yield l.rstrip("\n").split("\t")


def is_indel(f):
    return len(f[3]) != 1 or any(len(a) != 1 for a in f[4].split(","))


def index(path):
    by = collections.defaultdict(list)
    for f in recs(path):
        by[f[0]].append((int(f[1]), int(f[1]) + len(f[3]) - 1, f))
    for c in by:
        by[c].sort(key=lambda x: x[0])
    return by


def near(by, c, s, e, pad):
    L = by.get(c, [])
    i = bisect.bisect_left(L, (s - pad - 3000,))
    out = []
    for x in L[i:]:
        if x[0] > e + pad:
            break
        if x[1] >= s - pad:
            out.append(x[2])
    return out


def hap_net(records):
    h = [0, 0]
    phased_any = False
    for f in records:
        gt = f[9].split(":")[0]
        sep = "|" if "|" in gt else "/"
        al = gt.split(sep)
        if len(al) == 1:
            al = al * 2
        alts = f[4].split(",")
        for i, a in enumerate(al[:2]):
            if a in (".", "0"):
                continue
            h[i] += len(alts[int(a) - 1]) - len(f[3])
    return tuple(sorted(h))


def info(f):
    return dict((x.partition("=")[0], x.partition("=")[2]) for x in f[7].split(";"))


truth = index(TRUTH)
calls = index(base + "calls.prepared.vcf.gz")
cls = collections.Counter()
rows = []
for f in recs(base + "vcfeval_genotype/fp.vcf.gz"):
    if not is_indel(f):
        continue
    c, s = f[0], int(f[1])
    e = s + len(f[3]) - 1
    inf = info(f)
    path = "STR" if "STR" in inf else "generic"
    # grow the window to cover all overlapping call + truth records
    lo, hi = s, e
    for _ in range(3):
        cs = near(calls, c, lo, hi, 2)
        ts = near(truth, c, lo, hi, 2)
        for x in cs + ts:
            lo = min(lo, int(x[1])); hi = max(hi, int(x[1]) + len(x[3]) - 1)
    t = hap_net(ts)
    k = hap_net(cs)
    if t == k:
        kind = "same net lengths (sequence or split differs)"
    elif t[0] != t[1] and k[0] == k[1] and k[0] in t:
        kind = "het-alt" if 0 not in t else "het"
        kind = f"truth {kind}, call hom on one allele"
    elif t[0] == t[1] and k[0] != k[1] and t[0] in k:
        other = k[0] if k[1] == t[0] else k[1]
        if t[0] == 0:
            kind = "truth ref, call het"
        elif other == 0:
            kind = "truth hom-alt, call het with ref"
        else:
            kind = "truth hom-alt, call adds a second ALT"
    elif t[0] != t[1] and k[0] != k[1] and (t[0] in k or t[1] in k):
        kind = "het, one allele right, other wrong length"
    elif 0 in t and 0 in k:
        kind = "het, ALT wrong length"
    elif t == (0, 0):
        kind = "truth ref (no truth variant), call variant"
    else:
        kind = "other"
    cls[(kind, path)] += 1
    rows.append((c, s, path, kind, t, k, f[3][:30], f[4][:60], f[9][:60]))

tot = collections.Counter()
for (k, p), n in sorted(cls.items(), key=lambda x: -x[1]):
    tot[k] += n
for k, n in tot.most_common():
    by = {p: cls[(k, p)] for p in ("STR", "generic")}
    print(f"{n:5d}  {k:50s} STR {by['STR']:4d}  generic {by['generic']:4d}")
print("total", sum(tot.values()))
if len(sys.argv) > 3:
    with open(sys.argv[3], "w") as o:
        for r in rows:
            o.write("\t".join(map(str, r)) + "\n")
