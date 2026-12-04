"""Classify pvc's indel false calls (vcfeval genotype mode) at one depth.

usage: uv run classify.py <calls_dir_of_depth> [pvc_dir_name]
"""
import gzip, sys, collections, bisect

D = sys.argv[1]
PVC = sys.argv[2] if len(sys.argv) > 2 else "pvc_defaults"
TRUTH = "/Users/jose/devel/pop_var_caller/tmp/dv_gap/data/truth/hg002_tr/truth.vcf.gz"


def recs(path):
    with gzip.open(path, "rt") as fh:
        for l in fh:
            if l[0] == "#":
                continue
            f = l.rstrip("\n").split("\t")
            yield f


def is_indel(f):
    return len(f[3]) != 1 or any(len(a) != 1 for a in f[4].split(","))


def key(f):
    return (f[0], int(f[1]), f[3], f[4])


def info(f):
    d = {}
    for x in f[7].split(";"):
        k, _, v = x.partition("=")
        d[k] = v
    return d


def fmt(f):
    return dict(zip(f[8].split(":"), f[9].split(":")))


def index(path, pred=lambda f: True):
    by = collections.defaultdict(list)
    for f in recs(path):
        if pred(f):
            by[f[0]].append((int(f[1]), int(f[1]) + len(f[3]) - 1, f))
    for c in by:
        by[c].sort(key=lambda x: x[0])
    return by


def near(by, c, s, e, pad):
    L = by.get(c, [])
    i = bisect.bisect_left(L, (s - pad - 2000,))
    out = []
    for x in L[i:]:
        if x[0] > e + pad:
            break
        if x[1] >= s - pad:
            out.append(x[2])
    return out


base = f"{D}/{PVC}/score_HG002/" if "/" not in PVC else PVC + "/"
fp = [f for f in recs(base + "vcfeval_genotype/fp.vcf.gz") if is_indel(f)]
allele_tp = {key(f) for f in recs(base + "vcfeval_allele/tp.vcf.gz")}
truth = index(TRUTH)
dvb = f"{D}/deepvariant/score_HG002/vcfeval_genotype/"
dv_fp = index(dvb + "fp.vcf.gz")
dv_tp = index(dvb + "tp.vcf.gz")
pvc_all = index(base + "calls.prepared.vcf.gz")
fnb = index(base + "vcfeval_genotype/fn.vcf.gz")

cls = collections.Counter()
rows = []
for f in fp:
    c, s = f[0], int(f[1])
    e = s + len(f[3]) - 1
    inf, fm = info(f), fmt(f)
    gt = fm.get("GT", "?").replace("|", "/")
    strp = "STR" in inf
    tr = near(truth, c, s, e, 5)
    trfn = near(fnb, c, s, e, 5)
    dvok = bool(near(dv_tp, c, s, e, 5)) and not near(dv_fp, c, s, e, 5)
    alle = key(f) in allele_tp
    neighbours = [x for x in near(pvc_all, c, s, e, 5) if key(x) != key(f)]
    if alle:
        kind = "right allele, wrong zygosity"
    elif not tr:
        kind = "no truth variant within 5 bases"
    else:
        # compare length change
        alts = f[4].split(",")
        dl = sorted(len(a) - len(f[3]) for a in alts)
        tdl = sorted({len(a) - len(t[3]) for t in tr for a in t[4].split(",")})
        if neighbours:
            kind = "truth nearby; pvc has other records within 5 bases"
        elif any(d in tdl for d in dl):
            kind = "truth nearby; one ALT length matches truth"
        else:
            kind = "truth nearby; ALT length differs"
    cls[(kind, "STR" if strp else "generic", "DV right" if dvok else "DV not right")] += 1
    rows.append((c, s, f[3], f[4], gt, inf.get("PERIOD", "."), inf.get("RU", "."), "STR" if strp else "gen", kind, dvok, f[5], fm.get("GQ"), fm.get("AD"),
                 ";".join(f"{t[1]}:{t[3]}>{t[4]}:{t[9].split(':')[0]}" for t in tr)))

tot = collections.Counter()
for (k, p, d), n in sorted(cls.items(), key=lambda x: -x[1]):
    print(f"{n:5d}  {k:55s} {p:8s} {d}")
    tot[k] += n
print()
for k, n in tot.most_common():
    print(f"{n:5d}  {k}")
print("total", len(fp))
with open(sys.argv[3] if len(sys.argv) > 3 else "/dev/null", "w") as out:
    for r in rows:
        out.write("\t".join(map(str, r)) + "\n")
