"""windows_written.py WINDOWS.tsv MAIN.vcf.gz name=calls.vcf.gz ...: of the tomato windows where the
hidden-duplication filter once dropped a flank change (the final report's 11), how many each call
set writes with the flank change `main` writes, as a PASS record with at least one carrier.

`main`'s flank changes are its non-STR records in each window, reduced to the single bases where
REF and ALT differ (one per allele). A call set writes such a base when one of its PASS records
overlapping the window has an ALT allele holding that base there, reading the allele from its left
end and from its right end (an STR record whose repeat changes length keeps both flanks in place
from their own end). The window counts as written when every one of main's changed bases in it is.
"""
import gzip
import sys


def records(path):
    for line in gzip.open(path, "rt"):
        if line[0] == "#":
            continue
        f = line.rstrip("\n").split("\t")
        yield f


def carriers(f):
    n = 0
    for g in f[9:]:
        gt = g.split(":")[0].replace("|", "/").split("/")
        n += any(a not in "0." for a in gt)
    return n


def changed_bases(f):
    pos, ref = int(f[1]), f[3]
    out = set()
    for alt in f[4].split(","):
        if len(alt) == len(ref):
            for i, (r, a) in enumerate(zip(ref, alt)):
                if r != a:
                    out.add((pos + i, a))
    return out


def holds(f, site):
    p, base = site
    pos, ref = int(f[1]), f[3]
    end = pos + len(ref) - 1
    if not (pos <= p <= end):
        return False
    left = p - pos
    right = end - p
    for alt in f[4].split(","):
        if len(alt) == len(ref):
            if alt[left] == base:
                return True
            continue
        # A length change: a flank base sits within six bases of its own end of the record.
        if left < 6 and left < len(alt) and alt[left] == base:
            return True
        if right < 6 and right < len(alt) and alt[len(alt) - 1 - right] == base:
            return True
    return False


wins = [l.split("\t")[:3] for l in open(sys.argv[1])]
wins = [(c, int(s), int(e)) for c, s, e in wins]
main = list(records(sys.argv[2]))
want = {}
for w in wins:
    sites = set()
    for f in main:
        if f[0] != w[0] or "RU=" in f[7] or f[6] != "PASS" or not carriers(f):
            continue
        p = int(f[1])
        if p <= w[2] and p + len(f[3]) - 1 >= w[1]:
            sites |= {s for s in changed_bases(f) if w[1] <= s[0] <= w[2]}
    want[w] = sites
print("window\tmain's changed bases\t" + "\t".join(a.split("=")[0] for a in sys.argv[3:]))
got = {}
for arg in sys.argv[3:]:
    name, path = arg.split("=")
    recs = [f for f in records(path) if f[6] == "PASS" and carriers(f)]
    got[name] = {}
    for w in wins:
        overl = [f for f in recs if f[0] == w[0] and int(f[1]) <= w[2] and int(f[1]) + len(f[3]) - 1 >= w[1]]
        got[name][w] = bool(want[w]) and all(any(holds(f, s) for f in overl) for s in want[w])
for w in wins:
    print(f"{w[0]}:{w[1]}-{w[2]}\t{len(want[w])}\t" + "\t".join("yes" if got[n][w] else "no" for n in got))
print("written\t\t" + "\t".join(str(sum(got[n].values())) for n in got))
