"""summary_hg002.py ARM ...: one table per HG002 measure, one column per arm, at 5x/10x/30x/50x.

Reads tmp/common/<arm>/ (common_scoring.sh's outputs; 'main' is pre-fix-A main, copied there by
that script). Measures:

  tract     the suite's tract scorer: tracts right over the tract alone / over the tract +-10
  atom      atomised score: tracts with the length / tract / flank / every change within 10 right
  het       atomised 'all right' over the tracts whose truth haplotypes differ (heterozygous)
  hom       the same over the tracts whose truth haplotypes are the same
  hap       haplotypes over tract +-15: cases right or split, haplotypes invented, missed
  flankfp   tracts whose flank (10 bases a side) the call gets wrong where the truth has no flank
            change: the false flank variants, as tracts
"""

import sys
from collections import Counter, defaultdict

N = "/Users/jose/devel/pop_var_caller-cq-flank-handling/tmp/common"
CASES = "/Users/jose/devel/pop_var_caller-cq-fix-d-pairhmm/tmp/fix_d/hg002_tr/win.cases.tsv"
DEPTHS = ["5x", "10x", "30x", "50x"]
CLASSES = ["homopolymer", "period2plus"]


def rows(path):
    with open(path) as fh:
        head = next(fh).rstrip("\n").split("\t")
        for line in fh:
            yield dict(zip(head, line.rstrip("\n").split("\t")))


def file(arm, kind, d):
    # main's files sit in every arm's folder under the name 'main'; an arm's own under 'A'.
    folder = "base" if arm == "main" else arm
    name = "main" if arm == "main" else "A"
    return f"{N}/{folder}/{kind}_{name}_{d}"


arms = sys.argv[1:]
counted = {(r["contig"], r["start"], r["end"]): r["period_class"]
           for r in rows(f"{N}/base/a_main_30x.verdicts.tsv")}
kind = {r["case"]: r["shape"] for r in rows(CASES)}


def atom(arm, d):
    t = defaultdict(Counter)
    for r in rows(file(arm, "c", d) + ".tracts.tsv"):
        cls = counted.get((r["contig"], r["start"], r["end"]))
        if cls not in CLASSES:
            continue
        haps = r["truth_haps"].split("/")
        zyg = "het" if len(haps) == 2 and haps[0] != haps[1] else "hom"
        for k in (cls, "all"):
            t[k]["n"] += 1
            for f in ("length_right", "tract_right", "flank_right", "all_right"):
                t[k][f] += int(r[f])
            t[zyg]["n"] += 1 if k == "all" else 0
            t[zyg]["all_right"] += int(r["all_right"]) if k == "all" else 0
            # flank wrong where the truth's flank is the reference's: a false flank change
            if k == "all" and r["flank_right"] == "0":
                t["flank_wrong"]["n"] += 1
    return t


def header(title):
    print(f"\n## {title}")
    print("depth\tclass\t" + "\t".join(arms))


A = {(a, d): atom(a, d) for a in arms for d in DEPTHS}

header("tract scorer: right over the tract alone / over the tract +-10")
for d in DEPTHS:
    for cls in CLASSES:
        cells = []
        for a in arms:
            r = next(x for x in rows(file(a, "a", d) + ".genotype.tsv") if x["period_class"] == cls)
            cells.append(f"{r['genotype_right']} / {r['right_in_neighbourhood']}")
        print(f"{d}\t{cls}\t" + "\t".join(cells))

COV = "/Users/jose/devel/pop_var_caller-cq-flank-handling/tmp/hg002cov"


def cov_verdicts(a, d):
    return {(r["contig"], r["start"]): r["verdict"] for r in rows(f"{COV}/{a}/{d}/verdicts.tsv")}


header("corrected tract scorer (--tract-readout covering): right, homopolymer / longer; "
       "then tracts right in main and wrong here / wrong in main and right here")
for d in DEPTHS:
    m = cov_verdicts("main", d)
    cells = []
    for a in arms:
        g = {r["period_class"]: r["genotype_right"] for r in rows(f"{COV}/{a}/{d}/genotype.tsv")}
        v = cov_verdicts(a, d)
        lost = sum(m[k] == "right" and v.get(k) != "right" for k in m)
        won = sum(m[k] != "right" and v.get(k) == "right" for k in m)
        cells.append(f"{g['homopolymer']} / {g['period2plus']}; -{lost} +{won}")
    print(f"{d}\tall\t" + "\t".join(cells))

header("atomised: length / tract / flank / all right (homopolymer of 3,944; longer of 3,397)")
for d in DEPTHS:
    for cls in CLASSES:
        print(f"{d}\t{cls}\t" + "\t".join(
            "{length_right} / {tract_right} / {flank_right} / {all_right}".format(**A[(a, d)][cls]) for a in arms))

header("atomised all right, by the truth's zygosity: heterozygous / homozygous tracts")
for d in DEPTHS:
    print(f"{d}\tall\t" + "\t".join(
        f"{A[(a, d)]['het']['all_right']} / {A[(a, d)]['hom']['all_right']}" for a in arms))
print("(of " + ", ".join(f"{A[(arms[0], '30x')][z]['n']} {z}" for z in ('het', 'hom')) + ")")

header("tracts whose 10 flank bases a side are called wrong")
for d in DEPTHS:
    print(f"{d}\tall\t" + "\t".join(str(A[(a, d)]["flank_wrong"]["n"]) for a in arms))

header("haplotypes over tract +-15: right or split, invented, missed (of 15,169)")
for d in DEPTHS:
    cells = []
    for a in arms:
        t = Counter()
        for r in rows(file(a, "b", d) + ".score.tsv"):
            t["rs"] += r["verdict"] in ("right", "split")
            t["inv"] += int(r["invented"])
            t["mis"] += int(r["missed"])
        cells.append(f"{t['rs']}, {t['inv']}, {t['mis']}")
    print(f"{d}\tall\t" + "\t".join(cells))
