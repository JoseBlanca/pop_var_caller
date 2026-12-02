"""summary.py <forms-dir> <form...>: one table of every scorer, form by depth."""
import csv
import gzip
import os
import sys

root = sys.argv[1]
forms = sys.argv[2:]
depths = ["5x", "10x", "30x", "50x"]


def tract(d):
    out = {}
    for row in csv.DictReader(open(os.path.join(d, "genotype.tsv")), delimiter="\t"):
        out[row["period_class"]] = row
    h, p = out["homopolymer"], out["period2plus"]
    return (f"{h['genotype_right']} / {p['genotype_right']}",
            f"{h['right_in_neighbourhood']} / {p['right_in_neighbourhood']}")


def atom(d):
    out = {}
    for row in csv.DictReader(open(os.path.join(d, "atom.summary.tsv")), delimiter="\t"):
        out[row["class"]] = row
    return f"{out['homopolymer']['all_right']} / {out['period2plus']['all_right']}"


def haplo(d):
    right = total = inv = miss = 0
    for row in csv.DictReader(open(os.path.join(d, "haplo.score.tsv")), delimiter="\t"):
        if row["mode"] != "direct":
            continue
        a, b = row["haplotypes_right"].split("/")
        right += int(a)
        total += int(b)
        inv += int(row["invented"])
        miss += int(row["missed"])
    return f"{right} / {inv} / {miss}"


def kind(ref, alts):
    return "snp" if len(ref) == 1 and all(len(a) == 1 for a in alts) else "indel"


def count(path):
    c = {"snp": 0, "indel": 0}
    for line in gzip.open(path, "rt"):
        if line[0] == "#":
            continue
        f = line.split("\t")
        c[kind(f[3], f[4].split(","))] += 1
    return c


def vcfeval(d, squash):
    e = os.path.join(d, f"vcfeval_{squash}")
    fp, fn = count(os.path.join(e, "fp.vcf.gz")), count(os.path.join(e, "fn.vcf.gz"))
    return f"{fp['snp']} / {fn['snp']}", f"{fp['indel']} / {fn['indel']}", fn['snp'] + fn['indel']


def exact(d, k):
    for line in open(os.path.join(d, "exact.tsv")):
        f = dict(x.split("=") for x in line.split("\t")[1:])
        if line.startswith(k):
            return f"{f['found']} / {f['same_dose']} / {f['calls_unmatched'].strip()}"


def records(d):
    n = 0
    for line in gzip.open(os.path.join(d, "calls.vcf.gz"), "rt"):
        if line[0] != "#":
            n += 1
    return n, os.path.getsize(os.path.join(d, "calls.vcf.gz"))


rows = [
    ("tract scorer: tracts right, homopolymer / longer", lambda d: tract(d)[0]),
    ("tract scorer: right over tract ±10, homopolymer / longer", lambda d: tract(d)[1]),
    ("atomised: all changes within 10 bases right, homopolymer / longer", atom),
    ("haplotypes over tract ±15: right / invented / missed", haplo),
    ("vcfeval genotype match, SNP false / missed", lambda d: vcfeval(d, "no")[0]),
    ("vcfeval genotype match, indel false / missed", lambda d: vcfeval(d, "no")[1]),
    ("vcfeval allele match, SNP false / missed", lambda d: vcfeval(d, "yes")[0]),
    ("vcfeval allele match, indel false / missed", lambda d: vcfeval(d, "yes")[1]),
    ("one at a time (normalised keys): SNPs found / same dosage / calls unmatched", lambda d: exact(d, "snp")),
    ("one at a time (normalised keys): indels found / same dosage / calls unmatched", lambda d: exact(d, "indel")),
    ("records / bytes (bgzip)", lambda d: "%d / %d" % records(d)),
]
print("| measure | depth | " + " | ".join(forms) + " |")
print("|---|---|" + "---|" * len(forms))
for label, fn in rows:
    for depth in depths:
        cells = []
        for form in forms:
            try:
                cells.append(fn(os.path.join(root, form, depth)))
            except Exception as error:  # noqa: BLE001
                cells.append(f"err {error}")
        print(f"| {label} | {depth} | " + " | ".join(cells) + " |")
