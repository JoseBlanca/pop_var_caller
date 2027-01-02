# /// script
# dependencies = []
# ///
"""Summarise compare_arms.py output: per block class (summed over the listed samples), the het calls
in each run and the moves between zygosities.

usage: uv run summarise_arms.py COMPARE.tsv [KIND ...]   (KIND: SNP, STR, other; default all)
"""
import csv
import sys
from collections import Counter


def main(path, kinds):
    rows = list(csv.DictReader(open(path), delimiter="\t"))
    print("class\thet_A\thet_B\thom_A\thom_B\thom->het\tref->het\thet->hom\thet->ref\tnc->het\thet->nc")
    for cl in ("het", "mixed", "hom", "none"):
        c = Counter()
        for r in rows:
            if r["class"] != cl or (kinds and r["kind"] not in kinds):
                continue
            c[(r["A"], r["B"])] += int(r["n"])
        het_a = sum(v for (a, b), v in c.items() if a == "het")
        het_b = sum(v for (a, b), v in c.items() if b == "het")
        hom_a = sum(v for (a, b), v in c.items() if a == "hom")
        hom_b = sum(v for (a, b), v in c.items() if b == "hom")
        print(f"{cl}\t{het_a}\t{het_b}\t{hom_a}\t{hom_b}\t{c[('hom','het')]}\t{c[('ref','het')]}\t"
              f"{c[('het','hom')]}\t{c[('het','ref')]}\t{c[('nc','het')]}\t{c[('het','nc')]}")


if __name__ == "__main__":
    main(sys.argv[1], set(sys.argv[2:]))
