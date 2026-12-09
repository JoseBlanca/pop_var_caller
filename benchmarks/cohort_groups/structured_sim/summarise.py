"""Step 4's table: main against this branch on one or more simulated structured cohorts.

    uv run --no-project python summarise.py <work dir> [<work dir> ...]

For each work dir (`step4.sh`'s), depth (10x, 3x), cohort (`all`, `ten`, `sub:nN` of `sweep.sh`)
and arm with a scored call set (`main`, `groups`, `margin15`, `margin10`): per sample class (inbred, outbred, admixed, contaminated), summed over the class's samples
and over SNPs and indels,

- `het`: true heterozygous genotypes; `found`: called heterozygous;
- `false_het`: homozygous in truth (reference, or no variant, or alternative), called heterozygous;
- `het_as_hom`: true heterozygous called homozygous;

and the inbreeding coefficient each arm offered calling (`[inbreeding]` of `params_<arm>.toml`),
as the class's lowest–highest.
"""

import csv
import os
import sys
import tomllib
from collections import defaultdict

CLASSES = {"inb": "inbred", "out": "outbred", "adm": "admixed", "con": "contaminated"}


def scores(path):
    counts = defaultdict(int)
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            counts[(CLASSES[row["sample"][:3]], row["metric"])] += int(row["value"])
    return counts


def offered(path):
    with open(path, "rb") as fh:
        params = tomllib.load(fh)
    out = defaultdict(list)
    for row in params.get("inbreeding", {}).get("by_sample", []):
        out[CLASSES[row["sample"][:3]]].append(row["inbreeding_coefficient"]["value"])
    groups = params.get("population_structure", {}).get("groups", 1)
    return out, groups


def main(dirs):
    print("cohort\tdepth\tsamples\tarm\tgroups\tclass\thet\tfound\tfalse_het\thet_as_hom\tF_offered")
    for w in dirs:
        name = os.path.basename(os.path.normpath(w))
        for depth in ("10x", "3x"):
            root = os.path.join(w, "runs", depth)
            cohorts = sorted(c for c in os.listdir(root) if c != "psps" and c != "logs") \
                if os.path.isdir(root) else []
            for cohort in cohorts:
                d = os.path.join(root, cohort)
                arms = sorted(f[len("calls_"):-len(".score.tsv")] for f in os.listdir(d)
                              if f.startswith("calls_") and f.endswith(".score.tsv"))
                for arm in arms:
                    s = os.path.join(d, f"calls_{arm}.score.tsv")
                    p = os.path.join(d, f"params_{arm}.toml")
                    if not (os.path.exists(s) and os.path.exists(p)):
                        continue
                    c = scores(s)
                    f, groups = offered(p)
                    for cls in CLASSES.values():
                        het = c[(cls, "true_het")]
                        if not het and not f.get(cls):
                            continue
                        false = c[(cls, "ref_called_het")] + c[(cls, "homalt_called_het")]
                        fs = f.get(cls, [])
                        frange = f"{min(fs):.2f}-{max(fs):.2f}" if fs else ""
                        print(f"{name}\t{depth}\t{cohort}\t{arm}\t{groups}\t{cls}\t{het}\t"
                              f"{c[(cls, 'true_het_found')]}\t{false}\t"
                              f"{c[(cls, 'true_het_called_hom')]}\t{frange}")


if __name__ == "__main__":
    main(sys.argv[1:])
