"""Tracts a fix loses on the suite scorer's tract-alone comparison, classified by the atomised score.

    uv run python classify_losses.py --main-verdicts MAIN/verdicts.tsv --fix-verdicts FIX/verdicts.tsv \
        --main-atom MAIN.atom.tsv --fix-atom FIX.atom.tsv [--sample N --seed S --sample-out ROWS.tsv]

A tract is *lost* when the suite scorer (`tract_qual_experiment.py --verdicts-out`) calls it right
over the tract alone for main and not for the fix. Each lost tract is classified from the atomised
scorer's per-tract table (`atomised_tract_score.py --out-tracts`) for the fix:

- representation only: the fix's haplotypes over the tract and 10 bases a side are the truth's
  (`all_right`), so the tract-alone loss comes from where the tract's edge falls in a record;
- real, other change: the tract's length changes are right, but a substitution in the tract or a
  change within 10 bases of it is not;
- real, length: the tract's length changes are wrong.

Gains (right for the fix, not for main) are classified the same way from main's table.
"""

import argparse
import random
from collections import Counter


def verdicts(path):
    out = {}
    with open(path) as fh:
        head = next(fh).rstrip("\n").split("\t")
        for line in fh:
            f = dict(zip(head, line.rstrip("\n").split("\t")))
            out[(f["contig"], int(f["start"]), int(f["end"]))] = (f["period_class"], f["verdict"])
    return out


def atom(path):
    out = {}
    with open(path) as fh:
        head = next(fh).rstrip("\n").split("\t")
        for line in fh:
            f = dict(zip(head, line.rstrip("\n").split("\t")))
            out[(f["contig"], int(f["start"]), int(f["end"]))] = f
    return out


def kind(row):
    if row is None:
        return "not scored"
    if row["verdict"] != "scored":
        return row["verdict"]
    if row["all_right"] == "1":
        return "representation only"
    if row["length_right"] == "1":
        return "real: length right, a substitution or flank change wrong"
    return "real: length wrong"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--main-verdicts", required=True)
    ap.add_argument("--fix-verdicts", required=True)
    ap.add_argument("--main-atom", required=True)
    ap.add_argument("--fix-atom", required=True)
    ap.add_argument("--sample", type=int, default=0)
    ap.add_argument("--seed", type=int, default=20261201)
    ap.add_argument("--sample-out")
    args = ap.parse_args()
    mv, fv = verdicts(args.main_verdicts), verdicts(args.fix_verdicts)
    ma, fa = atom(args.main_atom), atom(args.fix_atom)
    lost, gained = [], []
    for k in sorted(set(mv) | set(fv)):
        m = mv.get(k, (None, "absent"))
        f = fv.get(k, (None, "absent"))
        cls = m[0] or f[0]
        if cls == "flagged_truth_error":
            continue
        if m[1] == "right" and f[1] != "right":
            lost.append((k, cls, f[1]))
        elif f[1] == "right" and m[1] != "right":
            gained.append((k, cls, m[1]))
    for name, rows, table in (("lost", lost, fa), ("gained", gained, ma)):
        c = Counter((cls, kind(table.get(k))) for k, cls, _ in rows)
        print(f"{name}\ttotal\t{len(rows)}")
        for key in sorted(c):
            print(f"{name}\t{key[0]}\t{key[1]}\t{c[key]}")
    if args.sample and args.sample_out:
        pick = sorted(random.Random(args.seed).sample(lost, min(args.sample, len(lost))))
        with open(args.sample_out, "w") as out:
            out.write("contig\tstart\tend\tclass\tsuite_verdict_fix\tatomised_kind\ttruth_records\t"
                      "main_records\tfix_records\ttruth_haps\tfix_haps\n")
            for k, cls, v in pick:
                r, m = fa.get(k), ma.get(k)
                out.write(f"{k[0]}\t{k[1]}\t{k[2]}\t{cls}\t{v}\t{kind(r)}\t"
                          f"{r['truth_records'] if r else '-'}\t{m['call_records'] if m else '-'}\t"
                          f"{r['call_records'] if r else '-'}\t{r['truth_haps'] if r else '-'}\t"
                          f"{r['call_haps'] if r else '-'}\n")


if __name__ == "__main__":
    main()
