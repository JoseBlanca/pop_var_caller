"""Pick a diverse, reproducible subset of the windows find_sites.py flagged.

    uv run python select_sites.py --classified CLASSIFIED.tsv --per-shape N --prefix P \
        [--truth-only] [--seed 1] > SITES.tsv

Every flagged haplotype is labelled with a *shape*, from its usual description and the commonest
other description of its reads:

  moved_past_mismatch   the same events, an indel on the other side of a mismatch (issue 1's
                        mechanism: two alignments of equal score)
  indel_pair            either description has two or more indels (the stuttering benchmark's
                        chr1:813,131: 2D+6I against 1X+4I)
  indel_other_length    one indel each, of different lengths or kinds, plus mismatches
  gap_vs_mismatches     a gap in one description, mismatches in its place in the other

Only haplotypes with two or more reads written another way are eligible (with --truth-only, also
a GIAB truth haplotype). Within each shape, windows are drawn at random from `--seed`, those with
spanning reads written two ways first.
"""

import argparse
import csv
import random
import sys
from collections import defaultdict


def kinds(desc):
    if desc in ("ref", "-", ""):
        return []
    out = []
    for e in desc.split():
        if ">" in e:
            out.append("X")
        elif "+" in e:
            out.append(f"I{len(e.split('+')[1])}")
        else:
            out.append(f"D{len(e.split('-')[1])}")
    return sorted(out)


def shape(usual, other):
    ku, ko = kinds(usual), kinds(other)
    if not ku:
        return "reference_written_with_events"
    if ku == ko:
        return "moved_past_mismatch"
    nu = sum(k[0] in "ID" for k in ku)
    no = sum(k[0] in "ID" for k in ko)
    if nu >= 2 or no >= 2:
        return "indel_pair"
    if nu == 1 and no == 1:
        return "indel_other_length"
    return "gap_vs_mismatches"


def other_desc(r):
    if r["span_other"] != "-":
        return r["span_other"].split("|")[0].rsplit("=", 1)[0]
    return r["partial_other_descriptions"].split("|")[0].rsplit("=", 1)[0]


def other_reads(r):
    span = 0 if r["span_other"] == "-" else sum(
        int(x.rsplit("=", 1)[1]) for x in r["span_other"].split("|"))
    return span + int(r["partial_other"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--classified", required=True)
    ap.add_argument("--per-shape", type=int, default=5)
    ap.add_argument("--prefix", required=True)
    ap.add_argument("--truth-only", action="store_true")
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    rows = list(csv.DictReader(open(args.classified), delimiter="\t"))
    by = defaultdict(dict)
    for r in rows:
        if other_reads(r) < 2:
            continue
        if args.truth_only and r.get("truth_status") != "truth_haplotype":
            continue
        s = shape(r["usual_description"], other_desc(r))
        # one row per window: the haplotype with the most reads written another way
        cur = by[s].get(r["name"])
        if cur is None or other_reads(r) > other_reads(cur):
            by[s][r["name"]] = r
    rng = random.Random(args.seed)
    print("case\tchrom\tstart\tend\tshape\tnote\tunit")
    for s in sorted(by):
        cands = sorted(by[s].values(), key=lambda r: r["name"])
        rng.shuffle(cands)
        cands.sort(key=lambda r: r["span_other"] == "-")  # spanning evidence first (stable)
        for r in cands[:args.per_shape]:
            note = (f"usual {r['usual_description']} ({r['span_usual']} spanning reads); "
                    f"other {other_desc(r)}; written another way: {r['span_other']} spanning, "
                    f"{r['partial_other']} partial")
            print(f"{args.prefix}_{r['chrom']}_{int(r['start']) + 1}\t{r['chrom']}\t{r['start']}\t"
                  f"{r['end']}\t{s}\t{note}\t{r['name']}")


if __name__ == "__main__":
    sys.exit(main())
