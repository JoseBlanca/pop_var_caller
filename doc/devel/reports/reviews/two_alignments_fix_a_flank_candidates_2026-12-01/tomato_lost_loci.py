"""The tomato flank changes main calls and A does not although A's cohort had them as candidates.

    uv run python tomato_lost_loci.py SITE_READS.tsv OUT.tsv [--sample N --seed S --sample-out ROWS.tsv]

Reads `site_reads.py` output of the flank-SNP report (main against A) and groups its `main_only`
rows (SNPs and 1-2 base indels) per distinct change: window, side, flank signature. A change is a
*candidate locus* when some accession's own reads met the candidate bar for a window sequence
carrying it (`bar` yes) or another accession's did (`cohort_bar` yes) -- the report's 515. Each is
split by whether A wrote no record in every accession where main has the change (`a_reference`)
or some record (`a_other`). Prints the counts; writes one row per candidate locus, and a random
sample of them.
"""

import argparse
import collections
import random

CLASSES = {"snp", "junction", "del1", "del2", "ins1", "ins2"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("site_reads")
    ap.add_argument("out")
    ap.add_argument("--sample", type=int, default=0)
    ap.add_argument("--seed", type=int, default=20261201)
    ap.add_argument("--sample-out")
    args = ap.parse_args()
    with open(args.site_reads) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        rows = [dict(zip(head, line.rstrip("\n").split("\t"))) for line in fh]
    rows = [r for r in rows if r["class"] in CLASSES and r["who"] == "main_only"]
    groups = collections.defaultdict(list)
    for r in rows:
        groups[(r["contig"], int(r["win_start"]), int(r["win_end"]), r["side"], r["sig"], r["ref_sig"], r["class"])].append(r)
    loci = []
    for key, rr in sorted(groups.items()):
        if all(r["complete"] == "." for r in rr):
            continue
        if not any(r["bar"] == "yes" or r.get("cohort_bar") == "yes" for r in rr):
            continue
        kind = "a_reference" if all(r["a_records"] == "-" for r in rr) else "a_other"
        loci.append((key, kind, rr))
    print(f"candidate loci\t{len(loci)}")
    print("by kind\t" + "\t".join(f"{k} {n}" for k, n in sorted(collections.Counter(k for _, k, _ in loci).items())))
    print("locus-samples\t" + str(sum(len(rr) for _, _, rr in loci)))
    cols = ["contig", "win_start", "win_end", "side", "sig", "ref_sig", "class", "kind", "accessions",
            "accessions_own_bar", "aln_carriers", "complete_carriers", "samples", "main_records_first", "a_records_first"]
    with open(args.out, "w") as out:
        out.write("\t".join(cols) + "\n")
        written = []
        for (contig, ws, we, side, sig, ref_sig, cls), kind, rr in loci:
            row = [contig, ws, we, side, sig, ref_sig, cls, kind, len(rr),
                   sum(r["bar"] == "yes" for r in rr),
                   sum(int(r["aln_carriers"]) for r in rr if r["aln_carriers"] not in (".", "")),
                   sum(int(r["complete_carriers"]) for r in rr if r["complete_carriers"] not in (".", "")),
                   ",".join(r["sample"] for r in rr), rr[0]["main_records"], rr[0]["a_records"]]
            out.write("\t".join(map(str, row)) + "\n")
            written.append(row)
    if args.sample and args.sample_out:
        pick = sorted(random.Random(args.seed).sample(written, min(args.sample, len(written))))
        with open(args.sample_out, "w") as out:
            out.write("\t".join(cols) + "\n")
            for row in pick:
                out.write("\t".join(map(str, row)) + "\n")


if __name__ == "__main__":
    main()
