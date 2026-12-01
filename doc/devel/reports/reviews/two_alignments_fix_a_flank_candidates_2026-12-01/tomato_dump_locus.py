"""Print one tomato window's evidence side by side, for reading a lost flank change by hand.

    uv run python tomato_dump_locus.py WHERE_LOST.tsv EXPLAIN.tsv CONTIG WIN_START [SIDE SIG]

For the window: the candidates kept (from EXPLAIN), the site's QUAL and outcome, and for each
accession main calls the change in: main's records, A's, the accession's crossing reads by window
sequence, D's genotype, and the alignment counts (carriers, carriers crossing the window, carriers
at base quality 20 or more).
"""

import collections
import sys


def main():
    where, explain, contig, ws = sys.argv[1:5]
    side = sys.argv[5] if len(sys.argv) > 5 else None
    sig = sys.argv[6] if len(sys.argv) > 6 else None
    ws = int(ws)
    rows = []
    with open(where) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for l in fh:
            r = dict(zip(head, l.rstrip("\n").split("\t")))
            if r["contig"] == contig and int(r["win_start"]) == ws and (side is None or r["side"] == side) \
                    and (sig is None or r["sig"] == sig):
                rows.append(r)
    we = int(rows[0]["win_end"])
    samples = {r["sample"] for r in rows}
    ex = collections.defaultdict(list)
    for line in open(explain):
        if line.startswith("#") or line.startswith("contig\t"):
            continue
        f = line.rstrip("\n").split("\t")
        if f[0] != contig or int(f[2]) < ws + 1 or int(f[1]) > we:
            continue
        ex[f[3]].append(f)
    r0 = rows[0]
    print(f"== {contig}:{ws + 1}-{we} {r0['side']} {r0['ref_sig']}>{r0['sig']} ({r0['class']}), main in {len(rows)} accessions")
    for f in ex["locus"] + ex["site"] + ex["paralog"] + ex["outcome"]:
        print("  ", f[3], f[6], f[7] if len(f) > 7 else "")
    for f in ex["allele"]:
        if f[6].startswith("kept"):
            print("   cand", f[6].rsplit("_", 1)[1], f[5], f[7])
    for r in rows:
        s = r["sample"]
        reads = [f"{f[5]}x{f[6]}" for f in ex["reads"] if f[4] == s]
        gt = [f[6] + " " + f[7] for f in ex["genotype"] if f[4] == s]
        print(f"  {s}: main {r['main_records']}")
        print(f"     A {r['a_records']}; D gt {gt}; reads {reads}")
        print(f"     aln carriers {r['aln_carriers']} crossing {r['aln_cross']} q20 {r['aln_q20']}")


if __name__ == "__main__":
    main()
