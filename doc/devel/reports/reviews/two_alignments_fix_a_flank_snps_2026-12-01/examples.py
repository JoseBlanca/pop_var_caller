"""Print the report's example rows from `site_reads.py` output.

    uv run python examples.py site_reads.tsv CONTIG:POS [CONTIG:POS ...]

POS is a 1-based position inside the window (the site's own position). For each, the main-only
row whose window holds it: the window, side, the truth's, main's and A's records over the stretch,
and the read counts.
"""

import sys


def main():
    path, wanted = sys.argv[1], sys.argv[2:]
    rows = []
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            rows.append(dict(zip(hdr, line.rstrip("\n").split("\t"))))
    for w in wanted:
        c, p = w.split(":")
        p = int(p.replace(",", ""))
        for r in rows:
            if (r["who"] == "main_only" and r["contig"] == c
                    and int(r["win_start"]) < p <= int(r["win_end"])):
                print(f"| {c}:{p:,} | {r['side']} | {r['truth_records']} | {r['main_records']} | "
                      f"{r['a_records']} | complete {r['complete']}, carrying {r['complete_carriers']} "
                      f"(most in one sequence {r['best_seq_carriers']}); partial on that side "
                      f"{r['partial_side']}, carrying {r['partial_carriers']} | alignments: carrying "
                      f"{r['aln_carriers']}, crossing {r['aln_cross']}, held {r['aln_held']}, "
                      f"unanchored {r['aln_unanchored']}; at Q>=20 {r['aln_q20']} "
                      f"(crossing {r['aln_cross_q20']}) |")


if __name__ == "__main__":
    main()
