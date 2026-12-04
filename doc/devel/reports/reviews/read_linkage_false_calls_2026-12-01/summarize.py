"""Tables of the report from the per-depth linkage tables.

    uv run python summarize.py --tmp TMP_DIR --depths 5x 10x 30x

Reads TMP_DIR/<depth>/linkage.tsv. Classes: `snp`, `indel` (generic path, any other length or
an MNP), `str` (STR records). Generic-path calls within 10 bases of an STR record that the same
run wrote are reported as their own class (`snp_flank`, `indel_flank`); a repeat called
homozygous reference writes no record, so this marks only flanks of variant repeats.
"""

import argparse
from collections import Counter, defaultdict

THRESHOLDS = [0.5, 1, 2, 3, 4, 5, 6, 8, 10]


def load(path):
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(head, l.rstrip("\n").split("\t"))) for l in fh]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tmp", required=True)
    ap.add_argument("--depths", nargs="+", required=True)
    args = ap.parse_args()
    for depth in args.depths:
        rows = load(f"{args.tmp}/{depth}/linkage.tsv")
        # STR flank: a generic-path call within 10 bases of an STR record of the same run.
        spans = {}
        for r in rows:
            if r["kind"] == "str":
                spans.setdefault(r["chrom"], []).append((int(r["pos"]), int(r["pos"]) + len(r["ref"])))
        flank = set()
        for r in rows:
            if r["kind"] != "str":
                p, e = int(r["pos"]), int(r["pos"]) + len(r["ref"])
                if any(p <= b + 10 and e >= a - 10 for a, b in spans.get(r["chrom"], [])):
                    flank.add((r["chrom"], r["pos"]))
        for r in rows:
            r["class"] = r["kind"] if r["kind"] == "str" or (r["chrom"], r["pos"]) not in flank \
                else r["kind"] + "_flank"
            r["score"] = float(r["spread_score"])
            r["linked"] = sum(int(r[k]) for k in ("v1", "r1", "v2", "r2"))
        print(f"\n## {depth}\n")
        print("class\tverdict\tcalls\twith_neighbour\tlinked>=1\tlinked>=4\tscore>0\t"
              "median_score_linked")
        groups = defaultdict(list)
        for r in rows:
            groups[(r["class"], r["verdict"])].append(r)
        for (cls, ver), g in sorted(groups.items()):
            linked = sorted(r["score"] for r in g if r["linked"] >= 1)
            med = linked[len(linked) // 2] if linked else float("nan")
            print(f"{cls}\t{ver}\t{len(g)}\t{sum(int(r['n_neighbours']) > 0 for r in g)}\t"
                  f"{len(linked)}\t{sum(r['linked'] >= 4 for r in g)}\t"
                  f"{sum(r['score'] > 0 for r in g)}\t{med:.2f}")
        print("\nthreshold sweep: calls with spread_score >= t (caught false variant / caught "
              "wrong genotype / lost true)")
        classes = sorted({r["class"] for r in rows})
        print("t\t" + "\t".join(classes))
        for t in THRESHOLDS:
            cells = []
            for cls in classes:
                c = Counter(r["verdict"] for r in rows if r["class"] == cls and r["score"] >= t)
                cells.append(f"{c['false_variant']}/{c['wrong_genotype']}/{c['true']}")
            print(f"{t}\t" + "\t".join(cells))
        print("\nfilters on the caught calls at t = 2 (FILTER column; QUAL < 20; GQ < 20)")
        for ver in ("false_variant", "wrong_genotype", "true"):
            g = [r for r in rows if r["score"] >= 2 and r["verdict"] == ver]
            f = Counter(r["filter"] for r in g)
            lowq = sum(r["qual"] != "." and float(r["qual"]) < 20 for r in g)
            lowgq = sum(r["gq"] != "." and int(r["gq"]) < 20 for r in g)
            print(f"{ver}\t{len(g)}\t{dict(f)}\tQUAL<20 {lowq}\tGQ<20 {lowgq}")


if __name__ == "__main__":
    main()
