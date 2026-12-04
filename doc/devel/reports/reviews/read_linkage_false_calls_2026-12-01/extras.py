"""The report's secondary tables, from the per-depth linkage tables.

    uv run python extras.py --tmp TMP_DIR --depths 5x 10x 30x [--threshold 2]

1. FILTER values and QUAL < 20 per class and verdict: what pvc's own filters already remove.
2. For false calls joined to a neighbour: was that neighbour itself a true call?
3. Copy balance: of the fragments linked at the call, the share on the copy that carries the
   variant (the copy with more variant fragments), for true hets and false calls.
4. Genotype check: whether the read table prefers a genotype other than the one called (log10
   ratio >= threshold), per verdict.
5. Examples: calls at or above the threshold, false ones first, with their read tables.
"""

import argparse
import math
from collections import Counter, defaultdict


def load(path):
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(head, l.rstrip("\n").split("\t"))) for l in fh]


def models(v1, r1, v2, r2, e=0.03):
    le, l1e = math.log10(e), math.log10(1 - e)
    return {"cis1": v1 * l1e + r1 * le + v2 * le + r2 * l1e,
            "cis2": v1 * le + r1 * l1e + v2 * l1e + r2 * le,
            "hom": (v1 + v2) * l1e + (r1 + r2) * le}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tmp", required=True)
    ap.add_argument("--depths", nargs="+", required=True)
    ap.add_argument("--threshold", type=float, default=2.0)
    args = ap.parse_args()
    for depth in args.depths:
        rows = load(f"{args.tmp}/{depth}/linkage.tsv")
        by_pos = {(r["chrom"], r["pos"]): r for r in rows}
        print(f"\n## {depth}")
        print("\n1. FILTER and QUAL < 20 (class, verdict, calls, FILTER counts, QUAL<20)")
        g = defaultdict(list)
        for r in rows:
            g[(r["kind"], r["verdict"])].append(r)
        for k, v in sorted(g.items()):
            lowq = sum(r["qual"] != "." and float(r["qual"]) < 20 for r in v)
            print(f"  {k[0]}\t{k[1]}\t{len(v)}\t{dict(Counter(r['filter'] for r in v))}\t{lowq}")
        print("\n2. neighbour of linked false calls (verdict of the neighbour as a call)")
        c = Counter()
        for r in rows:
            n = sum(int(r[x]) for x in ("v1", "r1", "v2", "r2"))
            if r["verdict"] == "false_variant" and n >= 1:
                nb = by_pos.get((r["chrom"], r["neighbour_pos"]))
                c[nb["verdict"] if nb else "outside confident regions"] += 1
        print("  ", dict(c))
        print("\n3. copy balance at het calls with >= 8 linked fragments and >= 2 variant ones: "
              "share of linked fragments on the variant's copy")
        for ver in ("true", "false_variant", "wrong_genotype"):
            shares = []
            for r in rows:
                if r["verdict"] != ver or r["gt"] not in ("0/1", "1/0"):
                    continue
                v1, r1, v2, r2 = (int(r[x]) for x in ("v1", "r1", "v2", "r2"))
                if v1 + r1 + v2 + r2 < 8 or v1 + v2 < 2:
                    continue
                on = v1 + r1 if v1 >= v2 else v2 + r2
                shares.append(on / (v1 + r1 + v2 + r2))
            shares.sort()
            if shares:
                q = lambda p: shares[min(len(shares) - 1, int(p * len(shares)))]
                low = sum(s < 0.35 for s in shares)
                print(f"  {ver}\tn={len(shares)}\tq10={q(0.1):.2f}\tmedian={q(0.5):.2f}\t"
                      f"q90={q(0.9):.2f}\tshare<0.35: {low}")
        print(f"\n4. genotype check: read table prefers another genotype by >= "
              f"{args.threshold} log10 units")
        c = Counter()
        for r in rows:
            v1, r1, v2, r2 = (int(r[x]) for x in ("v1", "r1", "v2", "r2"))
            if v1 + r1 + v2 + r2 == 0:
                continue
            m = models(v1, r1, v2, r2)
            het = max(m["cis1"], m["cis2"])
            homcall = r["gt"] in ("1/1", "2/2") or (r["gt"] == "1/2")
            diff = (het - m["hom"]) if homcall else (m["hom"] - het)
            c[(r["kind"], r["verdict"], diff >= args.threshold)] += 1
        for k in sorted(c):
            if k[2]:
                tot = c[(k[0], k[1], True)] + c[(k[0], k[1], False)]
                print(f"  {k[0]}\t{k[1]}\tflagged {c[k]} of {tot} linked")
        print(f"\n5. calls with spread_score >= {args.threshold}")
        hits = [r for r in rows if float(r["spread_score"]) >= args.threshold]
        hits.sort(key=lambda r: (r["verdict"] == "true", -float(r["spread_score"])))
        for r in hits:
            print(f"  {r['chrom']}:{r['pos']}\t{r['kind']}\t{r['verdict']}\t{r['ref'][:20]}>"
                  f"{r['alts'][:30]}\tGT {r['gt']}\tQUAL {r['qual']}\tGQ {r['gq']}\tAD {r['ad']}\t"
                  f"FILTER {r['filter']}\ttruth {r['truth'][:40]}\tneighbour +{r['distance']}\t"
                  f"v1 {r['v1']} r1 {r['r1']} v2 {r['v2']} r2 {r['r2']}\tscore {r['spread_score']}")


if __name__ == "__main__":
    main()
