"""Fix A's STR windows, with the repeat each one widens, from `pvc dev inspect-psp` dumps.

    uv run python windows.py --a A_ROWS.tsv [A_ROWS2.tsv ...] --main MAIN_ROWS.tsv > windows.tsv

Each input is inspect-psp output already cut to its repeat rows (`locus_kind` repeat_tract or
repeat_bundle). A's STR loci are the windows. The repeat inside a window is main's STR locus that
the window contains (main writes the unwidened segment or bundle); where main has none, the span
of the reference runs A's bundle lists. Writes contig, window start, window end, repeat start,
repeat end, 0-based half-open (inspect-psp writes 1-based, both ends included) and where the repeat came from.
"""

import argparse
import bisect


def loci(paths):
    out = {}
    for p in paths:
        for line in open(p):
            if line.startswith("#") or line.startswith("contig\t"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[3] not in ("repeat_tract", "repeat_bundle"):
                continue
            out.setdefault((f[0], int(f[1]) - 1, int(f[2])), f[4] if f[3] == "repeat_bundle" else "")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--a", nargs="+", required=True)
    ap.add_argument("--main", nargs="+", required=True)
    args = ap.parse_args()
    a = loci(args.a)
    m = loci(args.main)
    by = {}
    for c, s, e in m:
        by.setdefault(c, []).append((s, e))
    for v in by.values():
        v.sort()
    src = {"main": 0, "runs": 0}
    for (c, s, e), runs in sorted(a.items()):
        v = by.get(c, [])
        i = bisect.bisect_left(v, (s, -1))
        inner = [x for x in v[i:i + 4] if x[0] >= s and x[1] <= e]
        if inner:
            rs = min(x[0] for x in inner)
            re_ = max(x[1] for x in inner)
            how = "main"
        elif runs:
            spans = [(int(o), int(o) + int(n)) for _, o, n in (r.split(":") for r in runs.split(","))]
            rs = s + min(x[0] for x in spans)
            re_ = s + max(x[1] for x in spans)
            how = "runs"
        else:
            continue
        src[how] += 1
        print(f"{c}\t{s}\t{e}\t{rs}\t{re_}\t{how}")
    import sys
    print(f"windows from main {src['main']}, from runs {src['runs']}", file=sys.stderr)


if __name__ == "__main__":
    main()
