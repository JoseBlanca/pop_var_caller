"""Totals of a catalogue run: per category and mode, then every case that is not right.

    uv run python summarise.py <results dir>

Reads every `<run>.<mode>.score.tsv` that score.py wrote. A *case* is one window in one call set
(one configuration, one depth); its samples are scored one by one.
"""

import glob
import os
import sys
from collections import defaultdict


def main():
    d = sys.argv[1]
    rows = []
    for path in sorted(glob.glob(os.path.join(d, "*.score.tsv"))):
        run = os.path.basename(path).rsplit(".", 3)[0]
        with open(path) as fh:
            header = next(fh).rstrip("\n").split("\t")
            for line in fh:
                r = dict(zip(header, line.rstrip("\n").split("\t")))
                r["run"] = run
                rows.append(r)
    tot = defaultdict(lambda: defaultdict(int))
    for r in rows:
        k = (r["category"], r["mode"])
        t = tot[k]
        t["cases"] += 1
        t["case_" + r["verdict"]] += 1
        for v in ("right", "split", "wrong", "nocall", "ambiguous"):
            t["s_" + v] += int(r.get("samples_" + v, 0))
        t["invented"] += int(r["invented"])
        t["missed"] += int(r["missed"])
    print("category\tmode\tcases\tright\tsplit\twrong\t| samples right\tsplit\twrong\tnocall"
          "\tambiguous\t| invented\tmissed")
    for (cat, mode), t in sorted(tot.items()):
        print(f"{cat}\t{mode}\t{t['cases']}\t{t['case_right']}\t{t['case_split']}\t"
              f"{t['case_wrong']}\t| {t['s_right']}\t{t['s_split']}\t{t['s_wrong']}\t"
              f"{t['s_nocall']}\t{t['s_ambiguous']}\t| {t['invented']}\t{t['missed']}")
    failed = os.path.join(d, "failed.txt")
    if os.path.exists(failed):
        print()
        print("pvc runs that failed (their cases are not scored above):")
        with open(failed) as fh:
            for line in fh:
                print("  " + line.rstrip())
    print()
    print("cases not right (run, mode, case, verdict, samples right/split/wrong/nocall, "
          "invented, missed):")
    for r in rows:
        if r["verdict"] != "right":
            print(f"  {r['run']}\t{r['mode']}\t{r['case']}\t{r['verdict']}\t"
                  f"{r['samples_right']}/{r['samples_split']}/{r['samples_wrong']}/"
                  f"{r['samples_nocall']}\t{r['invented']}\t{r['missed']}")


if __name__ == "__main__":
    sys.exit(main())
