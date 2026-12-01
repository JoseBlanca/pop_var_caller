"""The coverage table of a catalogue run: one row per case.

    uv run python coverage_table.py <results dir> > coverage_table.tsv

Columns: case, shape, source, samples, depth, aligner wrote one haplotype two ways (from the
read-bases check of the run's own reads: reads written with another description, and reads cut
short, summed over the non-reference haplotypes), where the expected answer comes from, and the
verdict in each mode with the samples right/split/wrong/no-call/ambiguous.
"""

import csv
import glob
import os
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
SOURCE = {
    "constructed": ("constructed", "simulated haplotypes (shapes.py), wgsim + minimap2"),
    "constructed_bwa": ("constructed, bwa", "simulated haplotypes (shapes.py), wgsim + bwa mem"),
    "constructed_stutter": ("constructed, stutter",
                            "simulated haplotypes (shapes.py), wgsim with pcr stutter + minimap2"),
    "hg002": ("HG002", "GIAB tandem-repeat truth v1.0.1"),
    "stutter": ("simulated (stuttering benchmark)", "simulator truth"),
    "tomato": ("tomato", "stutter-aware read-bases check"),
    "prev_str_edge": ("HG002, previous STR-edge sites", "GIAB truth (v1.0.1 tandem repeats or v4.2.1)"),
    "issue1": ("issue 1 reporter", "reporter's simulated truth"),
}


def shapes_of_catalogue():
    out = {}
    for path in glob.glob(os.path.join(HERE, "catalogue", "*_cases.tsv")):
        with open(path) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                out[r["case"]] = r.get("shape") or r.get("reporter_case") or "-"
    return out


def two_ways(results):
    out = defaultdict(lambda: [0, 0])
    for path in glob.glob(os.path.join(results, "*.two_ways.tsv")):
        with open(path) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["is_reference"] == "yes":
                    continue
                span = 0 if r["span_other"] == "-" else sum(
                    int(x.rsplit("=", 1)[1]) for x in r["span_other"].split("|"))
                out[r["name"]][0] += span + int(r["partial_other"])
                out[r["name"]][1] += int(r["cut_short"])
    return out


def run_size(run, case):
    if run.startswith("constructed_"):
        import re
        m = re.search(r"s(\d+)_d(\d+)$", run)
        return m.group(1), m.group(2)
    if run.startswith("prev_"):
        return "1", run.split("_")[2].rstrip("x")
    if run.startswith("hg002_"):
        return "1", run.split("_")[1].rstrip("x")
    if run == "stutter":
        return "50", "15"
    if run.startswith("tomato63"):
        return "63", "~10"
    if run.startswith("issue1"):
        return "2", "~15"
    return "?", "?"


def main():
    results = sys.argv[1]
    shapes = shapes_of_catalogue()
    tw = two_ways(results)
    rows = {}
    for path in sorted(glob.glob(os.path.join(results, "*.score.tsv"))):
        run = os.path.basename(path).rsplit(".", 3)[0]
        with open(path) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                key = r["case"]
                base = key.split("@")[0]
                if key not in rows:
                    n, depth = run_size(run, key)
                    other, cut = tw.get(key, (0, 0))
                    src, truth = SOURCE[r["category"]]
                    rows[key] = dict(case=key, shape=shapes.get(base, base), source=src,
                                     samples=n, depth=depth,
                                     two_ways="yes" if other >= 2 else ("one read" if other else "no"),
                                     other_reads=other, cut_short=cut, truth=truth)
                rows[key][r["mode"]] = (f"{r['verdict']} {r['samples_right']}/{r['samples_split']}/"
                                        f"{r['samples_wrong']}/{r['samples_nocall']}/"
                                        f"{r['samples_ambiguous']}")
    cols = ["case", "shape", "source", "samples", "depth", "two_ways", "other_reads", "cut_short",
            "truth", "direct", "psp"]
    print("\t".join(cols))
    for r in rows.values():
        print("\t".join(str(r.get(c, "-")) for c in cols))


if __name__ == "__main__":
    sys.exit(main())
