# /// script
# dependencies = []
# ///
"""Introgression blocks (owner's tomato25 analysis, 100 kb calls) that overlap the benchmark regions,
per benchmark run.

usage: uv run blocks_in_regions.py OUT.tsv

Writes one row per (run, region) with the bp of the region inside het, hom and mixed blocks of that
run's sample, plus a per-run summary on stdout.
"""
import csv
import sys
from collections import defaultdict

MAIN = "/Users/jose/devel/pop_var_caller"
INTRO = f"{MAIN}/tmp/introgressions"
REGIONS = {
    "tomato1/crams": f"{MAIN}/benchmarks/tomato1/regions.bed",
    "tomato2/bams": f"{MAIN}/benchmarks/tomato2/regions_n160_200kb.bed",
}


def read_bed(path):
    with open(path) as fh:
        return [(c, int(s), int(e)) for c, s, e, *_ in (l.split() for l in fh if l.strip())]


def main(out):
    runs = [l.rstrip("\n").split("\t") for l in open(f"{INTRO}/bench_sample_map.tsv")]
    blocks = defaultdict(list)
    with open(f"{INTRO}/work/blocks.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            blocks[r["sample"]].append((r["chrom"], int(r["start"]), int(r["end"]), r["state"]))
    regions = {k: read_bed(v) for k, v in REGIONS.items()}
    with open(out, "w") as fo:
        fo.write("source\trun\tsample\tchrom\tstart\tend\thet_bp\thom_bp\tmixed_bp\n")
        for source, run, sample in runs:
            base = sample.split("_")[0]
            tot = defaultdict(int)
            for c, s, e in regions[source]:
                bp = defaultdict(int)
                for bc, bs, be, st in blocks.get(base, []):
                    if bc == c and bs < e and be > s:
                        bp[st] += min(e, be) - max(s, bs)
                fo.write(f"{source}\t{run}\t{sample}\t{c}\t{s}\t{e}\t{bp['het']}\t{bp['hom']}\t{bp['mixed']}\n")
                for k in bp:
                    tot[k] += bp[k]
            known = base in blocks
            print(f"{source}\t{run}\t{sample}\tknown={known}\thet={tot['het']}\thom={tot['hom']}\tmixed={tot['mixed']}")


if __name__ == "__main__":
    main(sys.argv[1])
