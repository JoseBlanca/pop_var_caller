# /// script
# dependencies = []
# ///
"""Write a PVC_LOCAL_INBREEDING table (src/calling/local_inbreeding.rs) from windowed_f.py's
per-region estimates.

usage: uv run make_table.py PARAMS.toml REGIONS.tsv MODE OUT.tsv
  MODE ident    every window gets the sample's parameters-file coefficient (must reproduce the run)
       win      every window gets its own estimate, capped at 0.99
       winlow   a window's own estimate where it is below the parameters-file coefficient, else that
                coefficient (lowers F where a window is heterozygous, never raises it)
Run-sample order is the order of the [inbreeding] rows; contig order is the reference .fai's.
"""
import csv
import re
import sys

FAI = "/Users/jose/devel/pop_var_caller/tmp/code_quality_oracle/in/tomato/S_lycopersicum_chromosomes.4.00.fa.fai"
CAP = 0.99


def main(params, regions, mode, out):
    order, fitted = [], {}
    section = False
    for l in open(params):
        if l.startswith("["):
            section = l.strip() == "[inbreeding]"
        m = re.match(r'\s*\{ sample = "([^"]+)", inbreeding_coefficient = \{ value = ([0-9.eE+-]+)', l)
        if section and m:
            order.append(m.group(1))
            fitted[m.group(1)] = float(m.group(2))
    contig = {l.split("\t")[0]: i for i, l in enumerate(open(FAI))}
    n = 0
    with open(out, "w") as fo:
        for r in csv.DictReader(open(regions), delimiter="\t"):
            s = r["sample"]
            g = fitted[s]
            w = min(float(r["F"]), CAP)
            v = {"ident": g, "win": w, "winlow": min(w, g)}[mode]
            # regions.tsv carries BED coordinates (0-based start, end exclusive) -> 1-based inclusive
            fo.write(f"{order.index(s)}\t{contig[r['chrom']]}\t{int(r['start']) + 1}\t{r['end']}\t{v!r}\n")
            n += 1
    print(f"{n} windows, {len(order)} samples", file=sys.stderr)


if __name__ == "__main__":
    main(*sys.argv[1:5])
