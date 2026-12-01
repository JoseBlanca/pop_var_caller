"""Write the catalogue's real cases and their expected haplotypes from the chosen sites.

    uv run --with pysam python build_real_cases.py issue1  --download DIR
    uv run --with pysam python build_real_cases.py hg002   --ref GRCh38.fa --truth TRUTH.vcf.gz
    uv run --with pysam python build_real_cases.py stutter --cohort DIR
    uv run --with pysam python build_real_cases.py tomato  --ref TOMATO.fa --sites TOMATO_SITES.tsv

Each reads `catalogue/<dataset>_sites.tsv` (the sites chosen by hand, with why) and writes
`catalogue/<dataset>_cases.tsv` and `catalogue/<dataset>_expected.tsv`:

- **issue1**: the reporter's simulated truth (`truth.vcf`, phased), both samples of each case.
- **hg002**: GIAB HG002 tandem-repeat truth v1.0.1 (phased per record). A site's window is widened
  until no truth record lies within 25 bases outside it, so that the scorer's assumption (the
  truth is the reference just outside the window) holds.
- **stutter**: the simulator's own tables (`segment_alleles.tsv`, `segment_genotypes.tsv`, and the
  bundle tables): each sample's two window sequences, all 50 samples.
- **tomato**: no truth. The expected answer is the read-bases check (find_sites.py --all output
  for the 63 accessions, `--sites`): the observed haplotypes are those with two or more spanning
  reads pooled; a sample is scored only when its reads are unambiguous (see `tomato_genotype`).
"""

import argparse
import csv
import os
import sys

import pysam

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "lib"))
import truth  # noqa: E402

CAT = os.path.join(HERE, "catalogue")
MARGIN = 25


def read_sites(dataset):
    with open(os.path.join(CAT, f"{dataset}_sites.tsv")) as fh:
        rows = [r for r in csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t")]
    return rows


def write(dataset, cases, expected, extra_cols):
    with open(os.path.join(CAT, f"{dataset}_cases.tsv"), "w") as fh:
        fh.write("\t".join(["case", "category", "chrom", "start", "end"] + extra_cols) + "\n")
        for c in cases:
            fh.write("\t".join(str(c[k]) for k in ["case", "category", "chrom", "start", "end"]
                               + extra_cols) + "\n")
    with open(os.path.join(CAT, f"{dataset}_expected.tsv"), "w") as fh:
        fh.write("case\tsample\thaplotype1\thaplotype2\n")
        for case, sample, h1, h2 in expected:
            fh.write(f"{case}\t{sample}\t{h1}\t{h2}\n")


def widen_clear(vcf, chrom, s, e):
    """Widen [s, e) until no truth record lies within MARGIN bases outside it."""
    while True:
        recs = truth._overlapping(vcf, chrom, s - MARGIN, e + MARGIN)
        ns = min([s] + [r.pos - 1 for r in recs])
        ne = max([e] + [r.pos - 1 + len(r.ref) for r in recs])
        if (ns, ne) == (s, e):
            return s, e
        s, e = ns, ne


def from_truth_vcf(vcf_path, fasta_path, sites, category, samples=None, clear=True):
    vcf = pysam.VariantFile(vcf_path)
    fa = pysam.FastaFile(fasta_path)
    cases, expected = [], []
    for site in sites:
        s, e = int(site["start"]), int(site["end"])
        if clear:
            s, e = widen_clear(vcf, site["chrom"], s, e)
        case = site["case"]
        names = samples or list(vcf.header.samples)
        for smp in names:
            ws, we, haps = truth.truth_haplotypes(vcf, fa, site["chrom"], s, e, smp)
            assert (ws, we) == (s, e), f"{case}: a truth record crosses the window"
            expected.append((case, smp, *haps))
        c = dict(site)
        c.update(case=case, category=category, start=s, end=e, scan_start=site["start"],
                 scan_end=site["end"])
        cases.append(c)
    return cases, expected


def tomato_genotype(counts, haps):
    """A sample's genotype from its reads, or None when the reads do not settle it.

    counts: {haplotype: reads of this sample}. Homozygous when one haplotype has 3 or more reads
    and no other observed haplotype has any. Heterozygous when exactly two have reads, each 3 or
    more and the smaller at least a third of the two together: tomato libraries stutter, and a
    stutter product that is a real allele elsewhere in the cohort can take one or two of a
    sample's reads. Anything else is left unscored."""
    seen = {h: k for h, k in counts.items() if k > 0}
    if len(seen) == 1:
        (h, k), = seen.items()
        return (h, h) if k >= 3 else None
    if len(seen) == 2:
        (a, ka), (b, kb) = sorted(seen.items())
        if min(ka, kb) >= 3 and min(ka, kb) * 3 >= ka + kb:
            return (a, b)
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dataset", choices=["issue1", "hg002", "stutter", "tomato"])
    ap.add_argument("--download")
    ap.add_argument("--ref")
    ap.add_argument("--truth")
    ap.add_argument("--cohort")
    ap.add_argument("--sites")
    args = ap.parse_args()
    sites = read_sites(args.dataset)
    if args.dataset == "issue1":
        cases, expected = [], []
        for site in sites:
            d = os.path.join(args.download, site["reporter_case"])
            c, e = from_truth_vcf(os.path.join(d, "truth.vcf"), os.path.join(d, "reference.fa"),
                                  [site], "issue1", clear=False)
            cases += c
            expected += e
        write("issue1", cases, expected, ["note", "reporter_case", "scan_start", "scan_end"])
    elif args.dataset == "hg002":
        cases, expected = from_truth_vcf(args.truth, args.ref, sites, "hg002", ["HG002"])
        write("hg002", cases, expected, ["shape", "note", "scan_start", "scan_end"])
    elif args.dataset == "stutter":
        alleles, genotypes = {}, {}
        for kind in ("segment", "bundle"):
            with open(os.path.join(args.cohort, f"{kind}_alleles.tsv")) as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    alleles[(r[kind], r["allele"])] = (r["chrom"], int(r["window_start"]),
                                                       int(r["window_end"]), r["sequence"])
            with open(os.path.join(args.cohort, f"{kind}_genotypes.tsv")) as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    genotypes.setdefault(r[kind], []).append(
                        (r["sample"], r["first_copy"], r["second_copy"]))
        cases, expected = [], []
        for site in sites:
            unit = site["unit"]
            chrom, s, e, _ = alleles[(unit, "0")]
            for smp, a, b in genotypes[unit]:
                expected.append((site["case"], smp, alleles[(unit, a)][3], alleles[(unit, b)][3]))
            c = dict(site)
            c.update(category="stutter", chrom=chrom, start=s, end=e, scan_start=s, scan_end=e)
            cases.append(c)
        write("stutter", cases, expected, ["unit", "shape", "note", "scan_start", "scan_end"])
    else:
        fa = pysam.FastaFile(args.ref)
        found = {}
        with open(args.sites) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                found.setdefault(r["name"], []).append(r)
        cases, expected = [], []
        for site in sites:
            rows = found[site["unit"]]
            haps = {}
            for r in rows:
                per = {}
                for item in r["samples"].split(","):
                    if item:
                        smp, k = item.rsplit(":", 1)
                        per[smp] = int(k)
                haps[r["haplotype_bases"]] = per
            samples = sorted({smp for per in haps.values() for smp in per})
            for h in haps:
                expected.append((site["case"], "*", h, h))
            scored = 0
            for smp in samples:
                gt = tomato_genotype({h: per.get(smp, 0) for h, per in haps.items()}, haps)
                if gt:
                    expected.append((site["case"], smp, *gt))
                    scored += 1
            r0 = rows[0]
            c = dict(site)
            c.update(category="tomato", chrom=r0["chrom"], start=r0["start"], end=r0["end"],
                     haplotypes=len(haps), scored_samples=scored, scan_start=r0["start"],
                     scan_end=r0["end"])
            cases.append(c)
        write("tomato", cases, expected, ["shape", "note", "haplotypes", "scored_samples",
                                          "scan_start", "scan_end"])


if __name__ == "__main__":
    sys.exit(main())
