"""Write the catalogue's real cases and their expected haplotypes from the chosen sites.

    uv run --with pysam python build_real_cases.py issue1  --download DIR
    uv run --with pysam python build_real_cases.py hg002   --ref GRCh38.fa --truth TRUTH.vcf.gz
    uv run --with pysam python build_real_cases.py stutter --cohort DIR
    uv run --with pysam python build_real_cases.py prev    --ref GRCh38.fa --truth TR.vcf.gz \
        --truth-v421 V421.vcf.gz
    uv run --with pysam python build_real_cases.py tomato  --sites TOMATO_SITES.tsv --counts TOMATO_COUNTS.tsv

Each reads `catalogue/<dataset>_sites.tsv` (the sites chosen by hand, with why) and writes
`catalogue/<dataset>_cases.tsv` and `catalogue/<dataset>_expected.tsv`:

- **issue1**: the reporter's simulated truth (`truth.vcf`, phased), both samples of each case.
- **hg002**: GIAB HG002 tandem-repeat truth v1.0.1 (phased per record). A site's window is widened
  until no truth record lies within 25 bases outside it, so that the scorer's assumption (the
  truth is the reference just outside the window) holds.
- **prev**: the sites the earlier STR-edge reviews name, against GIAB's tandem-repeat truth or, for
  the one outside the tandem-repeat regions, v4.2.1; a site whose truth a review found wrong or
  suspect is written AMBIGUOUS.
- **stutter**: the simulator's own tables (`segment_alleles.tsv`, `segment_genotypes.tsv`, and the
  bundle tables): each sample's two window sequences, all 50 samples.
- **tomato**: no truth. The expected answer is the stutter-aware read-bases check
  (lib/stutter.py) on each accession's spanning-read counts (`--counts`, from find_sites.py
  --counts-out over all the tomato windows, which also give the stutter rates); `--sites` is the
  find_sites.py --all output, for the windows. An accession whose reads fit stutter and a second
  haplotype alike is written AMBIGUOUS and scored apart; one with too few reads is left out.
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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dataset", choices=["issue1", "hg002", "stutter", "tomato", "prev"])
    ap.add_argument("--truth-v421", help="prev: GIAB v4.2.1 HG002 small-variant truth")
    ap.add_argument("--download")
    ap.add_argument("--ref")
    ap.add_argument("--truth")
    ap.add_argument("--cohort")
    ap.add_argument("--sites")
    ap.add_argument("--counts", help="tomato: find_sites.py --counts-out over the tomato windows")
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
    elif args.dataset == "prev":
        cases, expected = [], []
        for site in sites:
            path = args.truth if site["truth"] == "tr" else args.truth_v421
            c, e = from_truth_vcf(path, args.ref, [site], "prev_str_edge", ["HG002"])
            if site["status"] != "ok":
                e = [(case, smp, "AMBIGUOUS", "AMBIGUOUS") for case, smp, _h1, _h2 in e]
            cases += c
            expected += e
        write("prev", cases, expected, ["truth", "status", "source", "shape", "note",
                                        "scan_start", "scan_end"])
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
        # Stutter-aware (lib/stutter.py): the rates come from every window of the scan, the
        # genotypes from each accession's spanning-read counts at the site's window.
        import stutter
        counts = stutter.read_counts(args.counts)
        rates = stutter.estimate_rates(counts.values())
        with open(os.path.join(CAT, "tomato_stutter_rates.tsv"), "w") as fh:
            fh.write("period\tunits\tstep\tstutter_reads\tparent_reads\trate\n")
            for row in rates.rows():
                fh.write("\t".join(f"{x:.4f}" if isinstance(x, float) else str(x) for x in row)
                         + "\n")
        windows = {}
        with open(args.sites) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                windows[r["name"]] = r
        cases, expected = [], []
        for site in sites:
            w = windows[site["unit"]]
            per = counts[site["unit"]]
            tally = {"hom": 0, "het": 0, "ambiguous": 0, "unscored": 0}
            known = set()
            stutter_seen = 0
            for smp in sorted(per):
                kind, pair, cls = stutter.genotype(per[smp], rates)
                tally[kind] += 1
                known.update(s for s, (v, _p) in cls.items() if v in ("haplotype", "ambiguous"))
                stutter_seen += sum(1 for v, _p in cls.values() if v == "stutter")
                if kind in ("hom", "het"):
                    expected.append((site["case"], smp, *pair))
                elif kind == "ambiguous":
                    expected.append((site["case"], smp, "AMBIGUOUS", "AMBIGUOUS"))
            for h in sorted(known):
                expected.append((site["case"], "*", h, h))
            c = dict(site)
            c.update(category="tomato", chrom=w["chrom"], start=w["start"], end=w["end"],
                     haplotypes=len(known), scored_samples=tally["hom"] + tally["het"],
                     ambiguous_samples=tally["ambiguous"], stutter_sequences=stutter_seen,
                     scan_start=w["start"], scan_end=w["end"])
            cases.append(c)
        write("tomato", cases, expected, ["shape", "note", "haplotypes", "scored_samples",
                                          "ambiguous_samples", "stutter_sequences",
                                          "scan_start", "scan_end"])


if __name__ == "__main__":
    sys.exit(main())
