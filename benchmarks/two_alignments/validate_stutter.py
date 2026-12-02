"""Check the stutter-aware read-bases check against a truth.

    uv run --with pysam python validate_stutter.py --counts COUNTS.tsv --out PREFIX \
        (--cohort STUTTER_COHORT_DIR | --ref REF.fa --truth TRUTH.vcf.gz --sample HG002)

COUNTS.tsv is find_sites.py --counts-out over the truth's windows. The stutter rates are estimated
from the same counts (lib/stutter.py). For every window and sample with two or more spanning reads,
the genotype is read twice — by the stutter-aware rule and by the earlier rule (haplotype = two or
more reads and a tenth of them; heterozygous only with three or more reads each and the smaller a
third) — and compared with the truth.

Writes PREFIX.genotypes.tsv (counts of right / wrong / ambiguous / unscored per rule, and the two
kinds of wrong that matter here: a stutter product taken for a second haplotype, and a real
haplotype taken for stutter), PREFIX.sequences.tsv (every judged sequence's verdict against what it
truly is: a true haplotype, a unit change of one — stutter —, or another error) and PREFIX.rates.tsv.
"""

import argparse
import csv
import os
import sys
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "lib"))
import stutter  # noqa: E402


def old_genotype(counts):
    total = sum(counts.values())
    haps = {s: k for s, k in counts.items() if k >= 2 and k >= 0.1 * total}
    if len(haps) == 1:
        (h, k), = haps.items()
        return ("hom", (h, h)) if k >= 3 else ("unscored", None)
    if len(haps) == 2:
        (a, ka), (b, kb) = sorted(haps.items())
        if min(ka, kb) >= 3 and 3 * min(ka, kb) >= ka + kb:
            return "het", (a, b)
        return "unscored", None
    return ("unscored", None) if not haps else ("ambiguous", None)


def truth_stutter_cohort(cohort):
    alleles, out = {}, defaultdict(dict)
    for kind in ("segment", "bundle"):
        with open(os.path.join(cohort, f"{kind}_alleles.tsv")) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                alleles[(r[kind], r["allele"])] = r["sequence"]
        with open(os.path.join(cohort, f"{kind}_genotypes.tsv")) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                out[r[kind]][r["sample"]] = (alleles[(r[kind], r["first_copy"])],
                                             alleles[(r[kind], r["second_copy"])])
    return out


def truth_vcf(ref, vcf_path, sample, windows):
    import pysam
    import truth
    fa, vcf = pysam.FastaFile(ref), pysam.VariantFile(vcf_path)
    out = defaultdict(dict)
    for name in windows:
        chrom, rng = name.rsplit(":", 1)
        s, e = rng.split("-")
        s, e = int(s) - 1, int(e)
        ws, we, haps = truth.truth_haplotypes(vcf, fa, chrom, s, e, sample)
        if (ws, we) == (s, e):
            out[name][sample] = haps
    return out


def label(seq, true_pair):
    if seq in true_pair:
        return "true haplotype"
    if any(stutter.unit_change(t, seq) for t in true_pair):
        return "unit change of a true haplotype"
    return "other error"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--counts", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--cohort")
    ap.add_argument("--ref")
    ap.add_argument("--truth")
    ap.add_argument("--sample", default="HG002")
    args = ap.parse_args()
    counts = stutter.read_counts(args.counts)
    rates = stutter.estimate_rates(counts.values())
    if args.cohort:
        truth = truth_stutter_cohort(args.cohort)
    else:
        truth = truth_vcf(args.ref, args.truth, args.sample, list(counts))
    gt_tally = defaultdict(Counter)
    seq_tally = Counter()
    for w, per in counts.items():
        for smp, c in per.items():
            t = truth.get(w, {}).get(smp)
            if t is None or sum(c.values()) < 2:
                continue
            t_sorted = tuple(sorted(t))
            for rule, (kind, pair) in (("stutter-aware", stutter.genotype(c, rates)[:2]),
                                       ("earlier", old_genotype(c))):
                if kind in ("ambiguous", "unscored"):
                    gt_tally[rule][kind] += 1
                    continue
                if tuple(sorted(pair)) == t_sorted:
                    gt_tally[rule]["right"] += 1
                    continue
                gt_tally[rule]["wrong"] += 1
                if t[0] == t[1] and kind == "het" and t[0] in pair:
                    other = pair[0] if pair[1] == t[0] else pair[1]
                    if stutter.unit_change(t[0], other):
                        gt_tally[rule]["wrong: stutter taken for a second haplotype"] += 1
                elif t[0] != t[1] and kind == "hom" and pair[0] in t:
                    other = t[0] if t[1] == pair[0] else t[1]
                    if stutter.unit_change(pair[0], other) or stutter.unit_change(other, pair[0]):
                        gt_tally[rule]["wrong: a ±unit haplotype taken for stutter"] += 1
            for seq, (verdict, _p) in stutter.classify(c, rates).items():
                seq_tally[(verdict, label(seq, t))] += 1
    with open(args.out + ".genotypes.tsv", "w") as fh:
        fh.write("rule\toutcome\tsample_windows\n")
        for rule, tally in gt_tally.items():
            for k, v in sorted(tally.items()):
                fh.write(f"{rule}\t{k}\t{v}\n")
    with open(args.out + ".sequences.tsv", "w") as fh:
        fh.write("verdict\ttruth\tsequences\n")
        for (v, l), n in sorted(seq_tally.items()):
            fh.write(f"{v}\t{l}\t{n}\n")
    with open(args.out + ".rates.tsv", "w") as fh:
        fh.write("period\tunits\tstep\tstutter_reads\tparent_reads\trate\n")
        for row in rates.rows():
            fh.write("\t".join(str(x) if not isinstance(x, float) else f"{x:.4f}" for x in row)
                     + "\n")
    print(open(args.out + ".genotypes.tsv").read())
    print(open(args.out + ".sequences.tsv").read())


if __name__ == "__main__":
    sys.exit(main())
