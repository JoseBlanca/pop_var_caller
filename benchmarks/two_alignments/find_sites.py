"""Find windows where the reads of one haplotype were aligned in more than one way.

    uv run --with pysam python find_sites.py --ref REF.fa --windows WINDOWS.bed \
        --alignments A.bam [B.cram ...] --out SITES.tsv [--all]

WINDOWS.bed: chrom, start, end (0-based, half-open), and an optional name. Every window's reads
are analysed as `lib/readbases.py` describes: observed haplotypes from the spanning reads, partial
reads assigned to the one haplotype their bases fit, and each read judged written the usual way
or another way.

Output, one row per (window, observed haplotype); without --all only the haplotypes some of whose
reads were written another way:

    chrom start end name haplotype_bases is_reference usual_description
    span_usual span_other partial_usual cut_short partial_other samples
    partial_other_descriptions samples_written_other_ways

`span_other` lists each other description of spanning reads with its read count
(`desc=n|desc=n`); the three partial columns count partial reads, and
`partial_other_descriptions` gives the commonest descriptions of the partial reads written another
way (over the stretch each covers). `samples` lists the samples whose
reads carry the haplotype, with their read counts.
"""

import argparse
import os
import sys
from collections import defaultdict

import pysam

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "lib"))
import readbases  # noqa: E402

COLUMNS = ["chrom", "start", "end", "name", "haplotype_bases", "is_reference",
           "usual_description", "span_usual", "span_other", "partial_usual", "cut_short",
           "partial_other", "samples", "partial_other_descriptions", "samples_written_other_ways"]


def read_windows(path):
    out = []
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track")):
                continue
            f = line.rstrip("\n").split("\t")
            name = f[3] if len(f) > 3 else f"{f[0]}:{int(f[1]) + 1}-{f[2]}"
            out.append((f[0], int(f[1]), int(f[2]), name))
    return out


def sample_lookup(bam):
    rg_to_sm = {}
    for rg in bam.header.to_dict().get("RG", []):
        rg_to_sm[rg["ID"]] = rg.get("SM", rg["ID"])
    only = next(iter(rg_to_sm.values())) if len(set(rg_to_sm.values())) == 1 else None

    def of(read):
        if only is not None:
            return only
        try:
            return rg_to_sm.get(read.get_tag("RG"), "?")
        except KeyError:
            return "?"
    return of


def written_other_ways(h):
    """Reads of the haplotype written with another description (cut-short reads not counted)."""
    return sum(h["span_other"].values()) + h["partial_other"]


def analyse_windows(ref, windows, alignments, min_reads=2):
    """{window index: (reads, {haplotype bases: analysis})}."""
    fasta = pysam.FastaFile(ref)
    reads = defaultdict(list)
    for path in alignments:
        bam = pysam.AlignmentFile(path, reference_filename=ref)
        of = sample_lookup(bam)
        contigs = set(bam.references)
        for i, (c, s, e, _n) in enumerate(windows):
            if c in contigs:
                reads[i].extend(readbases.window_reads(bam, fasta, c, s, e, of))
    out = {}
    for i, (c, s, e, _n) in enumerate(windows):
        refseq = fasta.fetch(c, s, e).upper()
        fs = max(0, s - 400)
        flank = fasta.fetch(c, fs, e + 400).upper()
        out[i] = (reads.get(i, []),
                  readbases.analyse(reads.get(i, []), refseq, flank, fs, min_reads))
    return out


def rows_of(window, haps, everything):
    c, s, e, n = window
    rows = []
    for b, h in sorted(haps.items(), key=lambda kv: -(kv[1]["span_usual"])):
        if not everything and written_other_ways(h) == 0:
            continue
        rows.append([c, str(s), str(e), n, b, "yes" if h["is_reference"] else "no", h["usual"],
                     str(h["span_usual"]),
                     "|".join(f"{d}={k}" for d, k in h["span_other"].most_common()) or "-",
                     str(h["partial_usual"]), str(h["cut_short"]), str(h["partial_other"]),
                     ",".join(f"{smp}:{k}" for smp, k in h["samples"].most_common()),
                     "|".join(f"{d}={k}" for d, k in h["partial_other_desc"].most_common(5)) or "-",
                     ",".join(f"{smp}:{k}" for smp, k in h["other_samples"].most_common()) or "-"])
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True)
    ap.add_argument("--windows", required=True)
    ap.add_argument("--alignments", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--all", action="store_true", help="every observed haplotype")
    ap.add_argument("--min-reads", type=int, default=2)
    ap.add_argument("--counts-out", help="every bases string of every sample's spanning reads, "
                    "with its read count (window, sample, reads, bases): the input of the "
                    "stutter-aware check, stutter.py")
    args = ap.parse_args()
    windows = read_windows(args.windows)
    result = analyse_windows(args.ref, windows, args.alignments, args.min_reads)
    if args.counts_out:
        from collections import Counter
        with open(args.counts_out, "w") as fh:
            fh.write("window\tsample\treads\tbases\n")
            for i, (_c, _s, _e, n) in enumerate(windows):
                counts = Counter((r.sample, r.bases) for r in result[i][0] if r.kind == "span")
                for (smp, b), k in sorted(counts.items()):
                    fh.write(f"{n}\t{smp}\t{k}\t{b}\n")
    rows = []
    for i, w in enumerate(windows):
        rows.extend(rows_of(w, result[i][1], args.all))
    with open(args.out, "w") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    flagged = {i for i in result if any(written_other_ways(h) for h in result[i][1].values())}
    print(f"windows {len(windows)}; with a haplotype written more than one way {len(flagged)}",
          file=sys.stderr)


if __name__ == "__main__":
    sys.exit(main())
