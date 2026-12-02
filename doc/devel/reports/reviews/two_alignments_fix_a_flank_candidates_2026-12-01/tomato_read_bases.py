"""Each read's bases over a stretch of the tomato reference, for the accessions named.

    uv run --with pysam python tomato_read_bases.py CONTIG START END SAMPLE [SAMPLE...]

START and END are 1-based and inclusive. Reads with MAPQ >= 20, not duplicate, secondary or
supplementary. Prints the reference, then each read's bases aligned to it ('-' for a deletion,
lower case for bases below Phred 20, '[+XY]' after a base for an insertion, ' ' where the read does
not reach), grouped and counted per accession.
"""

import collections
import glob
import sys

import pysam

REF = "/Users/jose/genomes/s_lycopersicum/4.00/S_lycopersicum_chromosomes.4.00.fa"
CRAMS = "/Users/jose/devel/pop_var_caller/benchmarks/tomato1/crams/*.bench.cram"


def main():
    contig, start, end = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    wanted = set(sys.argv[4:])
    fa = pysam.FastaFile(REF)
    ref = fa.fetch(contig, start - 1, end)
    print(f"{'reference':>24} {ref}")
    for path in sorted(glob.glob(CRAMS)):
        af = pysam.AlignmentFile(path, reference_filename=REF)
        groups = {rg["ID"]: rg["SM"] for rg in af.header.to_dict().get("RG", [])}
        if not wanted & set(groups.values()):
            continue
        shown = collections.defaultdict(collections.Counter)
        for read in af.fetch(contig, start - 1, end):
            if read.mapping_quality < 20 or read.is_duplicate or read.is_secondary or read.is_supplementary:
                continue
            sm = groups.get(read.get_tag("RG"), "?") if read.has_tag("RG") else "?"
            if sm not in wanted:
                continue
            cells = [" "] * len(ref)
            pairs = read.get_aligned_pairs()
            seq, qual = read.query_sequence, read.query_qualities
            last = None
            for qpos, rpos in pairs:
                if rpos is None:
                    if last is not None and qpos is not None:
                        cells[last] += "[+" + seq[qpos] + "]"
                    continue
                if not (start - 1 <= rpos < end):
                    last = None
                    continue
                i = rpos - (start - 1)
                last = i
                if qpos is None:
                    cells[i] = "-"
                else:
                    b = seq[qpos]
                    cells[i] = b if qual[qpos] >= 20 else b.lower()
            shown[sm]["".join(cells).replace("]][+", "")] += 1
        for sm in sorted(shown):
            for row, n in shown[sm].most_common():
                print(f"{sm:>20} x{n:<3} {row}")


if __name__ == "__main__":
    main()
