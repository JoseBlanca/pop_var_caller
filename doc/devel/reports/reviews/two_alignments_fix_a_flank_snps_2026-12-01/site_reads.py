"""Reads behind each flank site of `flank_sites.py`: what fix A's psp holds, and what the alignments show.

    uv run --with pysam python site_reads.py --sites sites.tsv --rows ROWS.tsv [ROWS2.tsv ...] \
        --ref REF.fa --aln SAMPLE=PATH [SAMPLE=PATH ...] --out site_reads.tsv

`--rows` are inspect-psp dumps of A's psps over the sites' windows; a file's `#sample=` line names
its sample. For each site (window, sample, side, signature):

- **from A's psp** (what A's candidate step saw): the reads crossing the window whole
  (`complete`), how many of them show the signature on that side (`complete_carriers`), the most
  that any one complete window sequence has (`best_seq_carriers`: a candidate needs two of these
  and a tenth of `complete`), the partial reads that held the site's flank (their witnessed positions start at the window's first base, or end at its last) (`partial_side`) and how
  many of those show the signature (`partial_carriers`, judged on the bases they reached). A read
  carries the change when its sequence holds the changed flank bases from the change to the repeat
  followed by the repeat's first three reference bases, where the reference places them, give or
  take the sequence's length change over the window (a partial read: exactly there). Psp flank
  bases below Phred 20 were already read as the reference's.
- **from the alignments** (classes `snp` and `junction`, read as a SNP): reads with MAPQ >= 20, not duplicate, secondary or
  supplementary, whose base at the SNP is the alternative (`aln_carriers`), split into those whose
  alignment reaches 5 bases past both window edges (`aln_cross`), those reaching 5 past the SNP's
  edge only (`aln_held`), and the rest (`aln_unanchored`: they start or end between the window's
  edge and the SNP); `aln_q20` and `aln_cross_q20` count the carriers, and the crossing carriers,
  whose base at the SNP has quality 20 or more (A reads a lower one as the reference's).

`bar` says whether some complete sequence of this sample met the candidate bar (2 reads and a
tenth); `cohort_bar` whether some sample's did, which is what makes it a candidate in a cohort.
"""

import argparse
import collections

import pysam

ANCHOR = 5


def read_rows(paths):
    rows = collections.defaultdict(list)  # (sample, contig, start, end) -> [(bases, witness, n, held, positions)]
    for p in paths:
        sample = None
        for line in open(p):
            if line.startswith("#sample="):
                sample = line.strip().split("=", 1)[1]
                continue
            if line.startswith("#") or line.startswith("contig\t"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[3] not in ("repeat_tract", "repeat_bundle") or f[13] == "" and f[14] == "":
                continue
            length = int(f[2]) - int(f[1]) + 1
            held = ""
            if f[14] == "partial":
                runs = [tuple(map(int, r.split("-"))) for r in f[15].split(",") if r]
                if runs and runs[0][0] == 0:
                    held = "left"
                elif runs and runs[-1][1] == length:
                    held = "right"
            rows[(sample, f[0], int(f[1]) - 1, int(f[2]))].append((f[13], f[14], int(f[17] or 0), held, f[15]))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sites", required=True)
    ap.add_argument("--rows", nargs="+", required=True)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--aln", nargs="*", default=[])
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    rows = read_rows(args.rows)
    samples_at = collections.defaultdict(list)
    for (smp, c, s, e) in rows:
        samples_at[(c, s, e)].append(smp)
    fa = pysam.FastaFile(args.ref)
    alns = dict(a.split("=", 1) for a in args.aln)
    opened = {}
    out = open(args.out, "w")
    with open(args.sites) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        out.write("\t".join(hdr + ["complete", "complete_carriers", "best_seq_carriers", "bar",
                                   "partial_side", "partial_carriers", "aln_carriers", "aln_cross",
                                   "aln_held", "aln_unanchored", "aln_q20", "aln_cross_q20", "cohort_bar"]) + "\n")
        for line in fh:
            f = dict(zip(hdr, line.rstrip("\n").split("\t")))
            c, ws, we = f["contig"], int(f["win_start"]), int(f["win_end"])
            s, e = int(f["stretch_start"]), int(f["stretch_end"])
            side, sig, refsig = f["side"], f["sig"], f["ref_sig"]
            # The signature over the window alone: the psp's sequences start at the window's edge.
            # Where the stretch reaches past the window (a record of either set starts before it or
            # ends after it), the window's part is the signature's bases nearest the repeat.
            rs, re_ = int(f["rep_start"]), int(f["rep_end"])
            if side == "left":
                sig, refsig = sig[len(sig) - (rs - ws):], refsig[len(refsig) - (rs - ws):]
            else:
                sig, refsig = sig[:we - re_], refsig[:we - re_]
            ok = sig != refsig
            obs = rows.get((f["sample"], c, ws, we), [])
            comp = compc = best = part = partc = 0
            cohort_bar = "no" if ok else "."
            if ok:
                # A carrier shows the change and the flank bases between it and the repeat, then
                # the repeat's first three reference bases (left side; mirrored on the right).
                # Looked for where the reference places it, give or take the sequence's length
                # change, so a sequence that holds another change farther out (an insertion the
                # delimiter placed at the window's edge) still counts.
                if side == "left":
                    k = next(i for i, (x, y) in enumerate(zip(sig, refsig)) if x != y)
                    core = sig[k:] + fa.fetch(c, rs, rs + 3).upper()
                else:
                    k = max(i for i, (x, y) in enumerate(zip(sig, refsig)) if x != y)
                    core = fa.fetch(c, re_ - 3, re_).upper() + sig[:k + 1]
                n_sig = len(sig)

                reflen = we - ws

                def carries(bases, complete=True):
                    # The core where the reference places it, shifted by no more than the
                    # sequence's length change over the window (an insertion or deletion the
                    # delimiter placed between the window's edge and the change); a partial
                    # read's length says nothing, so it gets no shift.
                    slack = abs(len(bases) - reflen) if complete else 0
                    if side == "left":
                        lo, hi = k - slack, k + slack
                        return any(bases[i:i + len(core)] == core for i in range(max(0, lo), hi + 1))
                    end0 = len(bases) - (n_sig - 1 - k)
                    return any(bases[max(0, j - len(core)):j] == core and j - len(core) >= 0
                               for j in range(end0 - slack, end0 + slack + 1))

                def tally(obs):
                    # Rows are per read group: a sequence's reads are summed over its rows.
                    comp = part = partc = 0
                    seqs = collections.Counter()
                    for bases, wit, n, held, _ in obs:
                        if wit == "complete":
                            comp += n
                            if carries(bases):
                                seqs[bases] += n
                        elif held == side:
                            part += n
                            edge = bases.startswith(sig) if side == "left" else bases.endswith(sig)
                            if carries(bases, complete=False) or (len(bases) >= len(sig) and edge):
                                partc += n
                    best = max(seqs.values(), default=0)
                    return comp, sum(seqs.values()), best, part, partc

                comp, compc, best, part, partc = tally(obs)
                # Any sample's sequence carrying it at the bar makes it a candidate for the cohort.
                for other in samples_at[(c, ws, we)]:
                    o_comp, _, o_best, _, _ = tally(rows[(other, c, ws, we)])
                    if o_best >= 2 and o_best >= 0.1 * o_comp:
                        cohort_bar = "yes"
                        break
            bar = "yes" if best >= 2 and best >= 0.1 * comp else "no"
            ac = cross = held_n = unanch = q20 = cross20 = "."
            if f["class"] in ("snp", "junction") and ok and f["sample"] in alns:
                k = next(i for i, (x, y) in enumerate(zip(sig, refsig)) if x != y)
                pos = (rs - len(sig) + k) if side == "left" else (re_ + k)
                alt = sig[k]
                path = alns[f["sample"]]
                if path not in opened:
                    opened[path] = pysam.AlignmentFile(path, reference_filename=args.ref)
                af = opened[path]
                ac = cross = held_n = unanch = q20 = cross20 = 0
                for col in af.pileup(c, pos, pos + 1, truncate=True, stepper="nofilter",
                                     ignore_overlaps=False, min_base_quality=0, max_depth=100000):
                    for pr in col.pileups:
                        r = pr.alignment
                        if (r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped
                                or r.mapping_quality < 20 or pr.is_del or pr.is_refskip):
                            continue
                        if r.query_sequence[pr.query_position].upper() != alt:
                            continue
                        ac += 1
                        good = r.query_qualities[pr.query_position] >= 20
                        q20 += good
                        lo, hi = r.reference_start, r.reference_end
                        if lo <= ws - ANCHOR and hi >= we + ANCHOR:
                            cross += 1
                            cross20 += good
                        elif (side == "left" and lo <= ws - ANCHOR) or (side == "right" and hi >= we + ANCHOR):
                            held_n += 1
                        else:
                            unanch += 1
            vals = [comp, compc, best, bar, part, partc] if ok else [".", ".", ".", ".", ".", "."]
            out.write(line.rstrip("\n") + "\t" + "\t".join(map(str, vals + [ac, cross, held_n, unanch, q20, cross20, cohort_bar])) + "\n")


if __name__ == "__main__":
    main()
