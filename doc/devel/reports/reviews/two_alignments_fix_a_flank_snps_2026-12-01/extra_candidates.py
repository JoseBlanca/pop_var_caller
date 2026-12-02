"""How many candidates the sketched flank rule would add, from inspect-psp dumps of fix A's psps.

    uv run python extra_candidates.py --windows windows.tsv --rows ROWS.tsv [ROWS2.tsv ...]

Per STR window and sample, as fix A's candidate step reads the psp:

- **candidates now**: complete window sequences with at least 2 reads and a tenth of the
  sample's complete reads;
- **flank sequences** on each side: the window's bases before the repeat (`repeat start - window
  start` bases from the left edge) or after it, read from complete reads and from the partial
  reads that held that side and reached the repeat;
- **a new flank**: a flank sequence other than the reference's shown by at least 2 reads and a
  tenth of the reads showing that side, that no current candidate carries.

The rule would pair each new flank with the repeat of each current candidate (the sample's
complete reads' repeat lengths), so it adds `new flanks x candidates now` candidates (at least one
per new flank where the sample has no candidate). Prints the totals and per locus-sample means.
"""

import argparse
import collections


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--windows", required=True)
    ap.add_argument("--rows", nargs="+", required=True)
    args = ap.parse_args()
    win = {}
    for line in open(args.windows):
        c, ws, we, rs, re_ = line.split()[:5]
        win[(c, int(ws), int(we))] = (int(rs) - int(ws), int(we) - int(re_))
    obs = collections.defaultdict(list)
    for p in args.rows:
        sample = None
        for line in open(p):
            if line.startswith("#sample="):
                sample = line.strip().split("=", 1)[1]
                continue
            if line.startswith("#") or line.startswith("contig\t"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[13] == "" and f[14] == "":
                continue
            key = (f[0], int(f[1]) - 1, int(f[2]))
            if key not in win:
                continue
            length = int(f[2]) - int(f[1]) + 1
            held = ""
            if f[14] == "partial":
                runs = [tuple(map(int, r.split("-"))) for r in f[15].split(",") if r]
                if runs and runs[0][0] == 0:
                    held = "left"
                elif runs and runs[-1][1] == length:
                    held = "right"
            obs[(sample, key)].append((f[13], f[14], int(f[17] or 0), held, f[7]))
    n_ls = n_with = new_total = add_total = cand_total = 0
    for (sample, key), rows in obs.items():
        lf, rf = win[key]
        ref = rows[0][4]
        comp = [(b, n) for b, w, n, h, _ in rows if w == "complete"]
        ncomp = sum(n for _, n in comp)
        seqs = collections.Counter()
        for b, n in comp:
            seqs[b] += n
        cands = [b for b, n in seqs.items() if n >= 2 and n >= 0.1 * ncomp]
        n_ls += 1
        cand_total += len(cands)
        added = 0
        for side, flen in (("left", lf), ("right", rf)):
            if not flen:
                continue
            cut = (lambda b: b[:flen]) if side == "left" else (lambda b: b[len(b) - flen:])
            refsig = cut(ref)
            sigs = collections.Counter()
            for b, w, n, h, _ in rows:
                if w == "complete" or (h == side and len(b) > flen):
                    sigs[cut(b)] += n
            total = sum(sigs.values())
            have = {cut(b) for b in cands} | {refsig}
            new = [s for s, n in sigs.items() if n >= 2 and n >= 0.1 * total and s not in have]
            new_total += len(new)
            added += len(new) * max(1, len(cands))
        add_total += added
        n_with += added > 0
    print(f"locus_samples\t{n_ls}\tcandidates_now\t{cand_total}\tmean_now\t{cand_total / max(1, n_ls):.3f}")
    print(f"new_flanks\t{new_total}\tadded_candidates\t{add_total}\tmean_added\t{add_total / max(1, n_ls):.4f}"
          f"\tlocus_samples_with_any\t{n_with}")


if __name__ == "__main__":
    main()
