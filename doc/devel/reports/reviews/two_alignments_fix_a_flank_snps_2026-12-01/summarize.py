"""Tables for the report from `site_reads.py` output.

    uv run python summarize.py LABEL=site_reads.tsv [LABEL=...]

Only SNPs and 1-2 base indels (`snp`, `junction`, `del1`, `del2`, `ins1`, `ins2`) are counted. For each
label: sites main calls and A does not (`main_only`) and the reverse (`a_only`), by truth
(`true`/`false`; `.` where the stretch is not inside one truth region, or there is no truth), and
the lost sites by why A's candidate step did not offer them:

- `psp n/a`: the stretch reaches past the window, so A's sequences cannot be read for it;
- `<2 complete`: fewer than two reads crossing the window show the change;
  `of which partial carry`: at least one partial read that held that flank shows it;
  `of which masked`: SNPs that two or more crossing reads show in the alignments but fewer than
  two at base quality 20 or more (A reads a flank base below 20 as the reference's);
- `split`: two or more complete reads show it but no one window sequence meets the bar
  (2 reads and a tenth of the complete reads);
- `candidate`: some window sequence carrying it met the bar, so A offered it and did not call it.

`another sample brings it`: the sample's own reads miss the bar but another sample's
sequence carrying the change meets it, so the cohort has it as a candidate (tomato).

`flank rule would offer`: of the lost sites not already offered, those whose change is shown by
at least 2 reads (complete, or partial having held that flank) and a tenth of the reads showing
that flank — the sketched rule's bar. Also printed by class.
"""

import collections
import sys

CLASSES = {"snp", "junction", "del1", "del2", "ins1", "ins2"}


def main():
    for arg in sys.argv[1:]:
        label, path = arg.split("=", 1)
        rows = []
        with open(path) as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            for line in fh:
                rows.append(dict(zip(hdr, line.rstrip("\n").split("\t"))))
        rows = [r for r in rows if r["class"] in CLASSES]
        cnt = collections.Counter((r["who"], r["truth"]) for r in rows)
        loci = collections.Counter((r["who"], r["truth"]) for r in
                                   {(r["who"], r["truth"], r["contig"], r["win_start"], r["side"], r["sig"]): r
                                    for r in rows}.values())
        print(f"## {label}")
        for who in ("main_only", "a_only"):
            print(f"{who}\ttrue {cnt[(who, 'true')]}\tfalse {cnt[(who, 'false')]}\tunknown {cnt[(who, '.')]}"
                  f"\t(distinct loci: true {loci[(who, 'true')]} false {loci[(who, 'false')]} unknown {loci[(who, '.')]})")
        for who in ("main_only", "a_only"):
            for truth in ("true", "false", "."):
                sel = [r for r in rows if r["who"] == who and r["truth"] == truth]
                why = collections.Counter()
                for r in sel:
                    if r["complete"] != "." and r["bar"] == "no":
                        car = int(r["complete_carriers"]) + int(r["partial_carriers"])
                        tot = int(r["complete"]) + int(r["partial_side"])
                        if car >= 2 and car >= 0.1 * tot:
                            why["flank rule would offer"] += 1
                    if r.get("cohort_bar") == "yes" and r["bar"] == "no":
                        why["another sample brings it"] += 1
                    if r["complete"] == ".":
                        why["psp n/a"] += 1
                    elif int(r["complete_carriers"]) < 2:
                        why["<2 complete"] += 1
                        if int(r["partial_carriers"]) >= 1:
                            why["of which partial carry"] += 1
                        if r.get("aln_cross", ".") not in (".",) and int(r["aln_cross"]) >= 2 \
                                and int(r["aln_cross_q20"]) < 2:
                            why["of which masked"] += 1
                    elif r["bar"] == "no":
                        why["split"] += 1
                    else:
                        why["candidate"] += 1
                if who == "main_only":
                    print(f"why lost\t{truth}\t" + "\t".join(f"{k} {why[k]}" for k in
                          ("<2 complete", "of which partial carry", "of which masked", "split", "candidate", "psp n/a",
                           "flank rule would offer", "another sample brings it")))
        # Per distinct locus (window, side, change), over the samples main calls it in.
        for who in ("main_only", "a_only"):
            groups = collections.defaultdict(list)
            for r in rows:
                if r["who"] == who:
                    groups[(r["contig"], r["win_start"], r["side"], r["sig"], r["truth"])].append(r)
            per = collections.Counter()
            for (_, _, _, _, truth), rr in groups.items():
                if any(r["complete"] == "." for r in rr) and all(r["complete"] == "." for r in rr):
                    per[(truth, "psp n/a")] += 1
                elif any(r["bar"] == "yes" or r.get("cohort_bar") == "yes" for r in rr):
                    per[(truth, "a candidate")] += 1
                else:
                    best = 0
                    for r in rr:
                        if r["complete"] == ".":
                            continue
                        car = int(r["complete_carriers"]) + int(r["partial_carriers"])
                        tot = int(r["complete"]) + int(r["partial_side"])
                        if car >= 2 and car >= 0.1 * tot:
                            best = 1
                    per[(truth, "flank rule would offer" if best else "no sample has 2 reads")] += 1
            print(f"per locus {who}\t" + "\t".join(f"{tr}/{k} {n}" for (tr, k), n in sorted(per.items())))
        cls = collections.Counter((r["who"], r["truth"], r["class"]) for r in rows)
        print("by class\t" + "  ".join(f"{w}/{tr}/{k}:{n}" for (w, tr, k), n in sorted(cls.items())))


if __name__ == "__main__":
    main()
