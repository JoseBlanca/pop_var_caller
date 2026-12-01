"""Where the tomato flank changes A had as candidates are lost, from an --explain-loci table.

    uv run python tomato_where_lost.py SITE_READS.tsv EXPLAIN.tsv OUT.tsv

SITE_READS is the flank-SNP report's `site_reads.py` output (main against A); EXPLAIN is
`call-from-psps --explain-loci` over the windows of the candidate loci (`tomato_lost_loci.py`).
For every locus-sample of a candidate locus (SNPs and 1-2 base indels main calls, A not, some
accession's reads meeting the candidate bar), reads the window's explain rows and says:

- the record's outcome (`written`, `dropped_by_paralog_filter`, ...);
- whether a kept candidate carries the change (the window's flank bases equal the change's flank
  signature; `unknown` where the comparison stretch is wider than the window);
- the accession's genotype, and whether a called allele carries the change;
- the accession's reads (the explain's crossing-read rows) that show the change, and all of them;
- the genotype's likelihood gap: the best genotype holding the change against the called one
  (natural log), where the change is a candidate.

Prints the counts per locus-sample and per locus; writes one row per locus-sample.
"""

import collections
import sys

CLASSES = {"snp", "junction", "del1", "del2", "ins1", "ins2"}


def load_explain(path):
    loci = {}
    by_contig = collections.defaultdict(list)
    for line in open(path):
        if line.startswith("#") or line.startswith("contig\t"):
            continue
        f = line.rstrip("\n").split("\t")
        contig, start, end, step, sample, about, value = f[:7]
        fields = f[7] if len(f) > 7 else ""
        key = (contig, int(start), int(end))
        L = loci.get(key)
        if L is None:
            L = loci[key] = {"cands": {}, "gt": {}, "reads": collections.defaultdict(list),
                             "lik": collections.defaultdict(dict), "outcome": None, "site": None}
            by_contig[contig].append(key)
        if step == "allele" and value.startswith("kept_as_candidate_"):
            L["cands"][int(value.rsplit("_", 1)[1])] = about
        elif step == "genotype":
            L["gt"][sample] = value
        elif step == "reads":
            L["reads"][sample].append((about, int(value)))
        elif step == "likelihood":
            L["lik"][sample][about] = float(value)
        elif step == "outcome":
            L["outcome"] = value
        elif step == "site":
            L["site"] = value
    return loci, by_contig


def main():
    site_reads, explain, out_path = sys.argv[1:4]
    loci, by_contig = load_explain(explain)
    with open(site_reads) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        rows = [dict(zip(head, l.rstrip("\n").split("\t"))) for l in fh]
    rows = [r for r in rows if r["class"] in CLASSES and r["who"] == "main_only"]
    groups = collections.defaultdict(list)
    for r in rows:
        groups[(r["contig"], r["win_start"], r["side"], r["sig"])].append(r)
    keep = {k for k, rr in groups.items()
            if not all(r["complete"] == "." for r in rr)
            and any(r["bar"] == "yes" or r.get("cohort_bar") == "yes" for r in rr)}
    out = open(out_path, "w")
    cols = ["contig", "win_start", "win_end", "side", "sig", "ref_sig", "class", "sample", "outcome",
            "candidate_carries", "gt", "called_carries", "reads_carrying", "reads_all", "lik_gap",
            "aln_carriers", "aln_cross", "aln_q20", "main_records", "a_records"]
    out.write("\t".join(cols) + "\n")
    per_ls = collections.Counter()
    per_locus = {}
    for key in sorted(keep):
        for r in groups[key]:
            ws, we = int(r["win_start"]), int(r["win_end"])
            L = loci.get((r["contig"], ws + 1, we))
            if L is None:
                cand = [k for k in by_contig[r["contig"]] if k[1] <= we and k[2] >= ws + 1]
                L = loci[cand[0]] if cand else None
            sig, side = r["sig"], r["side"]
            ss, se = int(r["stretch_start"]), int(r["stretch_end"])
            if L is None:
                verdict = dict(outcome="no locus")
                carries = None
            else:
                exact = (ss == ws) if side == "left" else (se == we)
                def carries(bases):
                    if not exact:
                        return None
                    return bases.startswith(sig) if side == "left" else bases.endswith(sig)
            row = {c: r.get(c, "") for c in cols}
            row["outcome"] = L["outcome"] if L else "no locus"
            if L:
                cc = [carries(b) for b in L["cands"].values()]
                row["candidate_carries"] = "unknown" if any(c is None for c in cc) else ("yes" if any(cc) else "no")
                gt = L["gt"].get(r["sample"], "absent")
                row["gt"] = gt
                ids = [int(a) for a in gt.replace("|", "/").split("/") if a.isdigit()]
                called = [carries(L["cands"][i]) for i in ids if i in L["cands"]]
                row["called_carries"] = "unknown" if any(c is None for c in called) else ("yes" if any(called) else "no")
                rd = L["reads"].get(r["sample"], [])
                car = [carries(b) for b, _ in rd]
                row["reads_all"] = sum(n for _, n in rd)
                row["reads_carrying"] = "unknown" if any(c is None for c in car) else sum(n for (b, n), c in zip(rd, car) if c)
                lik = L["lik"].get(r["sample"], {})
                if lik and row["candidate_carries"] == "yes" and gt in lik:
                    best_carrier = max((v for g, v in lik.items()
                                        if any(carries(L["cands"][int(a)]) for a in g.replace("|", "/").split("/")
                                               if a.isdigit() and int(a) in L["cands"])), default=None)
                    row["lik_gap"] = f"{lik[gt] - best_carrier:.2f}" if best_carrier is not None else "."
                else:
                    row["lik_gap"] = "."
            out.write("\t".join(str(row.get(c, "")) for c in cols) + "\n")
            stage = (row["outcome"] if row["outcome"] != "written" else
                     "written: no candidate carries it" if row.get("candidate_carries") == "no" else
                     "written: carrier candidate unknown (stretch wider)" if row.get("candidate_carries") == "unknown" else
                     "written: accession called with it" if row.get("called_carries") == "yes" else
                     "written: accession missing" if row.get("gt") in ("./.", "absent", ".") else
                     "written: accession called without it")
            per_ls[stage] += 1
            per_locus.setdefault(key, collections.Counter())[stage] += 1
    print("locus-samples", sum(per_ls.values()))
    for k, n in per_ls.most_common():
        print(f"  {k}\t{n}")
    first = collections.Counter(max(c, key=c.get) for c in per_locus.values())
    print("loci", len(per_locus), "(by their commonest locus-sample stage)")
    for k, n in first.most_common():
        print(f"  {k}\t{n}")


if __name__ == "__main__":
    main()
