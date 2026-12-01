"""How many records the duplication filter would tag under different rates, and of which verdict.

    uv run --with numpy python tag_by_prior.py --calls CALLS.vcf.gz [--classified C.tsv] \
        [--label L] [--rates 1e-4,1e-3,1e-2] [--target 0.01]

Every scheme turns each record's PARALOG_LR into a posterior and applies pvc's cut (the longest run
of the highest posteriors whose mean 1 - posterior is at or below the target):

- `pvc`          pvc's windowed rule as it runs (re-implemented; checked against PARALOG_POST);
- `solved`       the same rule with each bin's rate solved exactly instead of by the EM that stops
                 when the rate moves by less than 1e-7;
- `fixed=R`      one rate R for every record, no windows;
- `solved_floor=R`  `solved`, with the anchor the bins are pulled toward never below R.

With --classified (classify_calls.py's output), tagged records are split by verdict: the false
variants and wrong genotypes and true calls inside GIAB's confident regions; `other` is everything
the classifier did not score (outside the confident regions, or homozygous-reference records).
"""

import argparse
import csv

import numpy as np

import prior_model as pm


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--calls", required=True)
    ap.add_argument("--classified")
    ap.add_argument("--label", default="")
    ap.add_argument("--rates", default="1e-4,1e-3,1e-2")
    ap.add_argument("--floors", default="1e-3")
    ap.add_argument("--target", type=float, default=0.01)
    ap.add_argument("--show-above", type=float, default=None,
                    help="also list records whose posterior under any scheme reaches this")
    args = ap.parse_args()

    recs, header = pm.read_records(args.calls)
    lrs = np.array([r[2] for r in recs])
    verdict = {}
    if args.classified:
        with open(args.classified) as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                verdict[(row["chrom"], int(row["pos"]))] = row["verdict"]
    kinds = [verdict.get((r[0], r[1]), "other") for r in recs]

    pi, _rounds, _conv = pm.global_rate_em(lrs)
    schemes = []
    post, rate, pulled = pm.windowed(recs, pi)
    written = np.array([r[3] for r in recs])
    match = int(np.sum(np.abs(np.round(post, 6) - written) <= 1.5e-6))
    schemes.append(("pvc", post, f"pi={pi:.3g} pull_to={pulled:.3g} "
                    f"bin rates {np.nanmin(rate):.3g}..{np.nanmax(rate):.3g}; "
                    f"reproduces {match}/{len(recs)} written PARALOG_POST"))
    exact = pm.global_rate_solved(lrs)
    post_s, rate_s, pulled_s = pm.windowed(recs, exact, solved=True)
    schemes.append(("solved", post_s, f"pi={exact:.3g} pull_to={pulled_s:.3g} "
                    f"bin rates {np.nanmin(rate_s):.3g}..{np.nanmax(rate_s):.3g}"))
    for f in [float(x) for x in args.floors.split(",") if x]:
        first = pm.windowed(recs, max(exact, f), solved=True)[2]
        anchor = max(first, f)
        p, r, _ = pm.windowed(recs, exact, solved=True, fixed_anchor=anchor)
        schemes.append((f"solved_floor={f:g}", p, f"anchor={anchor:.3g} "
                        f"bin rates {np.nanmin(r):.3g}..{np.nanmax(r):.3g}"))
    for rt in [float(x) for x in args.rates.split(",") if x]:
        schemes.append((f"fixed={rt:g}", pm.fixed_prior_posteriors(recs, rt), ""))

    order = ["false_variant", "wrong_genotype", "true", "other"]
    totals = {k: kinds.count(k) for k in order}
    print(f"# {args.label} {len(recs)} scored records; {header}")
    print("# records by verdict: " + ", ".join(f"{k} {totals[k]}" for k in order))
    print("label\tscheme\tcut\ttagged\t" + "\t".join(f"tagged_{k}" for k in order)
          + "\tpost>=0.5\tnote")
    for name, p, note in schemes:
        cut = pm.posterior_cut(p, args.target)
        tagged = np.zeros(len(recs), bool) if cut is None else (p >= cut)
        by = {k: int(sum(1 for t, kk in zip(tagged, kinds) if t and kk == k)) for k in order}
        cut_s = "none" if cut is None else f"{cut:.4g}"
        print(f"{args.label}\t{name}\t{cut_s}\t{int(tagged.sum())}\t"
              + "\t".join(str(by[k]) for k in order)
              + f"\t{int(np.sum(p >= 0.5))}\t{note}")
    if args.show_above is not None:
        print("# records reaching the posterior under some scheme")
        print("chrom\tpos\tlr\tverdict\t" + "\t".join(n for n, _p, _ in schemes))
        for i, r in enumerate(recs):
            ps = [p[i] for _n, p, _ in schemes]
            if max(ps) >= args.show_above:
                print(f"{r[0]}\t{r[1]}\t{r[2]:.3f}\t{kinds[i]}\t"
                      + "\t".join(f"{x:.3g}" for x in ps))


if __name__ == "__main__":
    main()
