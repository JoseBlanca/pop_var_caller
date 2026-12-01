"""For each VCF: what pvc's prior fit gave (header), this re-implementation's value, and the exact
maximiser of the same objectives. Usage: fit_report.py LABEL=VCF ...

Columns: records scored; pi as written; pi re-implemented (EM rounds); pi exact (binned ratios);
mean of e^ratio (below 1 means the likelihood's maximum is at a rate of 0); pull_to as written and
re-implemented; how many written PARALOG_POST values the re-implementation reproduces to the six
decimals written; the largest posterior under pvc's rule and under exactly solved bin rates.
"""

import math
import sys

import numpy as np

import prior_model as pm


def header_field(header, key):
    for kv in header.split("=", 1)[1].split(";"):
        k, _, v = kv.partition("=")
        if k == key:
            return v
    return None


def main():
    print("label\trecords\tpi_vcf\tpi_reimpl\tem_rounds\tpi_exact\tmean_exp_lr\tpull_vcf\t"
          "pull_reimpl\tpost_match\tmax_post_pvc\tmax_post_solved\tpull_solved")
    for arg in sys.argv[1:]:
        label, path = arg.split("=", 1)
        recs, header = pm.read_records(path)
        lrs = np.array([r[2] for r in recs])
        pi, rounds, conv = pm.global_rate_em(lrs)
        exact = pm.global_rate_solved(lrs)
        mean_exp = float(np.mean(np.exp(np.clip(lrs, -700, 700))))
        post, _rates, pulled = pm.windowed(recs, pi)
        written = np.array([r[3] for r in recs])
        match = int(np.sum(np.abs(np.round(post, 6) - written) <= 1.5e-6))
        post_s, _r, pulled_s = pm.windowed(recs, exact, solved=True)
        print(f"{label}\t{len(recs)}\t{header_field(header, 'pi')}\t{pi:.6g}\t{rounds}\t"
              f"{exact:.3g}\t{mean_exp:.3g}\t{header_field(header, 'pull_to')}\t{pulled:.6g}\t"
              f"{match}/{len(recs)}\t{np.nanmax(post):.3g}\t{np.nanmax(post_s):.3g}\t"
              f"{pulled_s:.3g}")


if __name__ == "__main__":
    main()
