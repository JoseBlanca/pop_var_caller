"""Compact tables for the freq-loop report, from the same JSON as summarize_freq_loop.py."""
import sys
from summarize_freq_loop import load, sums

res = load(sys.argv[1])
SC = [("neutral", "outbred, constant size"), ("crop", "inbred crop, F = 0.9")]
NS, DS = [1, 5, 20, 63, 500], [1, 3, 10, 30]


def cell(key, f):
    return f(res[key]) if key in res else "–"


def total(j, arm):
    s = sums(j, arm); tv = max(s["true_variant_genotypes"], 1)
    return 1000 * (s["wrong_true_variant"] + s["false_all"]) / tv


def table(title, f):
    print(f"\n{title}\n")
    print("| cohort | samples | " + " | ".join(f"{d} reads" for d in DS) + " |")
    print("|---|---|" + "---|" * len(DS))
    for sc, name in SC:
        for n in NS:
            print(f"| {name} | {n} | " + " | ".join(cell((sc, n, d), f) for d in DS) + " |")


table("Errors per 1,000 true variant genotypes, wrong genotypes at true variants plus false calls: loop / exact",
      lambda j: f"{total(j, 'genome_seed_pvc'):.0f} / {total(j, 'genome_beta'):.0f}")


def nonvar(j, arm):
    s = sums(j, arm); nv = s["nonvariable_positions"] * j["samples"]
    return 1e6 * (s["false_nonvariable_fine"] + s["false_nonvariable_coarse"]) / max(nv, 1)


table("False calls per million sample-positions with no variant: loop / exact",
      lambda j: f"{nonvar(j, 'genome_seed_pvc'):.1f} / {nonvar(j, 'genome_beta'):.1f}")


def single(j, arm):
    s = sums(j, arm); return 1000 * s["wrong_singleton"] / max(s["singleton_genotypes"], 1)


table("True singleton genotypes called wrong, per 1,000: loop / exact",
      lambda j: f"{single(j, 'genome_seed_pvc'):.0f} / {single(j, 'genome_beta'):.0f}")


def cal(j, arm):
    s = sums(j, arm)
    c = sum(s[f"calvar_{x}_called"] for x in ("0.99", "0.999", "0.9999"))
    w = sum(s[f"calvar_{x}_wrong"] for x in ("0.99", "0.999", "0.9999"))
    e = sum(s[f"calvar_{x}_expected_wrong"] for x in ("0.99", "0.999", "0.9999"))
    return f"{1e3 * w / max(c, 1):.1f} ({1e3 * e / max(c, 1):.1f})"


table("Variant calls reported at 99% or more: wrong per 1,000, observed (promised by the reported probability). Loop",
      lambda j: cal(j, "genome_seed_pvc"))
table("The same, exact calculation", lambda j: cal(j, "genome_beta"))


def fullvs(j):
    return f"{total(j, 'genome_grid') - total(j, 'genome_beta'):+.1f}"


table("Exact calculation, full fitted spectrum minus the seed's Beta, errors per 1,000", fullvs)


def mech(j):
    a, b = sums(j, "genome_seed_pvc"), sums(j, "genome_beta")
    return f"{a['false_reads_favour_variant']:.0f} / {b['false_reads_favour_variant']:.0f}"


table("False calls where the sample's own reads favour a variant (weighted count): loop / exact", mech)
