"""Which reliability rule separates good segments from bad, on the simulation's samples.

    uv run --no-project python reliability_rules.py <reliability.samples.tsv>

Prints, for each candidate rule, how many samples pass and fail, the failing samples' mean state
accuracy and the passing ones', and the net genotypes the failing samples' segments gained or lost
against the fallback (what falling back gives up, or saves).
"""
import csv
import sys

rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
for r in rows:
    for k in ("decided_share", "likelihood_gain_per_site", "expected_switches_per_mb",
              "sites_per_mb", "state_accuracy"):
        r[k] = float(r[k])
    r["net_genotypes"] = int(r["net_genotypes"])

rules = {
    "decided >= 0.90": lambda r: r["decided_share"] >= 0.90,
    "decided >= 0.95": lambda r: r["decided_share"] >= 0.95,
    "gain >= 0.005": lambda r: r["likelihood_gain_per_site"] >= 0.005,
    "gain >= 0.01": lambda r: r["likelihood_gain_per_site"] >= 0.01,
    "decided >= 0.90 and gain >= 0.005": lambda r: r["decided_share"] >= 0.90 and r["likelihood_gain_per_site"] >= 0.005,
    "decided >= 0.95 or gain >= 0.01": lambda r: r["decided_share"] >= 0.95 or r["likelihood_gain_per_site"] >= 0.01,
    "switches <= 3 per Mb": lambda r: r["expected_switches_per_mb"] <= 3,
    "switches <= 5 per Mb": lambda r: r["expected_switches_per_mb"] <= 5,
    "decided >= 0.90 and switches <= 5": lambda r: r["decided_share"] >= 0.90 and r["expected_switches_per_mb"] <= 5,
}
print("| rule | pass | fail | state accuracy, pass / fail (mean) | net genotypes of the failing samples' segments | failing samples by group |")
print("|---|---|---|---|---|---|")
for name, rule in rules.items():
    good = [r for r in rows if rule(r)]
    bad = [r for r in rows if not rule(r)]
    mean = lambda xs: sum(xs) / len(xs) if xs else float("nan")
    groups = {}
    for r in bad:
        groups[r["group"]] = groups.get(r["group"], 0) + 1
    print(f"| {name} | {len(good)} | {len(bad)} | {mean([r['state_accuracy'] for r in good]):.3f} / "
          f"{mean([r['state_accuracy'] for r in bad]):.3f} | {sum(r['net_genotypes'] for r in bad):+d} | "
          + ", ".join(f"{g} {n}" for g, n in sorted(groups.items())) + " |")

print("\nState accuracy by decided share:\n")
print("| decided share | samples | state accuracy, min / mean | net genotypes, sum |")
print("|---|---|---|---|")
for lo, hi in [(0, 0.85), (0.85, 0.9), (0.9, 0.95), (0.95, 0.99), (0.99, 1.01)]:
    sel = [r for r in rows if lo <= r["decided_share"] < hi]
    if sel:
        acc = [r["state_accuracy"] for r in sel]
        print(f"| {lo:.2f}–{min(hi, 1):.2f} | {len(sel)} | {min(acc):.3f} / {sum(acc) / len(acc):.3f} | "
              f"{sum(r['net_genotypes'] for r in sel):+d} |")
