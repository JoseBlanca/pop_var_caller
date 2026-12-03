"""Per-sample contamination fitted by each arm, beside the truth and the sample's true F.

usage: contam_table.py <cohort dir> <truth_f.tsv> <arm> [<arm> ...]
Prints one summary line per arm: clean samples fitted above 0.005 (count, max), and for the
contaminated groups (5%, 2%) the range fitted; then every sample any arm fitted above 0.005.
"""
import re, sys, os
d, truth_f_path, arms = sys.argv[1], sys.argv[2], sys.argv[3:]
truth = {}
p = os.path.join(d, "truth_contamination.tsv")
if os.path.exists(p):
    for line in open(p):
        s, nominal, real = line.split()
        truth[s] = float(nominal)
tf = dict((l.split()[0], float(l.split()[1])) for l in open(truth_f_path))
fits = {}
pat = re.compile(r'library = "([^"]+)", measurement = \{ share_of_reads_from_another_sample = ([0-9.e+-]+)')
for arm in arms:
    f = os.path.join(d, f"{arm}.parameters.toml")
    if not os.path.exists(f):
        continue
    fits[arm] = {m.group(1): float(m.group(2)) for m in map(pat.search, open(f)) if m}
for arm, fit in fits.items():
    clean = [v for s, v in fit.items() if truth.get(s, 0) == 0]
    flagged = [v for v in clean if v > 0.005]
    line = f"{arm:12s} clean flagged {len(flagged)}/{len(clean)} max {max(clean, default=0):.3f}"
    for level in (0.05, 0.02):
        vs = [v for s, v in fit.items() if truth.get(s) == level]
        if vs:
            line += f" | {level:.0%}: {min(vs):.3f}-{max(vs):.3f} (zero {sum(v == 0 for v in vs)})"
    print(line)
names = sorted(set().union(*fits.values())) if fits else []
show = [s for s in names if any(fits[a].get(s, 0) > 0.005 for a in fits)]
if show:
    print("sample  truthF  truthC " + " ".join(f"{a:>10s}" for a in fits))
    for s in show:
        print(f"{s} {tf.get(s, float('nan')):7.3f} {truth.get(s, 0):6.3f} " + " ".join(f"{fits[a].get(s, float('nan')):10.4f}" for a in fits))
