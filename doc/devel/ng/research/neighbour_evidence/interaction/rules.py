"""Evaluate candidate contamination rules from a diagnostic fit's stderr (diag.sh).

usage: rules.py <cohort dir> <truth_f.tsv> [stderr name, default diag.stderr]
Each DEBUG line holds, for one read group: the share and likelihood ratio with the sample's
heterozygosity held at its F (`fixed`, as shipped), with it free (`free`, the prototype), and the
ratio for heterozygosity alone at share 0 (`het`). Read group i is library simNNN of the
parameters file.
"""
import re, sys, os
d, tf_path = sys.argv[1], sys.argv[2]
err = sys.argv[3] if len(sys.argv) > 3 else "diag.stderr"
num = r"(-?[0-9.]+|NaN|-?inf)"
pat = re.compile(rf"DEBUG unit (\d+) markers (\d+) F {num} \| free: alpha {num} h {num} h0 {num} LR {num} \| fixed: alpha {num} LR {num} \| het-excess LR {num}")
lib = {}
for line in open(os.path.join(d, "batches.parameters.toml")):
    m = re.search(r'read_group = (\d+), library = "([^"]+)"', line)
    if m: lib[int(m.group(1))] = m.group(2)
truth = {}
p = os.path.join(d, "truth_contamination.tsv")
if os.path.exists(p):
    for line in open(p):
        s, nominal, _ = line.split(); truth[s] = float(nominal)
tf = dict((l.split()[0], float(l.split()[1])) for l in open(tf_path))
rows = {}
for line in open(os.path.join(d, "logs", err)):
    m = pat.search(line)
    if not m: continue
    u = int(m.group(1)); g = [float(x) for x in m.groups()[1:]]
    rows[lib[u]] = dict(markers=g[0], F=g[1], a_free=g[2], h=g[3], h0=g[4], lr_free=g[5], a_fix=g[6], lr_fix=g[7], lr_het=g[8])
T = 10.83
rules = {
    "shipped": lambda r: r["a_fix"] if r["lr_fix"] >= T else 0.0,
    "prototype": lambda r: r["a_free"] if r["lr_free"] >= T else 0.0,
    "fix_beats_het": lambda r: r["a_fix"] if r["lr_fix"] >= T and r["lr_fix"] >= r["lr_het"] else 0.0,
    "fix+free3.84": lambda r: r["a_fix"] if r["lr_fix"] >= T and r["lr_free"] >= 3.84 else 0.0,
    "fix+free2.71": lambda r: r["a_fix"] if r["lr_fix"] >= T and r["lr_free"] >= 2.71 else 0.0,
}
for name, rule in rules.items():
    fit = {s: rule(r) for s, r in rows.items()}
    clean = [v for s, v in fit.items() if truth.get(s, 0) == 0]
    line = f"{name:14s} clean flagged {sum(v > 0.005 for v in clean)}/{len(clean)} max {max(clean, default=0):.3f}"
    for level in (0.05, 0.02):
        vs = [v for s, v in fit.items() if truth.get(s) == level]
        if vs: line += f" | {level:.0%}: {min(vs):.3f}-{max(vs):.3f} (zero {sum(v == 0 for v in vs)})"
    print(line)
if "-v" in sys.argv or True:
    show = sorted(s for s, r in rows.items() if r["lr_fix"] >= T or truth.get(s, 0) > 0)
    print("sample truthF truthC  F_fit markers | a_fix lr_fix | a_free h lr_free | h0 lr_het")
    for s in show:
        r = rows[s]
        print(f"{s} {tf.get(s, float('nan')):6.2f} {truth.get(s, 0):5.2f} {r['F']:6.2f} {int(r['markers']):5d} | {r['a_fix']:.4f} {r['lr_fix']:8.1f} | {r['a_free']:.4f} {r['h']:6.2f} {r['lr_free']:7.1f} | {r['h0']:6.2f} {r['lr_het']:8.1f}")
