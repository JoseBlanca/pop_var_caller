import csv, sys
rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
group = sys.argv[2] if len(sys.argv) > 2 else "ALL"
sets = sys.argv[3].split(",") if len(sys.argv) > 3 else ["default.off", "default.on", "batches.on", "hetfree.on", "truef.on", "truecontam.on", "beagle_phased", "stitch_calls"]
d = {}
for r in rows:
    if r["group"] != group: continue
    d.setdefault(r["cohort"], {})[r["callset"]] = r
order = lambda c: (c.split("_")[0] if not c.startswith("lines_hyb") else "lines_hyb", int(c.split("_")[-2 if c.endswith("_c") else -1][:-1]), c.endswith("_c"))
print("cohort".ljust(17) + "".join(s.split("_")[0].ljust(19) for s in sets))
for c in sorted(d, key=order):
    line = c.ljust(17)
    for s in sets:
        r = d[c].get(s)
        line += (f"{int(r['wrong_w'])+int(r['wrong_wo'])}/{r['nocall_wo']}" if r else "-").ljust(19)
    print(line)
