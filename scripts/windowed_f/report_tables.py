"""Compact report tables for one simulated cohort, from summarise_sim.py's output.

    uv run --no-project python report_tables.py <summary.md> <cohort> <windows|genotypes>
"""
import sys

path, cohort, which = sys.argv[1:4]
genotypes, windows = {}, {}
for line in open(path):
    f = [x.strip() for x in line.strip().strip("|").split("|")]
    if len(f) < 7 or f[0] != cohort or f[2] == "all":
        continue
    key = (f[2], f[3])
    if len(f) == 9 and "/" in f[5]:
        genotypes.setdefault(key, {})[f[1]] = f[4:]
    elif len(f) == 7 and "/" in f[5]:
        windows.setdefault(key, {})[f[1]] = f[4:]

depths = ["3x", "10x", "30x"]
order = [("inbred", "az"), ("inbred", "block"), ("hybrid", "az"), ("hybrid", "naz"),
         ("mixed", "az"), ("mixed", "naz"), ("outbred", "naz")]
if which == "windows":
    print(f"**{cohort}.** Mean absolute error, (b) per-site / (a) genome-wide; then the share on the right side of 0.5, (b) / (a).\n")
    print("| group | class | positions | 3x error | 3x right side | 10x error | 10x right side | 30x error | 30x right side |")
    print("|---|---|---|---|---|---|---|---|---|")
    for key in order:
        if key not in windows:
            continue
        row = windows[key]
        n = next(iter(row.values()))[0]
        cells = []
        for d in depths:
            if d in row:
                cells += [row[d][1], row[d][2]]
            else:
                cells += ["-", "-"]
        print(f"| {key[0]} | {key[1]} | {n} | " + " | ".join(cells) + " |")
else:
    print(f"**{cohort}.** Each cell (a) genome-wide / (b) per-site / (c) true per-site.\n")
    print("| group | class | depth | true hets | found | false hets | true hom-alt | found |")
    print("|---|---|---|---|---|---|---|---|")
    for key in order:
        if key not in genotypes:
            continue
        for d in depths:
            if d not in genotypes[key]:
                continue
            true_het, found, false_het, true_alt, alt_found = genotypes[key][d]
            print(f"| {key[0]} | {key[1]} | {d} | {true_het} | {found} | {false_het} | {true_alt} | {alt_found} |")
