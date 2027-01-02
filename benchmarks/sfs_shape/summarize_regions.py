"""Tables from the regional grid: per scenario, samples, depth and region size, the held-out score of
each version summed over regions (natural-log units per 1,000 true variable held-out sites, relative
to the genome-wide four-number density), and expected wrong genotypes per 1,000 true variant
genotypes.

    uv run --no-project --with numpy python summarize_regions.py <dir>
"""
import glob, json, os, re, sys
import numpy as np

V = ["genome_empirical", "genome_blend", "region_pvc4", "region_theory", "region_empirical",
     "region_blend_to_genome"]
G = ["genome_pvc4", "genome_blend", "region_pvc4", "region_empirical", "region_blend_to_genome"]


def main(d):
    rows = []
    for p in sorted(glob.glob(os.path.join(d, "*_r*.json"))):
        m = re.match(r"(\w+?)_n(\d+)_d(\d+)_r(\d+)\.json", os.path.basename(p))
        r = json.load(open(p))
        z = np.load(p.split("_r")[0] + ".npz")
        test = (z["position"] // 20000) % 2 == 1
        tv = ((z["cohort_alt_true"] > 0) & test).sum()
        regs = r["regions"]
        sc = {k: sum(x["scores"][k] for x in regs) * 1000 / tv for k in V}
        rb = int(m.group(4))
        train = ~test
        reg_of = z["position"] // rb
        var = z["cohort_alt_true"] > 0
        vs = np.median([((reg_of == (x["region"] % 10 ** 10)) & var & train).sum() for x in regs])
        g = {}
        if "genotypes" in regs[0]:
            tot = sum(x["genotypes"]["genome_pvc4"]["true_variant_genotypes"] for x in regs) / 1000
            for k in G:
                g[k + "_argmax"] = sum(x["genotypes"][k]["wrong_true_variant"] for x in regs) / tot
                g[k + "_false"] = sum(x["genotypes"][k]["false_variant"] for x in regs) / 50
        rows.append((m.group(1), int(m.group(2)), int(m.group(3)), int(m.group(4)), vs, sc, g, len(regs)))
    for sc_name in sorted({r[0] for r in rows}):
        print(f"\n### {sc_name}\n")
        print("| samples | depth | region kb | regions | median true variable sites per region (training half) | "
              + " | ".join(V) + " | wrong genotypes per 1,000 true variant genotypes: " + " / ".join(G) + " | false variants, sampled positions (each stands for 50): same order |")
        print("|" + "---|" * (5 + len(V) + 2))
        for r in sorted([r for r in rows if r[0] == sc_name], key=lambda r: (r[1], r[2], r[3])):
            s = " | ".join(f"{r[5][k]:+.1f}" for k in V)
            g = " / ".join(f"{r[6].get(k + '_argmax', float('nan')):.1f}" for k in G)
            fv = " / ".join(f"{r[6].get(k + '_false', float('nan')):.0f}" for k in G)
            print(f"| {r[1]} | {r[2]} | {r[3] // 1000} | {r[7]} | {r[4]:.0f} | {s} | {g} | {fv} |")


if __name__ == "__main__":
    main(sys.argv[1])
