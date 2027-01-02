"""How one run of examples/segment_detection.rs compares with another and with a fit.

usage: summarise_cohort.py <prefix> [--fit fit.toml] [--other prefix] [--at first-last]

--fit    each sample's inbreeding against the fit's [inbreeding] table
--other  bases called duplicated in both runs, sample by sample (the same samples at another depth)
--at     what each sample has over one stretch
"""
import argparse, re, collections, os

WINDOW = 500


def table(path):
    with open(path) as lines:
        names = next(lines).split()
        return [dict(zip(names, line.rstrip("\n").split("\t"))) for line in lines]


def windows(rows):
    found = collections.defaultdict(set)
    for row in rows:
        first, last = int(row["first"]), int(row["last"])
        found[row["sample"]].update(range((first - 1) // WINDOW, last // WINDOW))
    return found


parser = argparse.ArgumentParser()
parser.add_argument("prefix")
parser.add_argument("--fit")
parser.add_argument("--other")
parser.add_argument("--at")
options = parser.parse_args()
samples = table(options.prefix + ".samples.tsv")
duplicated = table(options.prefix + ".duplicated.tsv")
inbred = table(options.prefix + ".inbred.tsv")
names = [row["sample"] for row in samples]

passing = [r for r in samples if float(r["switches_per_mb"]) <= 5 and float(r["decided"]) >= 0.75]
print(f"{len(names)} samples; {len(passing)} pass the check of 5 switches a megabase and 0.75 decided")
print("do not:", *(f"{r['sample']}({r['switches_per_mb']},{r['decided']})" for r in samples if r not in passing))

if options.fit:
    fitted = dict(
        re.findall(r'sample = "([^"]+)", inbreeding_coefficient = \{ value = ([-\d.e]+)', open(options.fit).read())
    )
    gaps = sorted((float(r["inbreeding"]) - float(fitted[r["sample"]]), r["sample"]) for r in samples)
    sizes = sorted(abs(gap) for gap, _ in gaps)
    print(f"inbreeding less the fit's: median size {sizes[len(sizes)//2]:.4f}, largest", end=" ")
    print(*(f"{s} {float(fitted[s])+g:.3f} against {float(fitted[s]):.3f};" for g, s in sorted(gaps, key=lambda x: -abs(x[0]))[:8]))

mine = windows(duplicated)
if options.other:
    other = windows(table(options.other + ".duplicated.tsv"))
    for shortest in [0, 5_000, 20_000]:
        a = windows(r for r in duplicated if int(r["last"]) - int(r["first"]) + 1 >= shortest)
        b = windows(
            r for r in table(options.other + ".duplicated.tsv") if int(r["last"]) - int(r["first"]) + 1 >= shortest
        )
        size = lambda sets: sum(len(sets[n]) for n in names) * WINDOW
        print(
            f"segments of {shortest} or more: {size(a)} sample-bases here, of which "
            f"{sum(len(a[n] & other[n]) for n in names) * WINDOW} called there too; {size(b)} there, "
            f"{sum(len(b[n] & mine[n]) for n in names) * WINDOW} called here too"
        )

if options.at:
    first, last = map(int, options.at.replace(",", "").split("-"))
    span = set(range((first - 1) // WINDOW, last // WINDOW))
    inbred_windows = windows(inbred)
    carriers = []
    for name in names:
        inside = [
            r for r in duplicated if r["sample"] == name and int(r["first"]) <= last and int(r["last"]) >= first
        ]
        share = len(mine[name] & span) / len(span)
        if share > 0.02:
            longest = max(inside, key=lambda r: int(r["last"]) - int(r["first"]))
            carriers.append(name)
            print(
                f"  {name}: {share:.2f} duplicated in {len(inside)} segments, longest {longest['first']}-{longest['last']}, "
                f"{float(longest['copies']):.1f} copies, depth {longest['relative_depth']}; "
                f"inbred {len(inbred_windows[name] & span) / len(span):.2f}"
            )
    print(len(carriers), "samples with more than 0.02 of it duplicated;",
          "others inbred there:", sum(len(inbred_windows[n] & span) / len(span) > 0.95 for n in names if n not in carriers))
