"""Usage: tomato_arms.py <folder> <arm> <arm>...

Two-allele SNPs of the tomato cohort, by depth and arm (<folder>/<full|3x>/<arm>/{calls.vcf.gz,segments.txt}, called
with --hidden-dup-tag). Heterozygotes with the final duplication filter and without it, those of SRS3394598 (the
outbred accession), homozygous reference, `./.`, segment sizes, and how often the 3-read genotypes differ from those
with all reads. Needs bcftools."""
import subprocess, sys
from collections import Counter
from multiprocessing import Pool

K, ARMS = sys.argv[1], sys.argv[2:]
OUTBRED = "SRS3394598"


def read(what):
    depth, arm = what
    path = f"{K}/{depth}/{arm}"
    names = subprocess.run(["bcftools", "query", "-l", f"{path}/calls.vcf.gz"], capture_output=True, text=True, check=True).stdout.split()
    outbred = names.index(OUTBRED)
    counts, genotypes = {"with": Counter(), "without": Counter()}, {}
    query = subprocess.Popen(["bcftools", "query", "-i", 'FILTER="PASS" || FILTER~"hiddenDup" || FILTER~"foreignDiff"', "-f",
                              "%POS\t%REF\t%ALT\t%FILTER[\t%GT]\n", f"{path}/calls.vcf.gz"], stdout=subprocess.PIPE, text=True)
    for line in query.stdout:
        position, ref, alt, kept, *found = line.rstrip("\n").split("\t")
        if len(ref) != 1 or len(alt) != 1 or alt in "*.":
            continue
        code = "".join("." if "." in g else str((g[0] == "1") + (g[2] == "1")) for g in found)
        for name in ("with", "without") if kept == "PASS" else ("without",):
            counts[name].update(code)
            counts[name]["outbred"] += code[outbred] == "1"
        if "1" in code or "2" in code:
            genotypes[(position, alt)] = (kept == "PASS", code)
    assert query.wait() == 0
    bases = Counter()
    for line in open(f"{path}/segments.txt"):
        f = line.split("\t")
        if f[0] in ("duplicated", "inbred") and len(f) > 4 and f[3].isdigit():
            bases[f[0]] += int(f[4]) - int(f[3]) + 1
    return what, counts, genotypes, bases


with Pool(4) as pool:
    results = {what: rest for what, *rest in pool.map(read, [(d, a) for d in ("full", "3x") for a in ARMS], 1)}
print("arm filter het without gap | outbred_with outbred_without | homref_without missing_without | duplicated_Mb inbred_Mb")
for (depth, arm), (counts, _, bases) in results.items():
    a, b = counts["with"], counts["without"]
    print(depth, arm, a["1"], b["1"], b["1"] - a["1"], "|", a["outbred"], b["outbred"], "|", b["0"], b["."], "|",
          f"{bases['duplicated'] / 1e6:.1f} {bases['inbred'] / 1e6:.1f}")
for arm in ARMS:
    full, low = results["full", arm][1], results["3x", arm][1]
    for name in ("with", "without"):
        pairs = Counter()
        for key in full.keys() & low.keys():
            (kept_a, a), (kept_b, b) = full[key], low[key]
            if name == "without" or (kept_a and kept_b):
                pairs.update(zip(a, b))
        both = sum(n for (a, b), n in pairs.items() if a != "." and b != ".")
        differ = sum(n for (a, b), n in pairs.items() if a != "." and b != "." and a != b)
        print(arm, name, f"both called {both}, differ {differ}: {1e4 * differ / both:.1f} in 10,000")
