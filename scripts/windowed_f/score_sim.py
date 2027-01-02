"""Score a pvc call set and a segments file against the autozygosity simulation's truth.

    uv run python score_sim.py <sim dir> <calls.vcf.gz> <samples,comma,separated> <out prefix>
        [--segments <file>] [--parameters <file>]

Writes <out prefix>.genotypes.tsv (per sample and truth class: counts) and, with --segments,
<out prefix>.windows.tsv (per sample: the coefficient against the true state every 10 kb), and with
--parameters <out prefix>.samples.tsv (per sample: fitted genome-wide F, autozygous share, truth).

Truth classes: `block` (inside one of the sample's heterozygous introgressed blocks), `az`
(autozygous), `naz` (non-autozygous, not a block). A site is a truth variant record of the sample
(any genotype, including 0/0 where some other sample carries it), or a heterozygous call at a
position with no truth record (a false heterozygote by construction). Records: PASS, SNP and indel,
STR records left out. The coefficient's truth is 0.99 where autozygous, 0 elsewhere.
"""

import bisect
import gzip
import sys
from collections import defaultdict

STEP = 10_000
AZ_TRUTH, NAZ_TRUTH = 0.99, 0.0


def read_states(path, samples):
    states = defaultdict(list)  # (sample, contig) -> [(start, end, state, in_block)]
    with open(path) as fh:
        next(fh)
        for line in fh:
            s, g, c, a, b, st, blk = line.rstrip("\n").split("\t")
            if s in samples:
                states[(s, c)].append((int(a), int(b), st, blk == "1"))
    for v in states.values():
        v.sort()
    return states


def state_at(states, s, c, pos):
    segs = states[(s, c)]
    i = bisect.bisect_right([x[0] for x in segs], pos) - 1
    a, b, st, blk = segs[i]
    return "block" if blk else ("az" if st == "AZ" else "naz")


def gt_class(gt):
    if gt is None or "." in gt:
        return "nocall"
    a = gt.replace("|", "/").split("/")
    if a[0] == a[1]:
        return "homref" if a[0] == "0" else "homalt"
    return "het"


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def read_truth(path, samples):
    truth = {}  # (contig, pos, ref, alt) -> {sample: class}
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                cols = f[9:]
                idx = [cols.index(s) for s in samples]
                continue
            truth[(f[0], int(f[1]), f[3], f[4])] = {s: gt_class(f[9 + i]) for s, i in zip(samples, idx)}
    return truth


def read_calls(path, samples):
    calls = {}  # (contig, pos, ref, alt) -> {sample: class}
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                cols = f[9:]
                idx = [cols.index(s) for s in samples]
                continue
            if f[6] != "PASS" or "STR" in f[7].split(";") or f[4] == ".":
                continue
            alts = f[4].split(",")
            keys = f[8].split(":")
            gi = keys.index("GT")
            for ai, alt in enumerate(alts, start=1):
                per = {}
                for s, i in zip(samples, idx):
                    gt = f[9 + i].split(":")[gi].replace("|", "/").split("/")
                    if "." in gt:
                        per[s] = "nocall"
                        continue
                    n = sum(1 for x in gt if x == str(ai))
                    other = sum(1 for x in gt if x not in ("0", str(ai)))
                    if other:
                        per[s] = "other"
                    else:
                        per[s] = ["homref", "het", "homalt"][n]
                calls[(f[0], int(f[1]), f[3], alt)] = per
    return calls


def main():
    sim, calls_path, samples_arg, out = sys.argv[1:5]
    opts = dict(zip(sys.argv[5::2], sys.argv[6::2]))
    samples = samples_arg.split(",")
    states = read_states(f"{sim}/truth_segments.tsv", set(samples))
    truth = read_truth(f"{sim}/truth.vcf", samples)
    calls = read_calls(calls_path, samples)
    counts = defaultdict(int)  # (sample, class, truth gt, call gt) -> n
    for key, per in truth.items():
        c, pos = key[0], key[1]
        call = calls.get(key)
        for s in samples:
            t = per[s]
            got = call[s] if call else "absent"
            counts[(s, state_at(states, s, c, pos), t, got)] += 1
    for key, per in calls.items():
        if key in truth:
            continue
        c, pos = key[0], key[1]
        for s in samples:
            if per[s] in ("het", "homalt"):
                counts[(s, state_at(states, s, c, pos), "none", per[s])] += 1
    with open(f"{out}.genotypes.tsv", "w") as fh:
        fh.write("sample\tclass\ttruth\tcall\tcount\n")
        for (s, cl, t, got), n in sorted(counts.items()):
            fh.write(f"{s}\t{cl}\t{t}\t{got}\t{n}\n")

    if "--segments" in opts:
        segs = defaultdict(list)
        mixture = {}
        cur = None
        with open(opts["--segments"]) as fh:
            for line in fh:
                if line.startswith("##"):
                    continue
                f = line.rstrip("\n").split("\t")
                if f[0] == "sample":
                    cur = f[1]
                    mixture[cur] = float(f[2])
                    continue
                segs[(cur, f[0])].append((int(f[1]), float(f[2])))
        lengths = {}
        with open(f"{sim}/reference.fa.fai") as fh:
            for line in fh:
                n, L = line.split("\t")[:2]
                lengths[n] = int(L)
        with open(f"{out}.windows.tsv", "w") as fh:
            fh.write("sample\tcontig\tposition\tclass\ttruth_f\tf\n")
            for s in samples:
                for c, L in lengths.items():
                    lst = segs.get((s, c), [])
                    starts = [x[0] for x in lst]
                    for pos in range(STEP // 2, L, STEP):
                        if lst:
                            i = max(0, bisect.bisect_right(starts, pos) - 1)
                            f = lst[i][1]
                        else:
                            f = mixture.get(s, float("nan"))
                        cl = state_at(states, s, c, pos)
                        tf = AZ_TRUTH if cl == "az" else NAZ_TRUTH
                        fh.write(f"{s}\t{c}\t{pos}\t{cl}\t{tf}\t{f:.6f}\n")

    if "--parameters" in opts:
        import tomllib
        with open(opts["--parameters"], "rb") as fh:
            par = tomllib.load(fh)
        f_by = {row["sample"]: row["inbreeding_coefficient"]["value"]
                for row in par["inbreeding"]["by_sample"]}
        az = {row["sample"]: row for row in par.get("autozygosity", {}).get("by_sample", [])}
        az_len = defaultdict(int)
        tot = defaultdict(int)
        for (s, c), lst in states.items():
            for a, b, st, blk in lst:
                tot[s] += b - a + 1
                if st == "AZ":
                    az_len[s] += b - a + 1
        with open(f"{out}.samples.tsv", "w") as fh:
            fh.write("sample\ttrue_f\tgenome_wide_f\tautozygous_share\tnon_autozygous_f\tsites\tsegments\n")
            for s in samples:
                r = az.get(s, {})
                fh.write(f"{s}\t{az_len[s] / tot[s]:.4f}\t{f_by.get(s)}\t{r.get('autozygous_share', '')}\t"
                         f"{r.get('non_autozygous_coefficient', '')}\t{r.get('sites', '')}\t{r.get('segments', '')}\n")


if __name__ == "__main__":
    main()
