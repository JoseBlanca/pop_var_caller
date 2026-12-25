#!/usr/bin/env python3
"""Tables of the tomato low-depth singleton measurement. Standard library only.

  tabulate.py <half> [<half> ...]      reads analysis/<half>.carriers.tsv, analysis/<half>.mirror.tsv
                                       and analysis/reads/<half>.*.tsv; prints the tables and writes
                                       analysis/judged.<halves>.tsv (one row per judged carrier)

Three yardsticks judge a low-depth call of an alternative allele in one accession:

  same   the full-depth calls of the same build
  other  the full-depth calls of the other build
  reads  (SNPs only) the accession's own reads that the thinning left out, with no caller

For the two call yardsticks a carrier is *confirmed* when the full-depth genotype of that accession
holds the allele at GQ 30 or more, *not confirmed* when it is a genotype without the allele at GQ
30 or more, or when the full-depth call set has no record of the allele and the accession has 8 or
more reads there at full depth (mapping quality 20 or more); otherwise it is *not judged*.
For the reads yardstick: confirmed when 2 or more of the left-out reads show the allele, not
confirmed when there are 8 or more left-out reads and none shows it, otherwise not judged.
"""
import glob
import os
import sys
from collections import defaultdict

W = os.path.expanduser("~/dv-gap-day/tomato-singletons")
BANDS = [(0, 10), (10, 15), (15, 20), (20, 30), (30, 50), (50, 1e9)]
BAND_NAMES = ["<10", "10-15", "15-20", "20-30", "30-50", ">=50"]
MIN_FULL_READS = 8
MIN_MAPQ = 20


def band(q):
    for i, (lo, hi) in enumerate(BANDS):
        if lo <= q < hi:
            return i


def parse_reads(text):
    if text == ".":
        return []
    out = []
    for r in text.split(";"):
        base, strand, bq, mq, bp, rlen, diffs, name = r.split(",")
        out.append((base, strand, int(bq), int(mq), int(bp), int(rlen), int(diffs), name))
    return out


def load_reads(halves):
    table = {}
    for half in halves:
        for path in glob.glob(f"{W}/analysis/reads/{half}.*.tsv"):
            with open(path) as fh:
                next(fh)
                for line in fh:
                    h, level, name, pos, ref, low, rest = line.rstrip("\n").split("\t")
                    table[(h, level, name, int(pos))] = (low, rest)
    return table


def full_depths():
    return {l.split()[0]: float(l.split()[1]) for l in open(f"{W}/inputs/depth.full.txt")}


def judge(row, reads):
    """Adds the three verdicts (C confirmed, U not confirmed, - not judged) and the alt-read facts."""
    key = (row["half"], row["level"], row["accession"], int(row["pos"]))
    low_text, rest_text = reads.get(key, (".", "."))
    low = [r for r in parse_reads(low_text) if r[3] >= MIN_MAPQ]
    rest = [r for r in parse_reads(rest_text) if r[3] >= MIN_MAPQ]
    full_reads = len(low) + len(rest)
    for which in ("same", "other"):
        v = row[f"full_{which}_build"]
        if v == "C":
            row[which] = "C"
        elif v == "U" or (v == "A" and full_reads >= MIN_FULL_READS):
            row[which] = "U"
        else:
            row[which] = "-"
        row[which + "_raw"] = v
    row["reads"] = "-"
    row["alt_reads"] = []
    if row["kind"] == "snp":
        alt = row["alt"]
        rest_alt = sum(1 for r in rest if r[0] == alt)
        if rest_alt >= 2:
            row["reads"] = "C"
        elif rest_alt == 0 and len(rest) >= MIN_FULL_READS:
            row["reads"] = "U"
        row["alt_reads"] = [r for r in low if r[0] == alt]
        row["low_reads"] = len(low)
        row["rest_reads"] = len(rest)
        row["rest_alt"] = rest_alt
    return row


def share(u, c):
    return f"{100 * u / (u + c):.1f}" if u + c else "."


def main(halves):
    reads = load_reads(halves)
    depth = full_depths()
    rows = []
    for half in halves:
        with open(f"{W}/analysis/{half}.carriers.tsv") as fh:
            head = next(fh).rstrip("\n").split("\t")
            for line in fh:
                row = dict(zip(head, line.rstrip("\n").split("\t")))
                row["qual"] = float(row["qual"])
                row["carriers"] = int(row["carriers"])
                row["full_depth"] = depth[row["accession"]]
                rows.append(judge(row, reads))
    tag = "".join(halves)

    # accessions whose full depth is at least twice the level's: the yardstick then holds at least
    # as many reads the low-depth call did not see as reads it saw
    def eligible(row):
        target = 3.0 if row["level"] == "3x" else 10.0
        return row["full_depth"] >= 2 * target

    print(f"# halves {tag}: {len(rows)} low-depth carrier genotypes of variants called in 1 to 3 accessions")
    for level in ("3x", "10x"):
        n_all = sum(1 for r in rows if r["level"] == level)
        n_el = sum(1 for r in rows if r["level"] == level and eligible(r))
        print(f"# {level}: {n_all} carrier genotypes, {n_el} in accessions at twice the level's depth or more")

    # Table 1: by QUAL band
    for carriers_label, lo, hi in (("1", 1, 1), ("2-3", 2, 3)):
        for kind in ("snp", "indel", "repeat", "other"):
            print(f"\n## kind={kind} carriers={carriers_label}: per level, build, QUAL band: "
                  "carrier genotypes; then for each yardstick confirmed, not confirmed, not judged, % not confirmed")
            print("level\tbuild\tband\tn\t" + "\t".join(f"{y}_C\t{y}_U\t{y}_nj\t{y}_%U" for y in ("same", "other", "reads")))
            for level in ("3x", "10x"):
                for build in ("main", "principled"):
                    sel = [r for r in rows if r["level"] == level and r["build"] == build and r["kind"] == kind
                           and lo <= r["carriers"] <= hi and eligible(r)]
                    for b in list(range(len(BANDS))) + [None]:
                        part = [r for r in sel if b is None or band(r["qual"]) == b]
                        cells = []
                        for y in ("same", "other", "reads"):
                            c = sum(1 for r in part if r[y] == "C")
                            u = sum(1 for r in part if r[y] == "U")
                            cells.append(f"{c}\t{u}\t{len(part) - c - u}\t{share(u, c)}")
                        print(f"{level}\t{build}\t{'all' if b is None else BAND_NAMES[b]}\t{len(part)}\t" + "\t".join(cells))

    # why a carrier was not judged or not confirmed, by raw verdict
    print("\n## raw verdicts of the same-build and other-build yardsticks (C confirmed, U genotype without the allele at GQ>=30, "
          "N genotype below GQ 30 or no call, F record filtered, A no record), singletons, eligible accessions")
    print("level\tbuild\tkind\tyardstick\tC\tU\tN\tF\tA_8+reads\tA_fewer")
    for level in ("3x", "10x"):
        for build in ("main", "principled"):
            for kind in ("snp", "indel", "repeat"):
                sel = [r for r in rows if r["level"] == level and r["build"] == build and r["kind"] == kind
                       and r["carriers"] == 1 and eligible(r)]
                for y in ("same", "other"):
                    cnt = defaultdict(int)
                    for r in sel:
                        raw = r[y + "_raw"]
                        if raw == "A":
                            raw = "A8" if r[y] == "U" else "A-"
                        cnt[raw] += 1
                    print(f"{level}\t{build}\t{kind}\t{y}\t" + "\t".join(str(cnt[k]) for k in ("C", "U", "N", "F", "A8", "A-")))

    # Table 2: equal counts. Singletons ranked by QUAL; the build with more is cut where it has as many as the other.
    print("\n## equal counts: singletons (1 carrier), eligible accessions; each build's calls, and the build with more "
          "cut at the QUAL where it has as many singleton calls as the other")
    print("level\tkind\tbuild\tqual_cut\tn\t" + "\t".join(f"{y}_C\t{y}_U\t{y}_%U" for y in ("same", "other", "reads")))
    for level in ("3x", "10x"):
        for kind in ("snp", "indel"):
            sets = {b: sorted((r for r in rows if r["level"] == level and r["build"] == b and r["kind"] == kind
                               and r["carriers"] == 1 and eligible(r)), key=lambda r: -r["qual"]) for b in ("main", "principled")}
            n = min(len(s) for s in sets.values())
            for b, s in sets.items():
                for label, part in (("all", s), ("equal", s[:n])):
                    if label == "equal" and len(s) == n:
                        continue
                    cells = []
                    for y in ("same", "other", "reads"):
                        c = sum(1 for r in part if r[y] == "C")
                        u = sum(1 for r in part if r[y] == "U")
                        cells.append(f"{c}\t{u}\t{share(u, c)}")
                    cut = f"{part[-1]['qual']:.1f}" if label == "equal" and part else "none"
                    print(f"{level}\t{kind}\t{b}\t{cut}\t{len(part)}\t" + "\t".join(cells))

    # Table 3: which singletons each build has alone
    print("\n## singleton SNPs and indels by whether the other build made the same call at the same depth (eligible accessions)")
    print("level\tkind\tbuild\tother_build_low\tn\t" + "\t".join(f"{y}_C\t{y}_U\t{y}_%U" for y in ("same", "other", "reads")))
    for level in ("3x", "10x"):
        for kind in ("snp", "indel"):
            for b in ("main", "principled"):
                for o in ("same_call", "record_without", "no_record", "filtered"):
                    part = [r for r in rows if r["level"] == level and r["build"] == b and r["kind"] == kind
                            and r["carriers"] == 1 and eligible(r) and r["other_build_low"] == o]
                    cells = []
                    for y in ("same", "other", "reads"):
                        c = sum(1 for r in part if r[y] == "C")
                        u = sum(1 for r in part if r[y] == "U")
                        cells.append(f"{c}\t{u}\t{share(u, c)}")
                    print(f"{level}\t{kind}\t{b}\t{o}\t{len(part)}\t" + "\t".join(cells))

    # Table 4: the reads showing the allele, singleton SNPs, by group
    print("\n## the reads showing the allele (mapping quality 20 or more) at singleton SNPs, eligible accessions; "
          "group = shared (the other build makes the same call) or alone; verdict of the reads yardstick and of the other build's full-depth calls")
    print("level\tbuild\tgroup\tyardstick\tverdict\tsites\talt1\talt2\talt3\talt4+\t2alt_one_strand\tof\t3alt_one_strand\tof"
          "\t%alt_reads_bq<20\t%alt_reads_3+other_diffs\t%alt_reads_within_10_of_an_end\tsites_all_alt_3+other_diffs\tmean_low_reads")
    for level in ("3x", "10x"):
        for b in ("main", "principled"):
            for group in ("alone", "shared"):
                for y in ("reads", "other", "same"):
                    for v in ("C", "U"):
                        part = [r for r in rows if r["level"] == level and r["build"] == b and r["kind"] == "snp"
                                and r["carriers"] == 1 and eligible(r) and r[y] == v
                                and (r["other_build_low"] == "same_call") == (group == "shared")]
                        if not part:
                            continue
                        n_alt = [len(r["alt_reads"]) for r in part]
                        two = [r for r in part if len(r["alt_reads"]) == 2]
                        three = [r for r in part if len(r["alt_reads"]) == 3]
                        one_strand = lambda rs: sum(1 for r in rs if len({a[1] for a in r["alt_reads"]}) == 1)
                        alts = [a for r in part for a in r["alt_reads"]]
                        pct = lambda k: f"{100 * k / len(alts):.0f}" if alts else "."
                        near_end = sum(1 for a in alts if min(a[4] - 1, a[5] - a[4]) < 10)
                        all_bad = sum(1 for r in part if r["alt_reads"] and all(a[6] - 1 >= 3 for a in r["alt_reads"]))
                        mean_low = sum(r.get("low_reads", 0) for r in part) / len(part)
                        print(f"{level}\t{b}\t{group}\t{y}\t{v}\t{len(part)}\t{n_alt.count(1)}\t{n_alt.count(2)}\t{n_alt.count(3)}"
                              f"\t{sum(1 for k in n_alt if k >= 4)}\t{one_strand(two)}\t{len(two)}\t{one_strand(three)}\t{len(three)}"
                              f"\t{pct(sum(1 for a in alts if a[2] < 20))}\t{pct(sum(1 for a in alts if a[6] - 1 >= 3))}"
                              f"\t{pct(near_end)}\t{all_bad}\t{mean_low:.1f}")

    # the mirror
    print("\n## mirror: confident full-depth variant genotypes (GQ>=30, record passing) and what the low-depth call set has "
          "for that accession")
    print("level\tlow_build\tyardstick_build\tkind\tfull_depth_carriers\ttotal\tfound_gq30\tfound_lower_gq\tno_record\tfiltered\tno_call\tcalled_without\t%missed")
    agg = defaultdict(lambda: [0] * 6)
    for half in halves:
        with open(f"{W}/analysis/{half}.mirror.tsv") as fh:
            next(fh)
            for line in fh:
                f = line.rstrip("\n").split("\t")
                for i, x in enumerate(f[6:12]):
                    agg[tuple(f[1:6])][i] += int(x)
    for key in sorted(agg):
        v = agg[key]
        total = sum(v)
        missed = total - v[0] - v[1]
        print("\t".join(key) + f"\t{total}\t" + "\t".join(map(str, v)) + f"\t{100 * missed / total:.1f}")

    with open(f"{W}/analysis/judged.{tag}.tsv", "w") as out:
        out.write("half\tlevel\tbuild\tkind\tpos\tref\talt\tqual\tcarriers\taccession\tfull_depth\tgt\tgq\tdp\tad"
                  "\tother_build_low\tsame\tother\treads\tsame_raw\tother_raw\tlow_reads\trest_reads\trest_alt\talt_reads\n")
        for r in rows:
            alt_text = ";".join(f"{a[1]},{a[2]},{a[4]}/{a[5]},{a[6]}" for a in r["alt_reads"]) or "."
            out.write("\t".join(str(x) for x in (
                r["half"], r["level"], r["build"], r["kind"], r["pos"], r["ref"], r["alt"], r["qual"], r["carriers"],
                r["accession"], r["full_depth"], r["gt"], r["gq"], r["dp"], r["ad"], r["other_build_low"], r["same"],
                r["other"], r["reads"], r["same_raw"], r["other_raw"], r.get("low_reads", "."), r.get("rest_reads", "."),
                r.get("rest_alt", "."), alt_text)) + "\n")


if __name__ == "__main__":
    main(sys.argv[1:])
