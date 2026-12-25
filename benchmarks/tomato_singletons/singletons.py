#!/usr/bin/env python3
"""Low-depth singletons of the tomato cohort against the full-depth calls. Standard library only.

  singletons.py extract <part>
      Reads runs/<part>/<build>.<level>/alleles.tsv.gz (one line per alternative allele, written by
      alleles.sh) for both builds and the three depth levels, and writes
        analysis/<part>.carriers.tsv   one row per (variant, carrier) of every low-depth variant
                                       whose alternative allele is called in 1 to 3 accessions
        analysis/<part>.mirror.tsv     full-depth confident variant genotypes found or missed at
                                       low depth
        analysis/sites/<part>.<level>.<accession>.txt   positions to read the alignments at

  singletons.py reads <part> <level> <accession>
      For each position of that accession's list, the reads of the thinned alignment and the reads
      of the full-depth alignment that are not in the thinned one (samtools mpileup). Writes
      analysis/reads/<part>.<level>.<accession>.tsv.

A genotype is *confident* at GQ 30 or more. A variant's kind is `snp` (one base for one base),
`indel` (lengths differ), `other` (several bases for as many), and `repeat` for every record the
repeat model wrote: the `STR` flag, or no artifact-test fields (`ABPEN`), which is how a SNP split
off a repeat record is written.
"""
import gzip
import os
import re
import subprocess
import sys

W = os.path.expanduser("~/dv-gap-day/tomato-singletons")
TREF = os.path.expanduser("~/tomato25/genome/S_lycopersicum_chromosomes.4.00.fa")
CHROM = "SL4.0ch01"
BUILDS = ("main", "principled")
LOW = ("3x", "10x")
GQ_CUT = 30
# per-accession genotype codes
NOCALL, REF_LOW, REF_CONF, ALT_LOW, ALT_CONF = 0, 1, 2, 3, 4


def samples():
    return [l.strip() for l in open(f"{W}/inputs/samples.txt")]


def kind_of(ref, alt, str_flag, abpen):
    if str_flag == "1" or abpen == ".":
        return "repeat"
    if len(ref) == 1 and len(alt) == 1:
        return "snp"
    if len(ref) != len(alt):
        return "indel"
    return "other"


def allele_lines(part, build, level):
    """Yields (pos, ref, alt, qual, filter, kind, [sample fields])."""
    with gzip.open(f"{W}/runs/{part}/{build}.{level}/alleles.tsv.gz", "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            pos, ref, alt, qual, flt, str_flag, abpen = f[:7]
            if alt in (".", "*", ""):
                continue
            yield int(pos), ref, alt, float(qual), flt, kind_of(ref, alt, str_flag, abpen), f[7:]


def code(field):
    gt, gq = field.split(":")[:2]
    alleles = re.split(r"[/|]", gt)
    if "." in alleles:
        return NOCALL
    confident = gq != "." and int(gq) >= GQ_CUT
    if "1" in alleles:
        return ALT_CONF if confident else ALT_LOW
    return REF_CONF if confident else REF_LOW


def load(part, build, level):
    """key -> (passes the filters, bytes of one code per accession, QUAL, kind)."""
    table = {}
    for pos, ref, alt, qual, flt, kind, fields in allele_lines(part, build, level):
        key = (pos, ref, alt)
        codes = bytes(code(x) for x in fields)
        if key in table:  # the same allele written by two records: keep the carriers of both
            old = table[key]
            codes = bytes(max(a, b) for a, b in zip(old[1], codes))
            table[key] = (old[0] or flt == "PASS", codes, max(old[2], qual), old[3])
        else:
            table[key] = (flt == "PASS", codes, qual, kind)
    return table


def verdict(yardstick, key, i):
    """What a full-depth call set says of accession i carrying the allele:
    C confirmed, U confidently without it, N not confident, F record filtered, A no record."""
    hit = yardstick.get(key)
    if hit is None:
        return "A"
    if not hit[0]:
        return "F"
    c = hit[1][i]
    return {ALT_CONF: "C", REF_CONF: "U"}.get(c, "N")


def extract(part):
    names = samples()
    os.makedirs(f"{W}/analysis/sites", exist_ok=True)
    full = {b: load(part, b, "full") for b in BUILDS}
    sites = {}
    out = open(f"{W}/analysis/{part}.carriers.tsv", "w")
    out.write("part\tlevel\tbuild\tkind\tpos\tref\talt\tqual\tcarriers\taccession\tgt\tgq\tdp\tad"
              "\tfull_same_build\tfull_other_build\tother_build_low\n")
    mirror = open(f"{W}/analysis/{part}.mirror.tsv", "w")
    mirror.write("part\tlevel\tlow_build\tyardstick_build\tkind\tfull_depth_carriers\tfound\tfound_low_gq"
                 "\tno_record\tfiltered\tno_call\tcalled_without\n")
    for level in LOW:
        low = {b: load(part, b, level) for b in BUILDS}
        for b in BUILDS:
            other = BUILDS[1 - BUILDS.index(b)]
            for pos, ref, alt, qual, flt, kind, fields in allele_lines(part, b, level):
                if flt != "PASS":
                    continue
                key = (pos, ref, alt)
                carriers = [i for i, x in enumerate(fields)
                            if "1" in re.split(r"[/|]", x.split(":")[0])]
                if not 1 <= len(carriers) <= 3:
                    continue
                for i in carriers:
                    gt, gq, dp, ad = (fields[i].split(":") + [".", ".", "."])[:4]
                    hit = low[other].get(key)
                    if hit is None:
                        other_low = "no_record"
                    elif not hit[0]:
                        other_low = "filtered"
                    elif hit[1][i] in (ALT_LOW, ALT_CONF):
                        other_low = "same_call"
                    else:
                        other_low = "record_without"
                    out.write(f"{part}\t{level}\t{b}\t{kind}\t{pos}\t{ref}\t{alt}\t{qual}\t{len(carriers)}"
                              f"\t{names[i]}\t{gt}\t{gq}\t{dp}\t{ad}\t{verdict(full[b], key, i)}"
                              f"\t{verdict(full[other], key, i)}\t{other_low}\n")
                    sites.setdefault((level, names[i]), set()).add(pos)
            # the mirror: confident full-depth variant genotypes, found or missed at low depth
            for y in BUILDS:
                counts = {}
                for key, (ok, codes, _qual, kind) in full[y].items():
                    if not ok:
                        continue
                    n = sum(1 for c in codes if c in (ALT_LOW, ALT_CONF))
                    band = "1" if n == 1 else "2-3" if n <= 3 else "4+"
                    hit = low[b].get(key)
                    for i, c in enumerate(codes):
                        if c != ALT_CONF:
                            continue
                        row = counts.setdefault((kind, band), [0] * 6)
                        if hit is None:
                            row[2] += 1
                        elif not hit[0]:
                            row[3] += 1
                        elif hit[1][i] == ALT_CONF:
                            row[0] += 1
                        elif hit[1][i] == ALT_LOW:
                            row[1] += 1
                        elif hit[1][i] == NOCALL:
                            row[4] += 1
                        else:
                            row[5] += 1
                for (kind, band), row in sorted(counts.items()):
                    mirror.write(f"{part}\t{level}\t{b}\t{y}\t{kind}\t{band}\t" + "\t".join(map(str, row)) + "\n")
        del low
    out.close()
    mirror.close()
    for (level, name), positions in sites.items():
        with open(f"{W}/analysis/sites/{part}.{level}.{name}.txt", "w") as fh:
            for p in sorted(positions):
                fh.write(f"{CHROM}\t{p}\n")


PILE = re.compile(r"\^.|\$|[+-](\d+)")


def pileup_bases(text):
    """The base symbol of each read at the position, indel and read-end marks removed."""
    out = []
    i = 0
    while i < len(text):
        ch = text[i]
        if ch == "^":
            i += 2
        elif ch == "$":
            i += 1
        elif ch in "+-":
            m = re.match(r"[+-](\d+)", text[i:])
            n = int(m.group(1))
            i += len(m.group(0)) + n
        else:
            out.append(ch)
            i += 1
    return out


def differences(de, rlen):
    try:
        return round(float(de) * int(rlen))
    except ValueError:
        return -1


def pileup(files, sites):
    """position -> list of reads (name, base, on the reverse strand, base quality, mapping quality,
    position in the read counted from the end sequenced first, read length, differences from the
    reference in the whole read: the aligner's `de` tag, differences per aligned base with a gap
    counted once, times the read length)."""
    cmd = ["samtools", "mpileup", "-f", TREF, "-l", sites, "-r", CHROM, "-B", "-x", "-Q", "0", "-q", "0",
           "--ff", "3844", "-d", "100000", "--no-output-ins", "--no-output-ins", "--no-output-del",
           "--no-output-del", "--no-output-ends", "--output-BP-5", "--output-MQ",
           "--output-extra", "QNAME,RLEN,de"] + files
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    table = {}
    n = len(files)
    for line in proc.stdout:
        f = line.rstrip("\n").split("\t")
        pos, ref = int(f[1]), f[2].upper()
        reads = []
        for k in range(n):
            # per file: depth, bases, qualities, mapping qualities, QNAME, RLEN, positions, de
            col = f[3 + 8 * k: 3 + 8 * (k + 1)]
            if col[0] == "0":
                continue
            bases = pileup_bases(col[1])
            quals, mqs = col[2], col[3]
            qnames, rlens, bps, des = col[4].split(","), col[5].split(","), col[6].split(","), col[7].split(",")
            for j, b in enumerate(bases):
                if b in "<>":
                    continue
                reverse = b in ",#" or b.islower()
                base = ref if b in ".," else "*" if b in "*#" else b.upper()
                reads.append((qnames[j], base, reverse, ord(quals[j]) - 33, ord(mqs[j]) - 33,
                              int(bps[j]), int(rlens[j]) if rlens[j].isdigit() else 0,
                              differences(des[j], rlens[j])))
        table[pos] = (ref, reads)
    proc.wait()
    return table


def reads(part, level, name):
    sites = f"{W}/analysis/sites/{part}.{level}.{name}.txt"
    os.makedirs(f"{W}/analysis/reads", exist_ok=True)
    out_path = f"{W}/analysis/reads/{part}.{level}.{name}.tsv"
    if not os.path.exists(sites):
        return
    crams = lambda lv: sorted(f"{W}/inputs/{lv}/{name}/{x}" for x in os.listdir(f"{W}/inputs/{lv}/{name}")
                              if x.endswith(".cram"))
    low = pileup(crams(level), sites)
    full = pileup(crams("full"), sites)
    with open(out_path + ".partial", "w") as out:
        out.write("part\tlevel\taccession\tpos\tref\tlow_reads\tfull_only_reads\n")
        for line in open(sites):
            pos = int(line.split()[1])
            ref, low_reads = low.get(pos, ("N", []))
            _, full_reads = full.get(pos, ("N", []))
            in_low = {r[0] for r in low_reads}
            rest = [r for r in full_reads if r[0] not in in_low]
            fmt = lambda rs: ";".join(f"{r[1]},{'-' if r[2] else '+'},{r[3]},{r[4]},{r[5]},{r[6]},{r[7]},{r[0][-14:]}"
                                      for r in rs) or "."
            out.write(f"{part}\t{level}\t{name}\t{pos}\t{ref}\t{fmt(low_reads)}\t{fmt(rest)}\n")
    os.replace(out_path + ".partial", out_path)


if __name__ == "__main__":
    if sys.argv[1] == "extract":
        extract(sys.argv[2])
    elif sys.argv[1] == "reads":
        reads(*sys.argv[2:5])
    else:
        sys.exit(__doc__)
