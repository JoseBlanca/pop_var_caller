#!/usr/bin/env python3
"""Check that a VCF written by pvc is well formed, record by record.

A parser such as bcftools accepts many files that are still wrong: a quality that is `nan`, a
genotype naming an allele the record does not have, an `AD` with one number too few, two records
out of order. This script reads every record and reports each kind of fault with its count and
its first three sites. It needs only the Python standard library.

    vcf_wellformed_check.py [--reference ref.fa] calls.vcf[.gz] ...

With --reference (and its .fai beside it) every REF is compared with the reference bases.
Exit status 0 when no file has a fault, 1 otherwise.

What is checked:

  header   every INFO, FORMAT and FILTER key a record uses is declared; every CHROM is a contig
  record   the column count; POS inside the contig; REF and ALT made of bases; no ALT equal to
           REF or repeated; QUAL a finite number from 0 up; records sorted by contig then POS;
           no two records with the same CHROM, POS, REF and ALT
  numbers  no `nan` or `inf` anywhere; INFO and FORMAT fields carry as many values as their
           header line declares (Number A, R, G and fixed counts)
  genotype GT names only alleles the record has; GQ is a whole number from 0 to 99; DP and AD
           are not negative; PL holds a 0 and nothing below it; GP lies in 0..1 and sums to 1
           within what three decimals a genotype allow (0.0005 a genotype); AC and AN equal
           the counts in the written genotypes
  no call  a sample that has a PL is `./.` exactly when its PL is 0 for every genotype
           (`vcf_output.md` section 7.1). A PASS record of a run with --refine-genotypes is exempt:
           refinement fills in genotypes from neighbouring sites, and leaves others `./.`

Counted and printed, but not faults: records sharing a CHROM and POS (the format allows them);
samples whose AD sums to more than DP; alternatives no called genotype carries; called genotypes that are not the most probable in GP;
genotypes called at GQ 20 or more in a sample with no reads at the record; records where no
called genotype carries an ALT.
"""
import argparse
import gzip
import math
import re
import sys
from collections import defaultdict

BASES = re.compile(r"^[ACGTN]+$")
HEADER_FIELD = re.compile(r"##(INFO|FORMAT|FILTER|contig)=<ID=([^,>]+)(.*)>")


def genotype_count(alleles, ploidy):
    return math.comb(alleles + ploidy - 1, ploidy)


class Faults:
    def __init__(self):
        self.count = defaultdict(int)
        self.first = defaultdict(list)

    def add(self, kind, where):
        self.count[kind] += 1
        if len(self.first[kind]) < 3:
            self.first[kind].append(where)


def not_finite(text):
    lowered = text.lower()
    return any(
        value.lstrip("+-") in ("nan", "inf", "infinity") for value in re.split(r"[,;=:\t|/]", lowered)
    )


def expected_values(number, alt_count, ploidy):
    if number == "A":
        return alt_count
    if number == "R":
        return alt_count + 1
    if number == "G":
        return genotype_count(alt_count + 1, ploidy)
    if number == ".":
        return None
    return int(number)


def reference_reader(path):
    index = {}
    with open(path + ".fai") as handle:
        for line in handle:
            name, length, offset, bases, width = line.split("\t")[:5]
            index[name] = (int(length), int(offset), int(bases), int(width))
    fasta = open(path, "rb")

    def fetch(contig, start, length):
        _, offset, bases, width = index[contig]
        zero = start - 1
        fasta.seek(offset + zero // bases * width + zero % bases)
        out = b""
        while len(out) < length:
            chunk = fasta.read(length - len(out) + (length // bases + 2) * (width - bases))
            if not chunk:
                break
            out += chunk.replace(b"\n", b"").replace(b"\r", b"")
        return out[:length].decode().upper()

    return fetch


def check(path, fetch):
    faults = Faults()
    notes = defaultdict(int)
    note_sites = defaultdict(list)
    declared = {"INFO": {}, "FORMAT": {}, "FILTER": {"PASS": ""}, "contig": {}}
    contig_order = {}
    samples = None
    refined = False
    records = 0
    last = (-1, 0)
    seen_here = set()
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as handle:
        for raw in handle:
            line = raw.rstrip("\n")
            if line.startswith("##"):
                if line.startswith("##neighbourEvidence=") and "ran=yes" in line:
                    refined = True
                match = HEADER_FIELD.match(line)
                if match:
                    kind, key, rest = match.groups()
                    number = re.search(r"Number=([^,>]+)", rest)
                    declared[kind][key] = number.group(1) if number else ""
                    if kind == "contig":
                        length = re.search(r"length=(\d+)", rest)
                        contig_order[key] = (len(contig_order), int(length.group(1)) if length else None)
                continue
            if line.startswith("#CHROM"):
                samples = line.split("\t")[9:]
                if len(set(samples)) != len(samples):
                    faults.add("a sample name is written twice in the header", "#CHROM")
                continue
            if samples is None:
                faults.add("a record before the #CHROM line", line[:40])
                break
            records += 1
            fields = line.split("\t")
            where = f"{fields[0]}:{fields[1]}" if len(fields) > 1 else line[:40]
            want = 8 if not samples else 9 + len(samples)
            if len(fields) != want:
                faults.add(f"a record with {len(fields)} columns where the header gives {want}", where)
                continue
            chrom, pos_text, _, ref, alt_text, qual, filters, info = fields[:8]
            if not_finite(line):
                faults.add("nan or inf in a record", where)
            if chrom not in contig_order:
                faults.add("CHROM is not a contig of the header", where)
                continue
            order, length = contig_order[chrom]
            try:
                pos = int(pos_text)
            except ValueError:
                faults.add("POS is not a whole number", where)
                continue
            if pos < 1 or (length is not None and pos + len(ref) - 1 > length):
                faults.add("the record reaches outside its contig", where)
            if (order, pos) < last:
                faults.add("records out of order", where)
            if (order, pos) != last:
                seen_here = set()
            elif records > 1:
                notes["records sharing CHROM and POS with the one before"] += 1
            last = (order, pos)
            if (ref, alt_text) in seen_here:
                faults.add("two records with the same CHROM, POS, REF and ALT", where)
            seen_here.add((ref, alt_text))
            if not BASES.match(ref):
                faults.add("REF is not made of bases", where)
            elif fetch is not None:
                if fetch(chrom, pos, len(ref)) != ref.upper():
                    faults.add("REF differs from the reference", where)
            alts = [] if alt_text == "." else alt_text.split(",")
            for alt in alts:
                if alt != "*" and not BASES.match(alt):
                    faults.add("an ALT is not made of bases", where)
                if alt == ref:
                    faults.add("an ALT equal to REF", where)
            if len(set(alts)) != len(alts):
                faults.add("an ALT written twice", where)
            if not alts:
                notes["records with no ALT"] += 1
            if qual != ".":
                try:
                    value = float(qual)
                    if not math.isfinite(value) or value < 0:
                        faults.add("QUAL is negative or not finite", where)
                    elif value > 1e6:
                        faults.add("QUAL above one million", where)
                except ValueError:
                    faults.add("QUAL is not a number", where)
            for name in filters.split(";"):
                if name != "." and name not in declared["FILTER"]:
                    faults.add(f"FILTER {name} is not declared", where)
            info_values = {}
            if info != ".":
                for entry in info.split(";"):
                    key, _, value = entry.partition("=")
                    if key in info_values:
                        faults.add(f"INFO {key} written twice", where)
                    info_values[key] = value
                    if key not in declared["INFO"]:
                        faults.add(f"INFO {key} is not declared", where)
                        continue
                    number = declared["INFO"][key]
                    if number == "0":
                        if value:
                            faults.add(f"INFO flag {key} carries a value", where)
                        continue
                    count = expected_values(number, len(alts), 2)
                    if count is not None and len(value.split(",")) != count:
                        faults.add(f"INFO {key} has the wrong number of values", where)
                    if value == "":
                        faults.add(f"INFO {key} is empty", where)
            if not samples:
                continue
            keys = fields[8].split(":")
            if len(set(keys)) != len(keys):
                faults.add("a FORMAT key written twice", where)
            for key in keys:
                if key not in declared["FORMAT"]:
                    faults.add(f"FORMAT {key} is not declared", where)
            if keys[0] != "GT":
                faults.add("GT is not the first FORMAT key", where)
            allele_copies = defaultdict(int)
            called_copies = 0
            for sample, cell in zip(samples, fields[9:]):
                here = f"{where} {sample}"
                values = cell.split(":")
                if len(values) > len(keys):
                    faults.add("a sample with more values than FORMAT keys", here)
                    continue
                if cell == "":
                    faults.add("an empty sample column", here)
                    continue
                by_key = dict(zip(keys, values))
                genotype = by_key.get("GT", ".")
                alleles = re.split(r"[/|]", genotype)
                ploidy = len(alleles)
                called = []
                for allele in alleles:
                    if allele == ".":
                        continue
                    if not allele.isdigit() or int(allele) > len(alts):
                        faults.add("GT names an allele the record does not have", here)
                    else:
                        called.append(int(allele))
                if called and len(called) != ploidy:
                    faults.add("GT half called", here)
                for allele in called:
                    allele_copies[allele] += 1
                called_copies += len(called)
                if called and by_key.get("DP") == "0":
                    quality = by_key.get("GQ", ".")
                    if quality.isdigit() and int(quality) >= 20:
                        notes["genotypes called at GQ 20 or more in a sample with no reads there"] += 1
                        if len(note_sites["DP0"]) < 3:
                            note_sites["DP0"].append(here)
                for key, value in by_key.items():
                    if key == "GT" or value == ".":
                        continue
                    if key not in declared["FORMAT"]:
                        continue
                    number = declared["FORMAT"][key]
                    count = expected_values(number, len(alts), ploidy)
                    parts = value.split(",")
                    if count is not None and len(parts) != count:
                        faults.add(f"FORMAT {key} has the wrong number of values", here)
                        continue
                    if value == "":
                        faults.add(f"FORMAT {key} is empty", here)
                        continue
                    try:
                        if key == "GQ":
                            if not (0 <= int(value) <= 99):
                                faults.add("GQ outside 0..99", here)
                        elif key == "DP":
                            if int(value) < 0:
                                faults.add("DP negative", here)
                        elif key == "AD":
                            numbers = [int(part) for part in parts if part != "."]
                            if any(number < 0 for number in numbers):
                                faults.add("AD negative", here)
                            depth = by_key.get("DP", ".")
                            if depth != "." and sum(numbers) > int(depth):
                                notes["samples whose AD sums to more than DP"] += 1
                        elif key == "PL":
                            numbers = [int(part) for part in parts if part != "."]
                            if numbers and (min(numbers) != 0):
                                faults.add("PL has no 0 or goes below it", here)
                            if numbers and not (refined and filters == "PASS"):
                                if called and not any(numbers):
                                    faults.add("a genotype called where PL is 0 for every genotype", here)
                                elif not called and any(numbers):
                                    faults.add("no genotype where PL tells the genotypes apart", here)
                        elif key == "GP":
                            numbers = [float(part) for part in parts if part != "."]
                            if any(number < 0 or number > 1 for number in numbers):
                                faults.add("GP outside 0..1", here)
                            elif (
                                len(numbers) == len(parts)
                                and abs(sum(numbers) - 1) > 0.0005 * len(numbers) + 0.0011
                            ):
                                # Three decimals a genotype: a row of n may be 0.0005 n off.
                                faults.add("GP sums to one less closely than its rounding allows", here)
                            if len(numbers) == len(parts) and len(called) == ploidy and called:
                                # VCF genotype order: the index of a sorted genotype a1<=a2<=...
                                index = sum(
                                    math.comb(allele + rank, rank + 1)
                                    for rank, allele in enumerate(sorted(called))
                                )
                                if numbers[index] < max(numbers) - 0.0015:
                                    notes["called genotypes that are not the most probable in GP"] += 1
                                    if len(note_sites["GP"]) < 3:
                                        note_sites["GP"].append(here)
                        elif key == "PS":
                            if int(value) < 1:
                                faults.add("PS below 1", here)
                    except ValueError:
                        faults.add(f"FORMAT {key} is not a number", here)
            uncarried = sum(not allele_copies[index + 1] for index in range(len(alts)))
            if 0 < uncarried < len(alts):
                notes["alternatives no called genotype carries, beside one that is carried"] += uncarried
            if alts and not any(allele_copies[index + 1] for index in range(len(alts))):
                notes["records where no called genotype carries an ALT"] += 1
            if "AN" in info_values and info_values["AN"].isdigit():
                if int(info_values["AN"]) != called_copies:
                    faults.add("AN differs from the called copies", where)
            if "AC" in info_values and alts:
                written = info_values["AC"].split(",")
                counted = [str(allele_copies[index + 1]) for index in range(len(alts))]
                if written != counted:
                    faults.add("AC differs from the called copies", where)
    if samples is None:
        faults.add("no #CHROM line", path)
    for key, label in (
        ("GP", "called genotypes that are not the most probable in GP"),
        ("DP0", "genotypes called at GQ 20 or more in a sample with no reads there"),
    ):
        if note_sites[key]:
            notes[f"{label} (first: {'; '.join(note_sites[key])})"] = notes.pop(label)
    return records, samples or [], faults, notes


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--reference")
    parser.add_argument("vcfs", nargs="+")
    arguments = parser.parse_args()
    fetch = reference_reader(arguments.reference) if arguments.reference else None
    failed = False
    for path in arguments.vcfs:
        records, samples, faults, notes = check(path, fetch)
        verdict = "FAULTS" if faults.count else "ok"
        print(f"{verdict}\t{path}\t{records} records\t{len(samples)} samples")
        for kind in sorted(faults.count):
            failed = True
            print(f"  fault: {kind}: {faults.count[kind]} (first: {'; '.join(faults.first[kind])})")
        for kind in sorted(notes):
            print(f"  note: {kind}: {notes[kind]}")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
