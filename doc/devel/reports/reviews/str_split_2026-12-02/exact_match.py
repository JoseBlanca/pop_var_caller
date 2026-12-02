"""exact_match.py <truth.vcf.gz> <calls.vcf.gz> <regions.bed> <ref.fa>: what a tool that compares
variants one at a time sees. Both files go through `bcftools norm -f ref -m -any` (split
multi-allelic records, trim, left-align) as such a pipeline would; the calls are PASS only. A
variant is the (contig, POS, REF, ALT) of an allele the sample carries. Reports, for SNPs and
indels apart: truth variants found with the same key in the calls, found with the same dosage
(copies of that allele), and call variants with no truth variant of the same key."""
import subprocess
import sys
from collections import Counter

truth, calls, bed, ref = sys.argv[1:5]


def variants(path, pass_only):
    view = f"bcftools view -T {bed} {'-f PASS,.' if pass_only else ''} {path}"
    norm = f"bcftools norm -f {ref} -m -any -c w 2>/dev/null"
    out = {}
    text = subprocess.run(f"{view} | {norm}", shell=True, capture_output=True, text=True).stdout
    for line in text.splitlines():
        if line.startswith("#"):
            continue
        f = line.split("\t")
        gt = f[9].split(":")[0].replace("|", "/").split("/")
        dose = sum(1 for x in gt if x == "1")
        if dose == 0:
            continue
        key = (f[0], int(f[1]), f[3], f[4])
        out[key] = max(out.get(key, 0), dose)
    return out


def kind(key):
    return "snp" if len(key[2]) == 1 and len(key[3]) == 1 else "indel"


t, c = variants(truth, False), variants(calls, True)
n = Counter()
for key, dose in t.items():
    k = kind(key)
    n[k, "truth"] += 1
    if key in c:
        n[k, "found"] += 1
        if c[key] == dose:
            n[k, "dose"] += 1
for key in c:
    n[kind(key), "calls"] += 1
    if key not in t:
        n[kind(key), "unmatched_calls"] += 1
for k in ("snp", "indel"):
    print(f"{k}\ttruth={n[k,'truth']}\tfound={n[k,'found']}\tsame_dose={n[k,'dose']}\tcalls={n[k,'calls']}\tcalls_unmatched={n[k,'unmatched_calls']}")
