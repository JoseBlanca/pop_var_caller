"""Histogram of net indel length inside [start,end] for reads spanning it with `pad` bases each side.
usage: uv run spanlen.py bam chrom start end [pad]"""
import subprocess, sys, re, collections

bam, c, s, e = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
pad = int(sys.argv[5]) if len(sys.argv) > 5 else 5
out = subprocess.run(["samtools", "view", "-F", "0xF04", bam, f"{c}:{s}-{e}"], capture_output=True, text=True).stdout
h = collections.Counter()
part = 0
for l in out.splitlines():
    f = l.split("\t")
    pos = int(f[3]); mq = int(f[4])
    ops = re.findall(r"(\d+)([MIDNSHP=X])", f[5])
    r = pos
    net = 0
    first_al = None
    for n, op in ops:
        n = int(n)
        if op in "M=X":
            r += n
        elif op == "D" or op == "N":
            if s - pad <= r and r + n - 1 <= e + pad:
                net -= n
            r += n
        elif op == "I":
            if s - pad <= r <= e + pad:
                net += n
    end = r - 1
    # soft clips touching the window make the read not spanning
    lead_s = ops[0][1] == "S"; trail_s = ops[-1][1] == "S"
    if pos <= s - pad and end >= e + pad and not (lead_s and pos > s - pad - 1) :
        h[(net, mq >= 20)] += 1
    else:
        part += 1
for (k, q), n in sorted(h.items()):
    print(f"net {k:+d} {'MQ>=20' if q else 'MQ<20'}: {n}")
print("partial/clipped:", part)
