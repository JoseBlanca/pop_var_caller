"""Deal the read pairs of one sample into k read groups; change only the read-group tag.

usage: deal.py IN REF FRACTION OUTDIR SPEC...   SPEC = name:k:seed
A pair is kept when hash("depth", name) is below FRACTION, and dealt by an unrelated hash, so both mates
(and every supplementary line) of a name go together."""
import sys, hashlib, os, pysam
inp, ref, frac, outdir, *specs = sys.argv[1:]
frac = float(frac)
def h(salt, name):
    return int.from_bytes(hashlib.blake2b(f"{salt}|{name}".encode(), digest_size=8).digest(), "big")
fin = pysam.AlignmentFile(inp, reference_filename=ref, threads=2)
hdr = fin.header.to_dict()
base = hdr["RG"][0]
assert len(hdr["RG"]) == 1
outs = []
for s in specs:
    name, k, seed = s.split(":"); k = int(k)
    d = dict(hdr)
    d["RG"] = [dict(base, ID=f"{base['ID']}.{i+1}", PU=f"lane{i+1}") for i in range(k)]
    path = f"{outdir}/{name}.bam"
    outs.append((pysam.AlignmentFile(path, "wb", header=d, threads=2), [r["ID"] for r in d["RG"]], f"deal{seed}", path, [0]*k))
cut = int(frac * 2**64)
for r in fin.fetch(until_eof=True):
    n = r.query_name
    if frac < 1 and h("depth", n) >= cut: continue
    for o, ids, salt, _, cnt in outs:
        u = h(salt, n) % 1000; i = u // 2 + 1 if u < 48 else 0
        r.set_tag("RG", ids[i], "Z"); cnt[i] += 1
        o.write(r)
for o, ids, _, path, cnt in outs:
    o.close(); pysam.index(path); print(path, cnt, flush=True)
