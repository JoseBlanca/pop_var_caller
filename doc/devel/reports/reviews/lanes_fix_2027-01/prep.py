"""prep.py KIND ...: make alignment files for the tests that deal.py does not cover. Reads only; writes BAMs under tmp/data.

lanes IN OUT FIELDS   : tag each read with the flow cell (FIELDS=3) or flow cell and lane (FIELDS=4) its name records
join OUT SAMPLE REF IN... : several runs of one accession as one sample, each run its own read group
mix OUT REF SEED SHARE WHERE HOST DONOR DONOR_KEEP : HOST is a BAM of one sample in k read groups. In the read groups
                        WHERE ("all" or a number from 1), SHARE of the pairs are dropped and as many of DONOR's put in
"""
import sys, hashlib, pysam
def h(salt, name): return int.from_bytes(hashlib.blake2b(f"{salt}|{name}".encode(), digest_size=8).digest(), "big")
def below(salt, name, p): return h(salt, name) < int(p * 2**64)
kind, *a = sys.argv[1:]
if kind == "lanes":
    src, out, n = a[0], a[1], int(a[2])
    f = pysam.AlignmentFile(src); d = f.header.to_dict(); base = d["RG"][0]
    lane = lambda r: ".".join(r.query_name.split(":")[:n])
    ids = sorted({lane(r) for r in f.fetch(until_eof=True)})
    d["RG"] = [dict(base, ID=f"{base['SM']}.{i}", PU=i) for i in ids]
    o = pysam.AlignmentFile(out, "wb", header=d)
    for r in pysam.AlignmentFile(src).fetch(until_eof=True):
        r.set_tag("RG", f"{base['SM']}.{lane(r)}", "Z"); o.write(r)
    o.close(); pysam.index(out); print(out, len(ids))
elif kind == "join":
    out, sample, ref, *src = a
    fs = [pysam.AlignmentFile(s, reference_filename=ref) for s in src]
    d = fs[0].header.to_dict(); d["RG"] = [dict(f.header.to_dict()["RG"][0], SM=sample) for f in fs]
    o = pysam.AlignmentFile(out + ".u", "wb", header=d)
    for f, g in zip(fs, d["RG"]):
        for r in f.fetch(until_eof=True): r.set_tag("RG", g["ID"], "Z"); o.write(r)
    o.close(); pysam.sort("-o", out, out + ".u"); pysam.index(out); import os; os.remove(out + ".u"); print(out)
elif kind == "mix":
    out, ref, seed, share, where, host, donor, keep = a; share, keep = float(share), float(keep)
    f = pysam.AlignmentFile(host); d = f.header.to_dict(); ids = [g["ID"] for g in d["RG"]]
    into = ids if where == "all" else [ids[int(where) - 1]]
    o = pysam.AlignmentFile(out + ".u", "wb", header=d); n = [0, 0, 0]
    for r in f.fetch(until_eof=True):
        if r.get_tag("RG") in into and below("drop" + seed, r.query_name, share): n[0] += 1; continue
        o.write(r); n[1] += 1
    g = pysam.AlignmentFile(donor, reference_filename=ref)
    # DONOR_KEEP is the donor's fraction that gives the host's depth; the donor's pairs are dealt as the host's were.
    for r in g.fetch(until_eof=True):
        q = r.query_name
        if not below("donor" + seed, q, keep * share): continue
        i = ids[h("dealdonor", q) % len(ids)]
        if i not in into: continue
        r.set_tag("RG", i, "Z"); o.write(r); n[2] += 1
    o.close(); pysam.sort("-o", out, out + ".u"); pysam.index(out); import os; os.remove(out + ".u"); print(out, "dropped, kept, added:", n)
