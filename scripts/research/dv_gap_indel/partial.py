import sys, collections
rows=[l.rstrip("\n").split("\t") for l in open(sys.argv[1]) if not l.startswith("#") and "not_built" not in l and "too_quiet" not in l]
loci=collections.OrderedDict()
for r in rows[1:]:
    key=(r[0],r[1],r[2])
    loci.setdefault(key,[]).append(r)
targets=set()
for l in open(sys.argv[2]):
    f=l.split("\t"); targets.add((f[0],int(f[1])))
tot=collections.Counter()
for key,rs in loci.items():
    kind=[r for r in rs if r[3]=="locus"]
    if not kind or kind[0][6] not in ("repeat_bundle","repeat_segment","ssr","repeat_tract") and "repeat" not in kind[0][6]: continue
    c,s,e=key[0],int(key[1]),int(key[2])
    if not any(t[0]==c and s-3<=t[1]<=e+3 for t in targets): continue
    alle=[(r[5],r[6]) for r in rs if r[3]=="allele" and r[6].startswith("kept_as_candidate")]
    alleles=[a for a,_ in alle]
    gt=[r[6] for r in rs if r[3]=="genotype"]
    comp=collections.Counter(); part=collections.Counter()
    for r in rs:
        if r[3]!="evidence": continue
        seq=r[5]; n=int(r[6]); w="complete" if "witness=complete" in r[7] else "partial"
        if w=="complete":
            comp[alleles.index(seq) if seq in alleles else "other"]+=n
        else:
            fit=tuple(i for i,a in enumerate(alleles) if a.startswith(seq) or a.endswith(seq))
            part[fit]+=n
    tot["sites"]+=1
    for k,v in comp.items(): tot[("complete",k)]+=v
    for k,v in part.items(): tot[("partial",k)]+=v
    if len(sys.argv)>3: print(c,s,gt,dict(comp),dict(part),[len(a) for a in alleles])
for k,v in sorted(tot.items(),key=str): print(k,v)
