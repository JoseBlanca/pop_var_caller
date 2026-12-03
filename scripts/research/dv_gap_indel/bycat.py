import gzip,bisect,collections,sys
cats=collections.defaultdict(list)
for l in open("/Users/jose/devel/pop_var_caller-dvgap-indel/tmp/typed_cat.bed"):
    c,s,e,k=l.split(); cats[c].append((int(s),int(e),k))
for c in cats: cats[c].sort()
def cat(c,p):
    L=cats.get(c,[]); i=bisect.bisect_right(L,(p,10**12))-1
    best=None
    for j in range(max(0,i-3),min(len(L),i+3)):
        s,e,k=L[j]
        if s-5<p<=e+5:
            if best is None or (k.startswith("ssr")): best=k
    return best or "none"
D="/Users/jose/devel/pop_var_caller/tmp/dv_gap/data/calls"
paths=sys.argv[1:]
order=["ssr_locus","ssr_bundle","satellite","generic<=50","generic51-100","generic>100bp","none"]
print("set".ljust(40)," ".join(o[:13].rjust(13) for o in order))
for p in paths:
    n=collections.Counter()
    with gzip.open(p,"rt") as fh:
        for l in fh:
            if l[0]=="#": continue
            f=l.split("\t")
            if len(f[3])!=1 or any(len(a)!=1 for a in f[4].split(",")):
                n[cat(f[0],int(f[1]))]+=1
    lab="/".join(p.split("/")[-5:-2]) if "dv_gap/data" in p else "/".join(p.split("/")[-6:-2])
    print(lab.ljust(40)," ".join(str(n[o]).rjust(13) for o in order))
