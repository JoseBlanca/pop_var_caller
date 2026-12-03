import gzip,bisect,collections,sys
cats=collections.defaultdict(list)
for l in open("/Users/jose/devel/pop_var_caller-dvgap-indel/tmp/typed_cat.bed"):
    c,s,e,k=l.split(); cats[c].append((int(s),int(e),k))
for c in cats: cats[c].sort()
def cat(c,p):
    L=cats.get(c,[]); i=bisect.bisect_right(L,(p,10**12))-1; best=None
    for j in range(max(0,i-3),min(len(L),i+3)):
        s,e,k=L[j]
        if s-5<p<=e+5:
            if best is None or k.startswith("ssr"): best=k
    return best or "none"
want=sys.argv[1]
for k in ("tp","fp"):
    n=collections.Counter()
    with gzip.open(sys.argv[2]+f"/{k}.vcf.gz","rt") as fh:
        for l in fh:
            if l[0]=="#": continue
            f=l.split("\t")
            if not (len(f[3])!=1 or any(len(a)!=1 for a in f[4].split(","))): continue
            if cat(f[0],int(f[1]))!=want: continue
            fm=dict(zip(f[8].split(":"),f[9].strip().split(":")))
            gt=fm["GT"].replace("|","/"); gq=int(fm.get("GQ","0") or 0)
            ad=[int(x) for x in fm.get("AD","0").split(",") if x!="."]
            alt=max(ad[1:]) if len(ad)>1 else 0
            q=float(f[5])
            n[(gt, "Q<30" if q<30 else ("Q30-100" if q<100 else "Q100+"))]+=1
    print(k, sorted(n.items()))
