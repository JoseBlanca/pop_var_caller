import gzip,collections,bisect,sys
D="/Users/jose/devel/pop_var_caller/tmp/dv_gap/data/calls"
def recs(p):
    with gzip.open(p,"rt") as fh:
        for l in fh:
            if l[0]!="#": yield l.rstrip("\n").split("\t")
def isind(f): return len(f[3])!=1 or any(len(a)!=1 for a in f[4].split(","))
def idx(p, pred=lambda f: True):
    by=collections.defaultdict(list)
    for f in recs(p):
        if pred(f): by[f[0]].append((int(f[1]),int(f[1])+len(f[3])-1))
    for c in by: by[c].sort()
    return by
def near(by,c,s,e,pad=5):
    L=by.get(c,[]); i=bisect.bisect_left(L,(s-pad-3000,))
    return any(x[1]>=s-pad and x[0]<=e+pad for x in L[i:i+400])
d=sys.argv[1]; A=sys.argv[2]; B=sys.argv[3]
def base(x): return x+"/" if x.startswith("/") else f"{D}/{d}/{x}/score_HG002/"
for a,b in ((A,B),(B,A)):
    bfp=idx(base(b)+"vcfeval_genotype/fp.vcf.gz"); bfn=idx(base(b)+"vcfeval_genotype/fn.vcf.gz")
    n=collections.Counter()
    for f in recs(base(a)+"vcfeval_genotype/fp.vcf.gz"):
        if not isind(f): continue
        c,s=f[0],int(f[1]); e=s+len(f[3])-1
        ok = not near(bfp,c,s,e) and not near(bfn,c,s,e)
        n["STR" if ";STR;" in ";"+f[7]+";" else "gen", ok]+=1
    print(f"{a.split('/')[-2] if a.startswith('/') else a} indel false calls: {sum(n.values())}; where the other caller is right: STR {n['STR',True]} generic {n['gen',True]}")
