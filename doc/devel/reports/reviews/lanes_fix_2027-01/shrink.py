"""shrink.py IN OUT K: pull each floor to the sample's mean with the weight of K misplaced reads; K=inf gives all the mean"""
import re,sys
i,o,K=sys.argv[1:]; K=float(K); s=open(i).read()
n={m[1]:float(m[2]) for m in re.finditer(r'read_group = (\d+), mapq_part = 26, mate = "in_place", chance = \S+, warrant = "\w+", reads = (\S+)',s)}
r=re.compile(r'(read_group = (\d+), top_mapq[^\n]*?)floor = (\S+), foreign_share = (\S+),')
f={m[2]:(float(m[3]),float(m[4])) for m in r.finditer(s)}
R=sum(f[g][0]*n[g] for g in f)/sum(n[g] for g in f)
def sub(m):
    fl,sh=float(m[3]),float(m[4]); g=m[2]
    new=R if K==float('inf') else (fl*n[g]+K)/(n[g]+K/R)
    return f'{m[1]}floor = {new:.17g}, foreign_share = {sh/fl*new:.17g},'
open(o,'w').write(r.sub(sub,s)); print(o,f"mean {R*1e4:.3g}e-4")
