"""cmp.py BASE OTHER [list]: per sample genotype, compare PL of the two runs at records with the same alleles."""
import sys
from collections import Counter
def load(p):
    recs={};names=None;n=0
    for l in open(p):
        if l.startswith("##"):continue
        f=l.rstrip("\n").split("\t")
        if l.startswith("#"):names=f[9:];continue
        recs.setdefault((f[0],int(f[1]),f[3],f[4]),f)
    return names,recs
names,A=load(sys.argv[1]);_,B=load(sys.argv[2])
show=len(sys.argv)>3
def g(f,i):
    return dict(zip(f[8].split(":"),f[9+i].split(":")))
c=Counter();flat=Counter();gt=Counter();rec=Counter();rows=[]
def margin(pl): # second smallest
    s=sorted(pl);return s[1] if len(s)>1 else 0
print("records only in base",len([k for k in A if k not in B]),"only in other",len([k for k in B if k not in A]))
qd=[]
for k,a in A.items():
    b=B.get(k)
    if b is None:continue
    multi=len(k[2])>1 or any(len(x)>1 for x in k[3].split(","))
    touched=False
    rec["all"]+=1;rec["multi"]+=multi
    for i,s in enumerate(names):
        x=g(a,i);y=g(b,i)
        if "PL" not in x or x["PL"]=="." or y.get("PL",".")==".":continue
        P=[int(v) for v in x["PL"].split(",")];Q=[int(v) for v in y["PL"].split(",")]
        dp=int(x["DP"]) if x["DP"]!="." else 0
        ad=sum(int(v) for v in x["AD"].split(",")) if x.get("AD",".")!="." else 0
        if dp==0:continue
        c["with reads"]+=1;c["with reads multi"]+=multi
        if max(P)==0 and ad>0:
            flat["flat, AD>0"]+=1
            flat["  of them not flat in other"]+= max(Q)>0
            if show:rows.append((k,s,x,y,a[7].split(";")[0:0],"STR" if "STR" in a[7] else ""))
        if P!=Q:c["PL differs"]+=1;c["PL differs, multi"]+=multi
        mp,mq=margin(P),margin(Q)
        if mq>=10 and mp<=mq/2:c["margin halved or worse (other>=10)"]+=1;touched=True
        if mq>=20 and mp<10:c["margin <10 where other >=20"]+=1
        if mq>=10 and mp==0:c["margin 0 where other >=10"]+=1
        if mp>=10 and mq<=mp/2:c["REVERSE: margin halved in other"]+=1
        bp,bq=P.index(min(P)),Q.index(min(Q))
        if bp!=bq and max(mp,mq)>0 :c["most likely genotype differs"]+=1
        ga,gb=x["GT"].replace("|","/"),y["GT"].replace("|","/")
        if sorted(ga.split("/"))!=sorted(gb.split("/")):
            gt[(ga,gb)]+=1
    rec["with a halved sample"]+=touched
    try:
        qa,qb=float(a[5]),float(b[5]);rec["QUAL +>10%"]+=qb>1.1*qa;rec["QUAL ->10%"]+=qb<0.9*qa
    except ValueError:pass
print(dict(rec));
for k in c:print("  ",k,c[k])
print("  ",dict(flat));print("   GT changes",sum(gt.values()),gt.most_common(12))
for r in rows:
    k,s,x,y,_,t=r
    print("\t".join([f"{k[0]}:{k[1]}",k[2][:30]+">"+k[3][:30],s,"DP="+x["DP"],"AD="+x["AD"],"PL="+x["PL"][:30],"GT="+y["GT"],"->PL="+y["PL"][:40],t]))
