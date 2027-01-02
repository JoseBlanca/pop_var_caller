"""repeat_evidence.py <full|3x> <first|second half of samples: 0/1>: tomato, SL4.0ch01:0-30 Mb.
Heterozygotes by kind (biallelic SNP, other non-repeat, tandem repeat), the sites the final filter removes included.
A) calls without segments (base): inside and outside the accession's own duplicated segments.
B) calls with segments (beside): each remaining SNP heterozygote, kept or removed by the filter, by whether the accession has a
   heterozygous repeat, or a repeat genotyped at all, within 250 / 750 / 2,500 bases. The same for the accession's homozygous
   alternative SNPs that no heterozygote is near (2,500 bases), as the background."""
import subprocess,sys,bisect
from collections import defaultdict
K="/home/joxi/dv-gap-day/segment-comparison"; d,half=sys.argv[1],int(sys.argv[2])
dup=defaultdict(list)
for l in open(f"{K}/{d}/beside/segments.txt"):
    f=l.split("\t")
    if f[0]=="duplicated": dup[f[1]].append((int(f[3]),int(f[4])))
def read(run):
    v=f"{K}/{d}/{run}/calls.vcf.gz"; S=subprocess.run(["bcftools","query","-l",v],capture_output=True,text=True).stdout.split()
    S=S[half::2]
    H={s:{"snp":[],"other":[],"str":[]} for s in S}; G={s:[] for s in S}; A={s:[] for s in S}
    q=subprocess.Popen(["bcftools","query","-s",",".join(S),"-i","FILTER=\"PASS\" || FILTER~\"hiddenDup\" || FILTER~\"foreignDiff\"","-f","%POS\t%REF\t%ALT\t%FILTER\t%INFO/STR\t%INFO/REPSTART[\t%GT]\n",v],stdout=subprocess.PIPE,text=True)
    for l in q.stdout:
        f=l.rstrip("\n").split("\t"); p=int(f[0]); k="str" if f[4]=="1" or f[5]!="." else "snp" if len(f[1])==1==len(f[2]) and f[2] not in "*." else "other"
        kept=f[3]=="PASS"
        for s,g in zip(S,f[6:]):
            a,b=g.replace("|","/").split("/") if g[0]!="." else (".",".")
            if a==".": continue
            if k=="str": G[s].append(p)
            if a!=b: H[s][k].append((p,kept))
            elif k=="snp" and a!="0": A[s].append(p)
    return S,H,G,A
def near(v,p,w):
    i=bisect.bisect_left(v,p-w); return i<len(v) and v[i]<=p+w
S,H,G,A=read("base"); T=defaultdict(int); bp=0
for s in S:
    iv=sorted(dup[s]); st=[a for a,_ in iv]; bp+=sum(b-a+1 for a,b in iv)
    inn=lambda p:(lambda i:i>=0 and iv[i][1]>=p)(bisect.bisect_right(st,p)-1)
    for k in H[s]:
        for p,_ in H[s][k]: T["in" if inn(p) else "out",k]+=1
    for p in G[s]: T["in" if inn(p) else "out","str genotyped"]+=1
    # duplicated segments with no SNP or indel heterozygote but a repeat one
    a=sorted(p for k in("snp","other") for p,_ in H[s][k]); r=sorted(p for p,_ in H[s]["str"])
    for x,y in iv:
        T["seg","all"]+=1; e=near(a,(x+y)//2,(y-x)//2+1); f=near(r,(x+y)//2,(y-x)//2+1); T["seg",f"snp/indel het {e}, repeat het {f}"]+=1
for k in sorted(T): print(d,half,"A",*k,T[k],sep="\t")
print(d,half,"A","bp","in",bp,sep="\t"); print(d,half,"A","bp","out",30000000*len(S)-bp,sep="\t")
S,H,G,A=read("beside"); T=defaultdict(int)
for s in S:
    r=sorted(p for p,_ in H[s]["str"]); g=sorted(G[s]); h=sorted(p for k in("snp","other") for p,_ in H[s][k])
    for k in H[s]:
        for p,kept in H[s][k]: T["hets",k,"kept" if kept else "removed"]+=1
    for name,P in(("kept",[p for p,x in H[s]["snp"] if x]),("removed",[p for p,x in H[s]["snp"] if not x]),("background",[p for p in A[s] if not near(h,p,2500)])):
        o="SRS3394598" if s=="SRS3394598" else "others"
        for p in P:
            T["n",name,o]+=1
            for w in(250,750,2500): T[f"repeat genotyped within {w}",name,o]+=near(g,p,w); T[f"repeat het within {w}",name,o]+=near(r,p,w)
for k in sorted(T): print(d,half,"B",*k,T[k],sep="\t")
