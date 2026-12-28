"""repeat_evidence_beside_snps.py <full|3x> <0|1>: remaining SNP heterozygotes of the calls with segments (SRS3394598 left out),
by how many SNP and indel heterozygotes the accession has within 750 bases (itself included) and whether a heterozygous repeat is there."""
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
S,H,G,A=read("beside"); T=defaultdict(int)
for s in S:
    if s=="SRS3394598": continue
    r=sorted(p for p,_ in H[s]["str"]); h=sorted(p for k in("snp","other") for p,_ in H[s][k])
    for p,kept in H[s]["snp"]:
        n=bisect.bisect_right(h,p+750)-bisect.bisect_left(h,p-750); m=bisect.bisect_right(r,p+750)-bisect.bisect_left(r,p-750)
        c="1-2" if n<=2 else "3-5" if n<=5 else "6+"
        k="kept" if kept else "removed"; T[k,c,"all"]+=1
        if m: T[k,c,"repeat het near"]+=1
for k in sorted(T): print(d,half,*k,T[k],sep="\t")
