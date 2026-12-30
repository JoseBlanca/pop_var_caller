"""Heterozygotes of two-allele PASS SNPs at 3 reads against the genotype of the same accession with all reads
(reference: the arm "beside" WITHOUT its segment ./., i.e. every arm is judged with the same full-depth table)."""
import subprocess
from collections import Counter
from multiprocessing import Pool
ARMS=["beside","shallow","place","share"]; OUT="SRS3394598"
def read(w):
    d,a=w; p=f"{d}/{a}/calls.vcf.gz"
    names=subprocess.run(["bcftools","query","-l",p],capture_output=True,text=True,check=True).stdout.split(); o=names.index(OUT); t={}
    q=subprocess.Popen(["bcftools","query","-i","FILTER=\"PASS\"","-f","%POS\t%REF\t%ALT[\t%GT]\n",p],stdout=subprocess.PIPE,text=True)
    for l in q.stdout:
        x,r,b,*g=l.rstrip("\n").split("\t")
        if len(r)!=1 or len(b)!=1 or b in "*.": continue
        t[x,b]="".join("." if "." in v else str((v[0]=="1")+(v[2]=="1")) for v in g)
    assert q.wait()==0
    return w,o,t
with Pool(8) as P: R={w:(o,t) for w,o,t in P.imap_unordered(read,[(d,a) for a in ARMS for d in("full","3x")])}
def split(x,y,o):
    c={"out":Counter(),"rest":Counter()}
    for i,(g,h) in enumerate(zip(x,y)): c["out" if i==o else "rest"][g,h]+=1
    return c
for truth in("beside","share"):
    print("full-depth genotypes from",truth)
    F=R["full",truth][1]
    for a in ARMS:
        o,t=R["3x",a]; T={"out":Counter(),"rest":Counter()}
        for k,f in F.items():
            s=t.get(k) or "-"*len(f)
            for n,c in split(f,s,o).items(): T[n].update({z:v for z,v in c.items() if "1" in z})
        for k,s in t.items():
            if k not in F:
                for i,g in enumerate(s):
                    if g=="1": T["out" if i==o else "rest"]["-","1"]+=1
        for n in T:
            print(a,n,"het at 3x that with all reads are:",{z[0]:v for z,v in sorted(T[n].items()) if z[1]=="1"},"| het with all reads that at 3x are:",{z[1]:v for z,v in sorted(T[n].items()) if z[0]=="1"})
