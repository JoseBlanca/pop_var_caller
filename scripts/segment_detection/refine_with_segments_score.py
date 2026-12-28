"""score.py: simulated cohorts, genotypes against the truth, the sites the final filter keeps. Sites: carriers inside the segments detected
as theirs, carriers in the part of the duplication left outside, everything else. SNPs and indels together, after bcftools norm."""
import subprocess,json,sys
from collections import Counter,defaultdict
from multiprocessing import Pool
S=[f"C{i:02d}" for i in range(1,31)]
def norm(p,ref,f):
    r=subprocess.run(["bash","-c",f"bcftools view {f} {p} | bcftools norm -f {ref} -m -any 2>/dev/null | bcftools query -f '%POS\\t%REF\\t%ALT[\\t%GT]\\n'"],capture_output=True,text=True); assert r.returncode==0,r.stderr
    return (l.split("\t") for l in r.stdout.splitlines())
def dose(g):
    a=g.replace("|","/").split("/"); return None if "." in a else sum(x=="1" for x in a)
def job(x):
    k,d,a=x; ref=f"sim/{k}/reference.fa"; D=f"sim/{k}.{d}"; plan=json.load(open(f"sim/{k}/plan.json")); dups=[g for g in plan["segments"] if g["kind"]=="duplication"]
    seg=defaultdict(list)
    for l in open(f"{D}/{'cmd' if k.startswith('out') else 'indel'}/segments.txt"):
        f=l.split("\t")
        if f[0]=="duplicated": seg[f[1]].append((int(f[3]),int(f[4])))
    T={(int(f[0]),f[1],f[2]):[dose(g) for g in f[3:]] for f in norm(f"sim/{k}/truth.vcf.gz",ref,"-s "+",".join(S)) if f[2]!="*"}
    C={(int(f[0]),f[1],f[2]):[dose(g) for g in f[3:]] for f in norm(f"{D}/{a}/calls.vcf.gz",ref,"-i 'FILTER=\"PASS\" || FILTER=\".\"'") if f[2]!="*"}
    o=defaultdict(Counter)
    for q in T.keys()|C.keys():
        p=q[0]; t=T.get(q,[0]*30); c=C.get(q,[0]*30); hd=[g for g in dups if g["start"]<p<=g["end"]]
        for i,s in enumerate(S):
            pl="in its segments" if any(u<=p<=v for u,v in seg[s]) else "duplication left outside" if any(g["state"][s] for g in hd) else "elsewhere"
            r,b=t[i],c[i]; e=("./. ref" if r==0 else "./. variant") if b is None else "right" if r==b and r else "right ref" if r==b else "false het" if r==0 and b==1 else "false hom" if r==0 else "missed" if b==0 else "wrong gt"
            o[pl][e]+=1
    return x,o
J=[(k,d,a) for d in("3x","10x") for k in("old","new","outlow","outhigh") for a in("plain","keep","fill","noseg")]
E=["right","missed","wrong gt","./. variant","false het","false hom","right ref","./. ref"]
with Pool(16) as p: R=p.map(job,J,1)
for pl in("in its segments","duplication left outside","elsewhere"):
    print("\n##",pl); print("%-20s"%"",*("%11s"%e for e in E))
    for x,o in R: print("%-20s"%".".join(x),*("%11d"%o[pl][e] for e in E))
