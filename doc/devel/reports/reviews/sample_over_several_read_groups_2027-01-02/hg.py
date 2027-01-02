"""hg.py DATASET TAG: HG002 against the truth, one-read-group run as the baseline.
True variants by class and zygosity: called with the right genotype in k1 and not in kX (lost), and the reverse (gained). False calls likewise."""
import sys, subprocess, collections, os
sys.path.insert(0,os.path.dirname(__file__)); from cmp import load, W, REF
ds=sys.argv[1]; specs=sys.argv[2:] or ["base/k2a","base/k4a","base/k4b","base/k8a"]
def strs():
    import bisect
    return None
def q(p,f): return subprocess.run(["bcftools","query","-f",f,p],capture_output=True,text=True,check=True).stdout.splitlines()
def cls(r,a,s): return "STR" if s else "SNP" if all(len(x)==len(r)==1 or len(x)==len(r) for x in a.split(",")) else "indel"
def ev(spec,m):
    t,k=spec.split("/"); subprocess.run([f"{W}/scripts/truth.sh",ds,k,m,t],check=True)
    d=f"{W}/eval2/{t}/{ds}/{k}.{m}"
    b={}
    for l in q(d+"/baseline.vcf.gz","%CHROM\t%POS\t%REF\t%ALT\t%INFO/BASE\t[%GT]\n"):
        c,p,r,a,x,g=l.split("\t"); g=g.replace("|","/").split("/")
        b[(c,p,r,a)]=(x,"het" if g[0]!=g[1] else "hom",cls(r,a,False))
    f={}
    for l in q(d+"/calls.vcf.gz","%CHROM\t%POS\t%REF\t%ALT\t%INFO/CALL\t%INFO/STR\t[%GT]\n"):
        c,p,r,a,x,s,g=l.split("\t"); g=g.replace("|","/").split("/")
        f[(c,p,r,a)]=(x,"het" if g[0]!=g[1] else "hom",cls(r,a,s=="1"))
    return b,f
for m in os.environ.get("MODES","def fit").split():
    B0,F0=ev("base/k1",m)
    for s in ["base/k1"]+specs:
        B,F=ev(s,m); out=[]
        for z in("het","hom"):
            for c in("SNP","indel"):
                r=[k for k,v in B0.items() if v[1:]==(z,c) and v[0] in("TP","FN","FN_CA")]
                ok0={k for k in r if B0[k][0]=="TP"}; ok={k for k in r if B[k][0]=="TP"}
                out.append(f"{z} {c} {len(ok)}/{len(r)} -{len(ok0-ok)}+{len(ok-ok0)}")
        fp=lambda F:{k:v for k,v in F.items() if v[0] in("FP","FP_CA")}
        f0,f1=fp(F0),fp(F)
        for c in("SNP","indel","STR"):
            a={k for k,v in f0.items() if v[2]==c}; b={k for k,v in f1.items() if v[2]==c}
            out.append(f"false {c} {len(b)} -{len(a-b)}+{len(b-a)}")
        print(ds,m,s,"|"," | ".join(out),flush=True)
