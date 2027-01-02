"""cmp.py DATASET MODE [TAG_B]: genotypes of each split against the one-read-group run.
Alleles are split and normalised, so a key is one alternative allele and the value its copies."""
import sys, subprocess, collections, statistics as st, os
W="/Users/jose/devel/pop_var_caller-lanes-fix/tmp"
REF={"hg":os.path.expanduser("~/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna"),
     "to":os.path.expanduser("~/genomes/s_lycopersicum/4.00/S_lycopersicum_chromosomes.4.00.fa")}
def load(p, ds):
    q="%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/STR\t[%GT\t%AD\t%PL\t%GQ]\n"
    a=subprocess.run(f"bcftools norm -m -any -f {REF[ds[:2]]} {p} 2>/dev/null | bcftools query -f '{q}'",shell=True,capture_output=True,text=True,check=True).stdout
    d={}
    for l in a.splitlines():
        c,pos,r,al,q,f,s,gt,ad,pl,gq=l.split("\t")
        if f not in("PASS",".") or al=="*": continue
        g=gt.replace("|","/").split("/")
        v="./." if "." in g else {0:"0/0",1:"0/1",2:"1/1"}[sum(x=="1" for x in g)]
        t="STR" if s=="1" else "SNP" if len(r)==len(al) else "indel"
        d[(c,int(pos),r,al)]=(v,t,float(q) if q!="." else 0,ad,pl,gq)
    return d
if __name__=="__main__":
    ds,mode=sys.argv[1:3]
    pairs=[("base/k1","base/"+k) for k in("k2a","k4a","k4b","k8a")]+[("base/k4a","base/k4b")]
    if len(sys.argv)>3: pairs=[a.split("=") for a in sys.argv[3:]]
    for a,b in pairs:
        t1,k1=a.split("/");t2,k2=b.split("/")
        A=load(f"{W}/runs/{t1}/{ds}/{k1}/{mode}.vcf.gz",ds);B=load(f"{W}/runs/{t2}/{ds}/{k2}/{mode}.vcf.gz",ds)
        n=collections.Counter()
        for k in A.keys()|B.keys():
            x,y=A.get(k),B.get(k)
            g1=x[0] if x else "none"; g2=y[0] if y else "none"
            if {g1,g2}<={"0/0","none"}: continue
            if g1!=g2: n[((x or y)[1],f"{g1}>{g2}")]+=1
        tot=collections.Counter((v[1],v[0]) for v in A.values())
        het=lambda D,t:sum(v[0]=="0/1" and v[1]==t for v in D.values())
        print(f"{ds} {mode} {a}->{b}", "; ".join(f"{t} het {het(A,t)}->{het(B,t)} "+" ".join(f"{c}:{m}" for (tt,c),m in sorted(n.items()) if tt==t) for t in("SNP","indel","STR")))
        com=[(A[k],B[k]) for k in A.keys()&B.keys()]
        for cls in("0/1","1/1"):
            dq=[y[2]-x[2] for x,y in com if x[0]==y[0]==cls and x[1]=="SNP"]
            dg=[float(y[5])-float(x[5]) for x,y in com if x[0]==y[0]==cls and x[1]=="SNP" and "." not in(x[5],y[5])]
            if len(dq)>5:
                s=sorted(dq); print(f"    SNP {cls} n={len(dq)} dQUAL median {st.median(dq):.1f} p5 {s[len(s)//20]:.1f} p95 {s[-len(s)//20]:.1f}; dGQ mean {st.mean(dg):.2f}, |dGQ|>10: {sum(abs(x)>10 for x in dg)}")
