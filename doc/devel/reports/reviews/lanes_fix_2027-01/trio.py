"""trio.py COHORT SPEC(build/name)...: vcfeval of each sample of the trio, against the first spec"""
import subprocess,sys,os
W="/Users/jose/devel/pop_var_caller-lanes-fix/tmp"; G="/Users/jose/devel/pop_var_caller/benchmarks/giab/mendelian"
SDF=subprocess.run("ls -d ~/genomes/h_sapiens/gca_grch38/*.sdf",shell=True,capture_output=True,text=True).stdout.strip()
def q(p,f): return subprocess.run(["bcftools","query","-f",f,p],capture_output=True,text=True,check=True).stdout.splitlines()
def ev(ds,spec,m,s):
    b,k=spec.split("/"); o=f"{W}/eval2/trio/{b}.{ds}.{k}.{m}.{s}"
    if not os.path.exists(o+"/done"):
        os.makedirs(W+"/eval2/trio",exist_ok=True)
        subprocess.run(["/Users/jose/devel/tools/rtg-tools-3.13/rtg","vcfeval","-T","2","-t",SDF,"-b",f"{G}/vcf/{s}_GRCh38_1_22_v4.2.1_benchmark.trio_common_random_100.vcf.gz","-c",f"{W}/runs/{b}/{ds}/{k}/{m}.vcf.gz","-e",G+"/bed/trio_common_evaluable.random_100.seed42.bed","--output-mode=annotate","-f","QUAL","-o",o,"--sample",f"{BS[s]},{s}"],env=dict(os.environ,RTG_MEM="3G"),check=True,capture_output=True)
    T={};F=set()
    for l in q(o+"/baseline.vcf.gz","%CHROM\t%POS\t%REF\t%ALT\t%INFO/BASE\t[%GT]\n"):
        c,p,r,a,x,g=l.split("\t"); g=g.replace("|","/").split("/"); T[(c,p,r,a)]=(x,"het" if g[0]!=g[-1] else "hom")
    for l in q(o+"/calls.vcf.gz","%CHROM\t%POS\t%REF\t%ALT\t%INFO/CALL\n"):
        *k,x=l.split("\t")
        if x in("FP","FP_CA"): F.add(tuple(k))
    return T,F
BS={s:q(f"{G}/vcf/{s}_GRCh38_1_22_v4.2.1_benchmark.trio_common_random_100.vcf.gz","[%SAMPLE]\n")[0] for s in("HG002","HG003","HG004")}
ds,*specs=sys.argv[1:]
for m in("def","fit"):
    for s in BS:
        base=None
        for spec in specs:
            T,F=ev(ds,spec,m,s); ok={z:{k for k,v in T.items() if v[0]=="TP" and v[1]==z} for z in("het","hom")}; n={z:sum(v[1]==z and v[0]!="IGN" and v[0]!="OUT" for v in T.values()) for z in ok}
            if base is None: base=(ok,F)
            print(ds,m,s,spec," | ".join(f"{z} {len(ok[z])}/{n[z]} -{len(base[0][z]-ok[z])}+{len(ok[z]-base[0][z])}" for z in ok),f"| false {len(F)} -{len(base[1]-F)}+{len(F-base[1])}",flush=True)
