"""why a 0/1 of k1 is absent in kX: removed by the duplication filter in either place, or by its own likelihood/QUAL"""
import sys,collections,subprocess; sys.path.insert(0,"/Users/jose/devel/pop_var_caller-lanes-het/tmp/scripts")
from cmp import W,REF
def load(p,ds):
    d={}
    for l in subprocess.run(f"bcftools norm -m -any -f {REF[ds[:2]]} {p} 2>/dev/null | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t[%GT\t%PL]\n'",shell=True,capture_output=True,text=True).stdout.splitlines():
        c,p_,r,a,f,g,pl=l.split("\t"); d[(c,p_,r,a)]=(f,sum(x=="1" for x in g.replace("|","/").split("/")),pl)
    return d
for ds in("tom30","tom18"):
  for m in("def","fit"):
    A=load(f"{W}/runs/tag/{ds}/k1/{m}.vcf.gz",ds)
    for k in("k4a","k4b"):
        B=load(f"{W}/runs/tag/{ds}/{k}/{m}.vcf.gz",ds); c=collections.Counter()
        for key,(f,g,pl) in A.items():
            if f=="PASS" and g==1:
                y=B.get(key)
                if y is None: c["lost: no record (likelihood or QUAL)"]+=1
                elif y[0]!="PASS": c["lost: filter "+y[0]]+=1
        for key,(f,g,pl) in B.items():
            if f=="PASS" and g==1:
                y=A.get(key)
                if y is None: c["gained: no record in k1"]+=1
                elif y[0]!="PASS": c["gained: filtered in k1 "+y[0]]+=1
        print(ds,m,k,dict(c))
