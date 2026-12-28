"""tom.py <full|3x> <vcf label=path> ...: tomato genotypes by whether the accession is inside its own duplicated segments; SRS3394598 apart; PASS records."""
import subprocess,sys,bisect
from collections import Counter,defaultdict
from multiprocessing import Pool
d=sys.argv[1]; dup=defaultdict(list)
for l in open(f"/home/joxi/dv-gap-day/segment-comparison/{d}/beside/segments.txt"):
    f=l.split("\t")
    if f[0]=="duplicated": dup[f[1]].append((int(f[3]),int(f[4])))
def job(x):
    n,v=x.split("="); S=subprocess.run(["bcftools","query","-l",v],capture_output=True,text=True).stdout.split(); iv=[sorted(dup[s]) for s in S]; st=[[a for a,_ in i] for i in iv]; o=Counter()
    q=subprocess.Popen(["bcftools","query","-i","FILTER=\"PASS\"","-f","%POS\t%REF\t%ALT[\t%GT]\n",v],stdout=subprocess.PIPE,text=True)
    for l in q.stdout:
        f=l.rstrip("\n").split("\t"); p=int(f[0]); k="snp" if len(f[1])==1==len(f[2]) and f[2] not in "*." else "other"; o["records",k,"",""]+=1
        for i,g in enumerate(f[3:]):
            j=bisect.bisect_right(st[i],p)-1; w="in" if j>=0 and iv[i][j][1]>=p else "out"; a=g[0]; b=g[2:]; a=g.replace("|","/").split("/")
            e="./." if a[0]=="." else "het" if a[0]!=a[1] else "ref" if a[0]=="0" else "hom alt"
            o[w,k,"SRS3394598" if S[i]=="SRS3394598" else "others",e]+=1
    return n,o
with Pool(4) as p: R=p.map(job,sys.argv[2:],1)
print(d,*[n for n,_ in R],sep="\t")
for q in sorted({k for _,o in R for k in o}): print(*q,*[o[q] for _,o in R],sep="\t")
