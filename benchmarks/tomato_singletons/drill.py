import csv,sys,collections,statistics as st
A=collections.Counter; rows=[]
acc_all=A(); acc_u=A(); fr=collections.defaultdict(list); acc_miss=A(); strand=collections.defaultdict(lambda:[0,0]); dirty=collections.defaultdict(lambda:[0,0]); ex=collections.defaultdict(list); elig=collections.defaultdict(set)
for r in csv.DictReader(open("judged.A.tsv"),delimiter="\t"):
    if r["kind"]!="snp" or r["carriers"]!="1": continue
    lv=r["level"]; t=3 if lv=="3x" else 10
    if float(r["full_depth"])<2*t: continue
    elig[lv].add(r["accession"])
    al=[a.split(",") for a in r["alt_reads"].split(";")] if r["alt_reads"]!="." else []
    alone=r["other_build_low"]!="same_call"
    g=(lv,r["build"],"alone" if alone else "shared",r["reads"])
    n=len(al)
    if n>=3:
        strand[g][1]+=1; strand[g][0]+= len({a[0] for a in al})==1
    if n:
        dirty[g][1]+=1; dirty[g][0]+= sum(int(a[3])-1>=3 for a in al)*2>n
    if r["reads"]=="U": acc_u[lv,r["build"],r["accession"]]+=1
    if r["build"]=="principled" and alone and r["reads"]=="U" and n>=3: ex[lv].append((r["pos"],r["ref"],r["alt"],r["qual"],r["accession"],r["gt"],r["gq"],r["ad"],r["rest_reads"],r["alt_reads"]))
    if r["build"]=="principled" and not alone and r["reads"]=="C":
        k="full_absent" if r["same_raw"]=="A" and r["other_raw"]=="C" else "full_called" if r["same_raw"]=="C" else None
        if k and int(r["rest_reads"])>=8:
            f=int(r["rest_alt"])/int(r["rest_reads"]); fr[lv,k].append(f)
            if k=="full_absent":
                acc_miss[lv,r["accession"]]+=1
                ex[lv+"miss"].append((r["pos"],r["ref"],r["alt"],r["qual"],r["accession"],r["gt"],r["ad"],r["rest_alt"]+"/"+r["rest_reads"]))
print({k:len(v) for k,v in elig.items()})
print("3+ alt reads: all on one strand / of");  [print(k,v) for k,v in sorted(strand.items())]
print("most alt reads have 3+ other differences / of"); [print(k,v) for k,v in sorted(dirty.items())]
for lv in("3x","10x"):
  for b in("main","principled"):
    c=sorted(((n,a) for (l,bb,a),n in acc_u.items() if l==lv and bb==b),reverse=True); print("unconfirmed by accession",lv,b,len(c),c[:6])
print("alt share of left-out reads"); [print(k,len(v),[round(x,2) for x in st.quantiles(v,n=10)]) for k,v in fr.items()]
print("missing at full by accession",acc_miss.most_common(12))
import random; random.seed(1)
for k,v in ex.items(): print(k,len(v)); [print("  ",x) for x in random.sample(v,min(7,len(v)))]
