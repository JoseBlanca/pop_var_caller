"""cohdiff.py COHORT MODE a=b...: per sample, genotype changes between two cohort calls (alleles split)."""
import sys,subprocess,collections,os
sys.path.insert(0,os.path.dirname(__file__)); from cmp import REF,W
ds,mode,*ps=sys.argv[1:]
def load(s):
    b,k=s.split('/'); p=f"{W}/runs/{b}/{ds}/{k}/{mode}.vcf.gz"
    r=REF['hg' if ds[:2]=='tr' else 'to']
    names=subprocess.run(["bcftools","query","-l",p],capture_output=True,text=True).stdout.split()
    a=subprocess.run(f"bcftools norm -m -any -f {r} {p} 2>/dev/null | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t%INFO/STR[\t%GT]\n'",shell=True,capture_output=True,text=True,check=True).stdout
    d={n:{} for n in names}
    for l in a.splitlines():
        c,pos,r_,al,f,s_,*g=l.split('\t')
        if f not in('PASS','.') or al=='*': continue
        t='STR' if s_=='1' else 'SNP' if len(r_)==len(al) else 'indel'
        for n,x in zip(names,g):
            x=x.replace('|','/').split('/'); v='./.' if '.' in x else {0:'0/0',1:'0/1',2:'1/1'}[sum(y=='1' for y in x)]
            d[n][(c,pos,r_,al)]=(v,t)
    return d
for p in ps:
    a,b=p.split('='); A,B=load(a),load(b)
    for n in A:
        c=collections.Counter(); h=lambda D:sum(v==('0/1','SNP') for v in D[n].values())
        for k in A[n].keys()|B[n].keys():
            x,y=A[n].get(k,('none','?')),B[n].get(k,('none','?'))
            g=(x[0],y[0])
            if set(g)<={'0/0','none'} or g[0]==g[1]: continue
            if 'SNP' in (x[1],y[1]): c['>'.join(g)]+=1
        print(ds,mode,p,n,f"het SNP {h(A)}->{h(B)}",dict(c.most_common(7)),flush=True)
