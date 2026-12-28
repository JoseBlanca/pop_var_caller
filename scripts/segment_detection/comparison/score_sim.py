"""score_sim.py <dir with new.3x ... old.30x>: genotypes against the truth, for each arm; seg's carriers' segments are read as ./.
Alleles are compared after bcftools norm. Homozygous reference in truth where a site is absent. Places: in duplications of carriers,
duplications of non-carriers, introgressed blocks, elsewhere."""
import gzip,json,subprocess,sys,os
from collections import Counter,defaultdict
from multiprocessing import Pool
R='/Users/jose/devel/pop_var_caller-dup-inbred-segments/tmp/'
def norm(path,ref,flt):
    c=f"bcftools view {flt} {path} | bcftools norm -f {ref} -m -any 2>/dev/null | bcftools query -f '%POS\\t%REF\\t%ALT[\\t%GT]\\n'"
    p=subprocess.run(['bash','-c',c],capture_output=True,text=True); assert p.returncode==0,p.stderr; return p.stdout.splitlines()
def names(path): return subprocess.run(['bcftools','query','-l',path],capture_output=True,text=True).stdout.split()
def dose(g):
    a=g.replace('|','/').split('/'); return None if '.' in a else sum(x=='1' for x in a)
def job(x):
    base,k,d,arm=x; D=f'{base}/{k}.{d}'; I=f'{R}seg/sim/{k}'; ref=I+'/reference.fa'
    plan=json.load(open(I+'/plan.json')); dup=[g for g in plan['segments'] if g['kind']=='duplication']; intr=[g for g in plan['segments'] if g['kind']=='introgression']
    S=[f'C{i:02d}' for i in range(1,31)]
    tn=names(I+'/truth.vcf.gz'); T={}
    for l in norm(I+'/truth.vcf.gz',ref,'-s '+','.join(S)):
        f=l.split('\t'); 
        if f[2]!='*': T[(int(f[0]),f[1],f[2])]=[dose(g) for g in f[3:]]
    v=f'{D}/{arm}/calls.vcf.gz'; assert names(v)==S,(names(v)[:3])
    seg=defaultdict(list)
    if arm in('seg','segtoday'):
        for l in list(open(D+'/found.duplicated.tsv'))[1:]:
            f=l.split('\t'); seg[f[0]].append((int(f[2]),int(f[3])))
    C={}
    for l in norm(v,ref,"-i 'FILTER=\"PASS\" || FILTER=\".\"'"):
        f=l.split('\t'); p=int(f[0])
        if f[2]=='*': continue
        C[(p,f[1],f[2])]=[None if any(a<=p<=b for a,b in seg[s]) else dose(g) for s,g in zip(S,f[3:])]
    out=defaultdict(Counter)
    for key in T.keys()|C.keys():
        p=key[0]; t=T.get(key,[0]*30); c=C.get(key)
        hd=[g for g in dup if g['start']<=p-1<g['end']]; hi=[g for g in intr if g['start']<=p-1<g['end']]
        for i,s in enumerate(S):
            place='carrier' if any(g['state'][s] for g in hd) else 'dup, one copy' if hd else 'introgressed' if any(g['state'][s] for g in hi) else 'elsewhere'
            a=t[i]; b=c[i] if c else 0; kind='snp' if len(key[1])==len(key[2])==1 else 'indel'
            if b is None and any(x<=p<=y for x,y in seg[s]): e='masked ref' if a==0 else 'masked variant'
            elif a==0: e='right ref' if b==0 else 'no call ref' if b is None else 'false het' if b==1 else 'false hom'
            else: e='right' if a==b else 'no call' if b is None else 'missed' if b==0 else 'het as hom' if a==1 else 'hom as het'
            out[place][e]+=1; out['ALL '+kind][e]+=1; out['ALL'][e]+=1
    fit={}
    return x,{k:dict(v) for k,v in out.items()}
if __name__=='__main__':
    base=sys.argv[1]; J=[(base,k,d,a) for k in('old','new') for d in('3x','10x','30x') for a in('today','base','seg','segtoday') if os.path.exists(f'{base}/{k}.{d}/{a}/calls.vcf.gz')]
    with Pool(3) as p: res=p.map(job,J,1)
    json.dump([[list(x[1:]),o] for x,o in res],open(base+'/scores.json','w'))
    E=['right','missed','no call','masked variant','het as hom','hom as het','false het','false hom','no call ref','masked ref']
    for place in('ALL','ALL snp','ALL indel','carrier','dup, one copy','introgressed','elsewhere'):
        print('\n##',place); print('%-14s'%'',*('%14s'%e for e in E))
        for x,o in res: print('%-14s'%'.'.join(x[1:]),*('%14d'%o.get(place,{}).get(e,0) for e in E))
