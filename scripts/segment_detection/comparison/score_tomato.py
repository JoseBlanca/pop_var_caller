"""score_tomato.py <segment-comparison dir>  (on rick): what each arm calls, and how the 3-read calls agree with the full-depth ones.
seg: genotypes inside a carrier's own segments are read as ./."""
import subprocess,sys,os,json
from bisect import bisect_right
from collections import Counter,defaultdict
from multiprocessing import Pool
K=sys.argv[1]; A=os.path.expanduser('~/dv-gap-day/tomato-singletons/runs/A/')
V={('full','today'):A+'p59f86354.full',('3x','today'):A+'principled.3x'}
def path(l,a):
    d=V.get((l,a),f'{K}/{l}/{a}')
    for n in('calls.vcf.gz','A.vcf.gz'):
        if os.path.exists(f'{d}/{n}'): return f'{d}/{n}'
    raise SystemExit('no vcf in '+d)
def segs(l):
    s=defaultdict(list)
    for x in list(open(f'{K}/{l}/found.duplicated.tsv'))[1:]:
        f=x.split('\t'); s[f[0]].append((int(f[2]),int(f[3])))
    return {k:sorted(v) for k,v in s.items()}
def rd(x):
    l,a=x; p=path(l,a); S=subprocess.run(['bcftools','query','-l',p],capture_output=True,text=True).stdout.split(); c=Counter(); per=Counter(); d={}
    sg=segs(l) if a.startswith('seg') else {}; st=[[y[0] for y in sg.get(s,[])] for s in S]; sv=[sg.get(s,[]) for s in S]
    q=subprocess.Popen(['bcftools','query','-i','FILTER="PASS" || FILTER="."','-f','%POS\t%REF\t%ALT[\t%GT:%GQ]\n',p],stdout=subprocess.PIPE,text=True)
    for r in q.stdout:
        f=r.rstrip('\n').split('\t'); pos=int(f[0]); alts=f[2].split(',')
        if len(f[1])!=1 or len(alts)!=1 or len(alts[0])!=1 or alts[0] in '*.': continue
        g=[]
        for i,y in enumerate(f[3:]):
            gt,gq=y.split(':'); z=gt.replace('|','/').split('/'); m=False
            if st[i]:
                j=bisect_right(st[i],pos)-1; m=j>=0 and pos<=sv[i][j][1]
            if m: v='m'
            elif '.' in z: v='.'
            else: v=str(sum(w=='1' for w in z))
            hq=gq!='.' and int(gq)>=30
            c[v]+=1
            if v=='1': c['1 GQ30']+=hq; per[S[i]]+=1
            g.append(v)
        s=''.join(g)
        if '1' in s or '2' in s: c['sites']+=1; d[(pos,f[1],f[2])]=s
    q.wait(); assert q.returncode==0
    return x,(S,c,per,d)
if __name__=='__main__':
    ks=[(l,a) for l in('full','3x') for a in('today','base','seg','segtoday') if (l,a) in V or os.path.exists(f'{K}/{l}/{a}/calls.vcf.gz')]
    with Pool(6) as p: R=dict(p.map(rd,ks,1))
    S0=R[ks[0]][0]
    for k in ks: assert R[k][0]==S0,k
    print('%-12s'%'biallelic SNPs',*('%12s'%x for x in('sites','het','het GQ30','hom alt','hom ref','no call','masked')))
    for k in ks: c=R[k][1]; print('%-12s'%'.'.join(k),*('%12d'%c[x] for x in('sites','1','1 GQ30','2','0','.','m')))
    print('\n3 reads against full depth, at sites called in both; rows: full-depth genotype, columns: 3-read genotype')
    for lo in('today','base','seg','segtoday'):
        for hi in('today','base','seg','segtoday'):
            if ('3x',lo) not in R or ('full',hi) not in R: continue
            a,b=R[('full',hi)][3],R[('3x',lo)][3]; m=Counter()
            for k in a.keys()&b.keys(): m.update(zip(a[k],b[k]))
            hh=sum(m[(x,y)] for x in'012' for y in'012'); ok=sum(m[(x,x)] for x in'012')
            print(f'3x {lo} / full {hi}: shared sites {len(a.keys()&b.keys())}, only 3x {len(b.keys()-a.keys())}, both called {hh}, differ {hh-ok} ({1e4*(hh-ok)/hh:.1f} in 10,000); full hom called het {m[("0","1")]+m[("2","1")]}, full het called hom {m[("1","0")]+m[("1","2")]}, het both {m[("1","1")]}, 0<>2 {m[("0","2")]+m[("2","0")]}')
    json.dump({'.'.join(k):R[k][2] for k in ks},open(K+'/hets_per_sample.json','w'))
