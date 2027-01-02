"""Recomputes the filter's score from pvc's own dumped inputs: error 0.01 (must give pvc's score) and the repeat's stutter."""
import numpy as np
from scipy.special import gammaln, logsumexp
D=.0015; tot=(1-D)/D
def F(v,k,n):
    a,b=v*tot,(1-v)*tot
    return gammaln(k+a)+gammaln(n+b)-gammaln(k+n+tot)-(gammaln(a)+gammaln(b)-gammaln(tot))
def Nn(c,m,s): return -.5*((c-m)/s)**2-np.log(s)-.9189385332
CF=[(3,1),(4,1),(4,2),(6,1),(6,3),(8,1),(8,4)]
N=400; inv=1/(2*N); P1=np.linspace(inv,1-inv,200); w1=-np.log(P1*(1-P1)); L=np.log((1-inv)/inv); P2=1/(1+np.exp(-np.linspace(-L,L,24)))
def wr(p,f): return np.log(np.maximum([(1-p)**2+f*p*(1-p),2*p*(1-p)*(1-f),p*p+f*p*(1-p)],1e-300))
def score(c,k,t,f,s,e):
    n=t-k; c=np.clip(c,0,4); A=np.array([F(e,k,n),F(.5,k,n),F(1-e,k,n)]); d=Nn(c,1,s)
    o1=np.array([(logsumexp(A+wr(p,f),axis=0)+d).sum() for p in P1]); H1=logsumexp(o1+w1)-logsumexp(w1)
    o=np.array([logsumexp(A+wr(p,f),axis=0)+d for p in P2]); g=[]; old=[]
    car=[(T,m,Nn(c,T/2,s*np.sqrt(T/2))+F(m/T*(1-e)+(1-m/T)*e if e>.01 else m/T,k,n)) for T,m in CF]
    for q in np.linspace(.004,.6,40):
        pn=(1-q)**2+f*q*(1-q); ln,lc=np.log(pn),np.log(1-pn); no=ln.sum(); some=np.log(-np.expm1(no))
        for T,m,x in car:
            old.append(np.logaddexp(ln+A[0]+d,lc+x).sum())
            al=np.logaddexp(ln+o,lc+x).sum(1); z=-np.expm1(np.minimum(no+o.sum(1)-al,0)); v=np.where(z>0,al+np.log(np.maximum(z,1e-300)),-np.inf)-some
            g+= [(y,q,p,T,m) for y,p in zip(v,P2)]
    y=np.array([a[0] for a in g]); best=g[int(y.argmax())][1:]
    return np.logaddexp(logsumexp(y)-np.log(len(y)),logsumexp(old)-np.log(len(old)))-np.log(2)-H1,best,P1[(o1+w1).argmax()]
for l in open("dump.txt"):
    if not l.startswith("DUMP"): continue
    f=l.rstrip().split("\t"); c,k,t,F_,s=np.array([[float(x) for x in z.split(",")] for z in f[6:] if z!="."]).T
    r=k/t; lo=(r<.45)&(t>=8); e=max(.01,k[lo].sum()/t[lo].sum()) if lo.any() else .01
    a,b,p=score(c,k,t,F_,s,.01); x,b2,p2=score(c,k,t,F_,s,e)
    print("%s pvc %.1f | same inputs, 0.01: %.1f best q %.2f p %.3f T %d m %d (one-copy p %.3f) | stutter %.3f: %.1f"%(f[2],float(f[3]),a,*b,p,e,x),flush=True)
