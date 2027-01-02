"""transplant.py K1.toml KX.toml OUT PARTS: give every read group of KX the numbers K1 fitted for the sample's reads as one read group.
PARTS, comma separated: floor (floor and foreign share), classes, misread, stutter"""
import sys,re
k1,kx,out,parts=sys.argv[1:]; parts=parts.split(",")
def sect(l,n):
    i=next(i for i,x in enumerate(l) if x.strip()==f"[{n}]"); j=next((j for j in range(i+1,len(l)) if re.match(r"^\[",l[j])),len(l)); return i,j
def block(l,i,j,key):
    a=next(a for a in range(i,j) if l[a].startswith(key+" = [")); b=next(b for b in range(a,j) if l[b].startswith("]")); return a,b
A=open(k1).read().split("\n"); X=open(kx).read().split("\n")
rg=lambda s:int(re.search(r"read_group = (\d+)",s)[1])
def rows(l,sec,key): i,j=sect(l,sec); a,b=block(l,i,j,key); return a,b
def replicate(sec,key):
    a,b=rows(A,sec,key); src=[x for x in A[a+1:b] if "read_group" in x]
    c,d=rows(X,sec,key); n=max(rg(x) for x in X[c+1:d] if "read_group" in x)+1
    X[c+1:d]=[re.sub(r"read_group = \d+",f"read_group = {g}",x) for g in range(n) for x in src]
if "floor" in parts:
    a,b=rows(A,"misplacement","read_groups"); s=[x for x in A[a+1:b] if "read_group" in x][0]
    f=re.search(r" floor = ([^,]+)",s)[1]; h=re.search(r"foreign_share = ([^,]+)",s)[1]
    c,d=rows(X,"misplacement","read_groups")
    for i in range(c+1,d): X[i]=re.sub(r" floor = [^,]+",f" floor = {f}",re.sub(r"foreign_share = [^,]+",f"foreign_share = {h}",X[i]))
if "strip" in parts:  # as a read group whose floor is not believed: aligner's mapping quality, no foreign share
    c,d=rows(X,"misplacement","read_groups")
    for i in range(c+1,d):
        x=re.sub(r" floor = [^,]+,","",re.sub(r" foreign_share = [^,]+,","",X[i])); X[i]=x.replace('fitted_from = "own_reads"','fitted_from = "floor_not_credible"').replace('foreign_share_from = "floor"','foreign_share_from = "none"')
    c,d=rows(X,"misplacement","classes"); X[c+1:d]=[]
if "classes" in parts: replicate("misplacement","classes")
if "misread" in parts: replicate("misread_after_runs","entries")
if "stutter" in parts: replicate("repeat_tracts","stutter_multiplier_by_read_group")
open(out,"w").write("\n".join(X))
