"""costs.py DATASET SPLIT BUILD...: psp bytes, and instructions, seconds and peak memory of each step"""
import re,sys,os,glob
R="/Users/jose/devel/pop_var_caller-lanes-fix/tmp/runs"
def t(f):
    s=open(f).read(); g=lambda p:float(re.search(p,s)[1])
    return g(r"(\d+)\s+instructions")/1e9, g(r"([\d.]+) real"), g(r"(\d+)\s+maximum res")/1e6
ds,k,*bs=sys.argv[1:]
for b in bs:
    d=f"{R}/{b}/{ds}/{k}"; row=[f"psp {sum(map(os.path.getsize,glob.glob(d+'/psp/*.psp')))/1e6:.2f} MB"]
    for n in ("gen","est","def","fit"):
        if os.path.exists(f"{d}/{n}.out"):
            i,s,m=t(f"{d}/{n}.out"); row.append(f"{n} {i:.0f} G {s:.0f} s {m:.0f} MB")
    print(ds,k,b," | ".join(row))
