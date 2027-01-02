"""floors.py P.toml...: each read group's floor and foreign share, per 10,000 reads and in %"""
import sys,tomllib
for p in sys.argv[1:]:
    m=tomllib.load(open(p,"rb")).get("misplacement",{}).get("read_groups",[])
    d={}
    for r in m: d.setdefault(r["sample"],[]).append(r)
    for s,rs in d.items():
        print("/".join(p.split("/")[-4:-1]),s,"n",len(rs),"| floor/1e4:"," ".join(f"{r['floor']*1e4:.3g}" if "floor" in r else r["fitted_from"] for r in rs[:12]),"| share %:"," ".join(f"{100*r['foreign_share']:.2g}" if "foreign_share" in r else "-" for r in rs[:12]))
