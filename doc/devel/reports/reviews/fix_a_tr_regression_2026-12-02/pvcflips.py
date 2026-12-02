import csv, sys
from collections import Counter
def load(p):
    return {(r["contig"], r["start"], r["end"]): (r["period_class"], r["verdict"]) for r in csv.DictReader(open(p), delimiter="\t")}
for depth in ("5x","10x","30x","50x"):
    o_t = load(f"rescore/pvc_d589b239/{depth}/tract/verdicts.tsv"); n_t = load(f"rescore/pvc_9486bc6f/{depth}/tract/verdicts.tsv")
    o_c = load(f"rescore/pvc_d589b239/{depth}/covering/verdicts.tsv"); n_c = load(f"rescore/pvc_9486bc6f/{depth}/covering/verdicts.tsv")
    keys = set(o_t) & set(n_t)
    R = lambda d,k: d.get(k,("", "absent"))[1] == "right"
    c = Counter()
    for k in keys:
        cls = o_t[k][0]
        if cls == "flagged_truth_error": continue
        tf = (R(o_t,k), R(n_t,k)); cf = (R(o_c,k), R(n_c,k))
        c[(cls, "tract", tf)] += 1; c[(cls, "cover", cf)] += 1
        if tf == (True, False): c[(cls, "R->W tract, covering:", cf)] += 1
        if tf == (False, True): c[(cls, "W->R tract, covering:", cf)] += 1
    print("==", depth)
    for cls in ("homopolymer","period2plus"):
        for mode in ("tract","cover"):
            print(cls, mode, "R->W", c[(cls,mode,(True,False))], "W->R", c[(cls,mode,(False,True))])
    for k,v in sorted(c.items()):
        if "covering:" in k[1]: print("  ", v, k)
