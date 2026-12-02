import csv
from collections import Counter
def load(p):
    return {(r["contig"], r["start"], r["end"]): (r["period_class"], r["verdict"]) for r in csv.DictReader(open(p), delimiter="\t")}
d="30x"
o = load(f"rescore/pvc_d589b239/{d}/covering/verdicts.tsv"); n = load(f"rescore/pvc_9486bc6f/{d}/covering/verdicts.tsv")
out = open("real_losses_30x.tsv","w"); out.write("contig\tstart\tend\tclass\tverdict_after\n")
gains = open("real_gains_30x.tsv","w")
c=Counter()
for k in sorted(o):
    if o[k][0]=="flagged_truth_error": continue
    if o[k][1]=="right" and n.get(k,("","absent"))[1]!="right":
        out.write("\t".join([*k, o[k][0], n.get(k,("","absent"))[1]])+"\n"); c[(o[k][0], n.get(k,("","absent"))[1])]+=1
    if o[k][1]!="right" and n.get(k,("",""))[1]=="right":
        gains.write("\t".join([*k, o[k][0], o[k][1]])+"\n")
for k,v in sorted(c.items()): print(v,k)
