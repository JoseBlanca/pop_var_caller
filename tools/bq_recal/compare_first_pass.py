"""Compare the first pass's per-quality rates with the prototype's (sample alone, full depth).
Phred difference = first pass minus prototype; z = difference / combined counting noise."""
import csv, math, sys
from collections import defaultdict
C = 10 / math.log(10)
proto_n = defaultdict(int); proto_m = defaultdict(int)
with open(sys.argv[1]) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["pool"] == "alone" and r["depth"] == "full":
            k = (r["sample"], int(r["quality"]))
            proto_n[k] += int(r["reads"]); proto_m[k] += int(r["disagreeing"])
print("sample      kept   q  proto_phred  pass_phred  table_phred  diff(pass-proto)  z   pass/proto bases")
with open(sys.argv[2]) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        k = (r["read_group"], int(r["quality"]))
        if k not in proto_n:
            continue
        n, m = int(r["counted_bases"]), int(r["mismatches"])
        pp = -10 * math.log10(proto_m[k] / proto_n[k]); fp = -10 * math.log10(m / n)
        tp = -10 * math.log10(float(r["table_error"]))
        sd = C * math.sqrt(1 / proto_m[k] + 1 / m)
        print(f"{k[0]} {r['kept_stated'] or 'table':>7} {k[1]:>3} {pp:11.2f} {fp:11.2f} {tp:11.2f} {fp-pp:+12.2f} {(fp-pp)/sd:+7.1f} {n/proto_n[k]:9.1f}")
