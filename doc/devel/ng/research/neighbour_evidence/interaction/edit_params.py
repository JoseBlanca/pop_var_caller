"""Write a parameters file with each sample's F, or each library's contamination share, replaced.

usage: edit_params.py in.toml out.toml f truth_f.tsv              (F floored at 0, capped at 0.99)
       edit_params.py in.toml out.toml contamination truth.tsv   (sample, nominal, realised share;
                                                                  libraries not listed get 0)
"""
import re
import sys

src, dst, what, table = sys.argv[1:5]
values = {}
for line in open(table):
    f = line.split()
    if f:
        values[f[0]] = float(f[-1])
out, changed = [], 0
for line in open(src):
    if what == "f":
        m = re.search(r'sample = "([^"]+)", inbreeding_coefficient = \{ value = [0-9.e+-]+', line)
        if m and m.group(1) in values:
            v = min(max(values[m.group(1)], 0.0), 0.99)
            line = re.sub(r"(inbreeding_coefficient = \{ value = )[0-9.e+-]+", rf"\g<1>{v!r}", line)
            changed += 1
    else:
        m = re.search(r'library = "([^"]+)", measurement = \{ share_of_reads_from_another_sample = [0-9.e+-]+', line)
        if m:
            v = values.get(m.group(1), 0.0)
            line = re.sub(r"(share_of_reads_from_another_sample = )[0-9.e+-]+", rf"\g<1>{v!r}", line)
            changed += 1
    out.append(line)
open(dst, "w").write("".join(out))
print(f"{dst}: {changed} rows replaced", file=sys.stderr)
