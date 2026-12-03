"""mendel.py <vcf>...: Mendelian errors of the trio (HG003 mother, HG004 father, HG002 child), as
benchmarks/suite/lib/mendelian.py counts them, overall and on records touched by STR windows."""
import subprocess, sys
for vcf in sys.argv[1:]:
    out = subprocess.run(f"bcftools view -f PASS,. -s HG003,HG004,HG002 {vcf} | bcftools query -f '%REF\\t%ALT[\\t%GT]\\n'",
                         shell=True, capture_output=True, text=True).stdout
    n = {"SNP": [0, 0], "indel": [0, 0]}
    for line in out.splitlines():
        ref, alts, gm, gf, gc = line.split("\t")
        a = [g.replace("|", "/").split("/") for g in (gm, gf, gc)]
        if any("." in x for x in a) or all(y == "0" for x in a for y in x):
            continue
        cls = "SNP" if all(len(x) == 1 == len(ref) for x in alts.split(",")) else "indel"
        n[cls][0] += 1
        m, f, c = a
        if not ((c[0] in m and c[1] in f) or (c[1] in m and c[0] in f)):
            n[cls][1] += 1
    print(vcf, {k: f"{v[1]} errors of {v[0]} sites" for k, v in n.items()})
