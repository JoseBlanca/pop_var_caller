# per accession: confident (GQ>=30) SNP genotypes carrying the alternative, het and hom, in PASS records, one build at full depth, first 6 Mb
import gzip,sys
b=sys.argv[1]; names=[l.strip() for l in open("inputs/samples.txt")]
het=[0]*63; hom=[0]*63; miss=[0]*63
with gzip.open(f"runs/A/{b}/alleles.tsv.gz","rt") as f:
    for l in f:
        c=l.rstrip("\n").split("\t")
        if int(c[0])>6000000: break
        if c[4]!="PASS" or len(c[1])!=1 or len(c[2])!=1 or c[6]==".": continue
        for i,x in enumerate(c[7:]):
            p=x.split(":")
            if p[0][0]==".": miss[i]+=1
            elif "1" in p[0] and p[1]!="." and int(p[1])>=30:
                if p[0][0]==p[0][2]: hom[i]+=1
                else: het[i]+=1
for i,n in enumerate(names): print(n,het[i],hom[i],miss[i],sep="\t")
