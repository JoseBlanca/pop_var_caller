"""onerg.py IN OUT SAMPLE: every read in one read group"""
import sys,pysam
i,o,s=sys.argv[1:]; f=pysam.AlignmentFile(i); d=f.header.to_dict()
d["RG"]=[dict(ID=s+".one",SM=s,LB=s,PL="ILLUMINA")]; g=pysam.AlignmentFile(o,"wb",header=d)
for r in f.fetch(until_eof=True): r.set_tag("RG",s+".one","Z"); g.write(r)
g.close(); pysam.index(o)
