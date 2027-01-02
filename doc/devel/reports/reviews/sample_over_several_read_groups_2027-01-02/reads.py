import sys,pysam
bam,c,p=sys.argv[1],sys.argv[2],int(sys.argv[3])
b=pysam.AlignmentFile(bam); out=[]
for col in b.pileup(c,p-1,p,truncate=True,min_base_quality=0,stepper="nofilter",max_depth=10000,ignore_overlaps=False):
    for r in col.pileups:
        a=r.alignment
        if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail or r.query_position is None: continue
        out.append((a.query_sequence[r.query_position],a.get_tag("RG"),a.mapping_quality,a.query_qualities[r.query_position],abs(a.template_length),a.get_tag("NM") if a.has_tag("NM") else -1))
for o in sorted(out): print(*o)
