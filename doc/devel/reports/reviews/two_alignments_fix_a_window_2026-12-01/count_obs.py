import sys, collections, statistics
# rows of inspect-psp; per (sample-file order, locus) count observations at STR loci
per = collections.defaultdict(lambda: [0,0,0,0,set()])  # complete rows, partial rows, complete reads, reads, distinct complete seqs
hdr=None; rows_str=0; rows_all=0; locus_id=0; last=None
for line in sys.stdin:
    if line.startswith('#'): continue
    f=line.rstrip('\n').split('\t')
    if f[0]=='contig': hdr={k:i for i,k in enumerate(f)}; locus_id+=1; continue
    rows_all+=1
    kind=f[hdr['locus_kind']]
    if kind=='generic' or kind=='snp_indel' : continue
    if f[hdr['observed_bases']]=='' and f[hdr['witness']]=='' : continue
    key=(locus_id,f[0],f[1],f[2])
    rows_str+=1
    e=per[key]; n=int(f[hdr['num_obs']] or 0)
    if f[hdr['witness']]=='complete':
        e[0]+=1; e[2]+=n; e[4].add(f[hdr['observed_bases']])
    else:
        e[1]+=1
    e[3]+=n
kinds=collections.Counter()
d=[len(e[4]) for e in per.values() if e[2]>0]
rows=[e[0]+e[1] for e in per.values()]
d.sort(); rows.sort()
q=lambda v,p: v[min(len(v)-1,int(p*len(v)))] if v else 0
print("str_sample_loci\t%d"%len(per))
print("distinct_complete_mean\t%.2f\tmedian\t%d\tp90\t%d\tp99\t%d"%(statistics.mean(d) if d else 0,q(d,.5),q(d,.9),q(d,.99)))
print("obs_rows_per_locus_mean\t%.2f\tp90\t%d"%(statistics.mean(rows) if rows else 0,q(rows,.9)))
print("complete_reads_share\t%.3f"%(sum(e[2] for e in per.values())/max(1,sum(e[3] for e in per.values()))))
print("str_obs_rows\t%d\tall_rows\t%d"%(rows_str,rows_all))
