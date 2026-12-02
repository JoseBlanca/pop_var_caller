"""Bases at one position per sample, split by base quality (>=20 / <20). usage: bases_at.py chrom pos sample..."""
import glob, sys, collections, pysam
REF='/Users/jose/genomes/s_lycopersicum/4.00/S_lycopersicum_chromosomes.4.00.fa'
c, pos = sys.argv[1], int(sys.argv[2]); want=set(sys.argv[3:])
for p in sorted(glob.glob('/Users/jose/devel/pop_var_caller/benchmarks/tomato1/crams/*.bench.cram')):
    af = pysam.AlignmentFile(p, reference_filename=REF)
    sms = {rg['SM'] for rg in af.header.to_dict().get('RG', [])}
    for sm in sms & want:
        counts = collections.Counter()
        for col in af.pileup(c, pos-1, pos, truncate=True, stepper='nofilter', ignore_overlaps=False, min_base_quality=0):
            for r in col.pileups:
                a = r.alignment
                if a.get_tag('RG') if False else False: pass
                if a.is_duplicate or a.is_secondary or a.is_supplementary or a.mapping_quality < 20 or r.is_del or r.is_refskip: continue
                rg_sm = [x['SM'] for x in af.header.to_dict()['RG'] if x['ID']==a.get_tag('RG')][0]
                if rg_sm != sm: continue
                b = a.query_sequence[r.query_position]; q = a.query_qualities[r.query_position]
                counts[(b, 'hi' if q >= 20 else 'lo')] += 1
        print(sm, dict(sorted(counts.items())))
