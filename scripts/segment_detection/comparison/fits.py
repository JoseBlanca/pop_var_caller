import tomllib,statistics as st,os,sys,csv
K=os.path.expanduser('~/dv-gap-day/segment-comparison'); A=os.path.expanduser('~/dv-gap-day/tomato-singletons/runs/A/')
for l,t in(('3x','principled.3x'),('full','p59f86354.full')):
    for a in('today','base','seg'):
        p=(A+t if a=='today' else f'{K}/{l}/{a}')+'/fit.toml'
        if not os.path.exists(p): continue
        T=tomllib.load(open(p,'rb')); f={r['sample']:r['inbreeding_coefficient']['value'] for r in T['inbreeding']['by_sample']}; z=T.get('autozygosity',{}).get('by_sample',[])
        print(l,a,'F quartiles',*('%.3f'%x for x in st.quantiles(f.values(),n=4)),'below .9:',sum(x<.9 for x in f.values()),'pass',sum(x['expected_switches_per_mb']<=5 and x['decided_share']>=.75 for x in z),'lowest',sorted((round(v,3),k) for k,v in f.items())[:4])
    s=list(csv.DictReader(open(f'{K}/{l}/found.samples.tsv'),delimiter='\t'))
    print(l,'detection: trusted',sum(r['trusted']=='true' for r in s),'no depth',sum(r['no_depth']!='-' for r in s),[(r['sample'],r['duplicated_bp'],r['switches_per_mb']) for r in s if r['trusted']!='true' or r['sample'][-3:] in('549','591','633')],'dup Mb',sum(int(r['duplicated_bp']) for r in s)/1e6)
