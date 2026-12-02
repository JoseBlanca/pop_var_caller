"""Sum the stuttering benchmark's score tables by truth and outcome. usage: stutter_sum.py name=view_dir ..."""
import sys, csv, collections
rows = collections.OrderedDict()
for arg in sys.argv[1:]:
    name, d = arg.split('=')
    for kind, f in (('segment', 'score_summary.tsv'), ('bundle', 'score_bundle_summary.tsv')):
        for r in csv.DictReader(open(f'{d}/{f}'), delimiter='\t'):
            rows.setdefault((kind, r['truth'], r['outcome']), {}).setdefault(name, 0)
            rows[(kind, r['truth'], r['outcome'])][name] += int(r['cells'])
names = [a.split('=')[0] for a in sys.argv[1:]]
print('kind\ttruth\toutcome\t' + '\t'.join(names))
for k in sorted(rows):
    print('\t'.join(k) + '\t' + '\t'.join(str(rows[k].get(n, 0)) for n in names))
