"""Score the hidden-duplication filter on GIAB panel runs made with --hidden-dup-tag.

For each run: inside the benchmark BED, every record's haplotype alleles are matched to the truth by
position, REF and ALT after trimming shared bases (a record is *true* when each non-reference allele a
sample is called carrying matches a truth record's allele at the same trimmed position). Counted:
records tagged hiddenDup that are true / false, records written PASS that are true / false, and the
flank change records (SNP/indel records that lie inside an STR record's span).
usage: panel_score.py <arm_dir>...   (each holds <sample>_<depth>/calls.vcf.gz)"""
import gzip, os, sys, glob
G = '/Users/jose/devel/pop_var_caller/benchmarks/giab/per_sample'

def trim(pos, ref, alt):
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return pos, ref, alt

def bed(path):
    out = {}
    for l in open(path):
        c, s, e = l.split()[:3]; out.setdefault(c, []).append((int(s), int(e)))
    return out

def inside(b, c, p):
    return any(s < p <= e for s, e in b.get(c, []))

def truth(sample):
    t = set()
    for l in gzip.open(f'{G}/vcf/{sample}_GRCh38_1_22_v4.2.1_benchmark.selected_100.vcf.gz', 'rt'):
        if l[0] == '#': continue
        f = l.split('\t'); p = int(f[1])
        for a in f[4].split(','):
            t.add((f[0],) + trim(p, f[3], a))
    return t

for arm in sys.argv[1:]:
    for run in sorted(glob.glob(f'{arm}/*/calls.vcf.gz')):
        sample, depth = os.path.basename(os.path.dirname(run)).split('_')
        b = bed(f'{G}/bed/{sample}_bench_azar_merged_100.bed'); t = truth(sample)
        n = dict(tag_true=0, tag_false=0, pass_true=0, pass_false=0, flank_records_written=0)
        str_spans = []
        for l in gzip.open(run, 'rt'):
            if l[0] == '#': continue
            f = l.rstrip('\n').split('\t'); c, p = f[0], int(f[1])
            info = f[7]
            is_str = ';RU=' in ';' + info or info.startswith('RU=') or ';STR' in ';' + info
            if is_str: str_spans.append((c, p, p + len(f[3]) - 1))
            if not inside(b, c, p): continue
            gt = f[9].split(':')[0].replace('|', '/').split('/')
            alts = f[4].split(',')
            called = {int(a) for a in gt if a not in '.0'}
            if not called: continue
            ok = all((c,) + trim(p, f[3], alts[i - 1]) in t for i in called)
            flagged = 'hiddenDup' in f[6]
            n[('tag_' if flagged else 'pass_') + ('true' if ok else 'false')] += 1
        log = os.path.join(os.path.dirname(run), 'pvc_calls.log')
        for line in open(log) if os.path.exists(log) else []:
            if 'flank change record(s)' in line:
                n['flank_records_written'] = int(line.split('report:')[1].split()[0])
        print(os.path.basename(arm), sample, depth, ' '.join(f'{k}={v}' for k, v in n.items()), sep='\t')
