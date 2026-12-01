"""Stutter-aware reading of the read-bases check: which sequences a sample's reads spell are its
haplotypes, which are stutter, and which cannot be told apart.

**Stutter**, in a PCR library, is a molecule copied from a haplotype with one or more repeat units
gained or lost. Its reads spell a sequence that differs from the haplotype's by whole units of one
of the window's repeats; when that sequence is also a real allele elsewhere, its bases alone cannot
say whether the read is stutter or the sample carries the allele. What can say it is the count: a
library's stutter takes a small, roughly known share of a haplotype's reads, so far more reads
than that share are a second haplotype, and far fewer than half the reads cannot be one.

**Inputs.** For one window and one sample: every sequence its spanning reads spell, with its read
count (find_sites.py --counts-out). Sequences with fewer than two reads are dropped.

**The steps, for one sample at one window** (`genotype`):

1. Sort the sequences by read count. The strongest is a haplotype.
2. Every other sequence is compared with each stronger sequence already judged a haplotype. If it
   is that haplotype with j whole units of one repeat removed or added (|j| <= 2; `unit_change`),
   it is a **stutter candidate** of it. Its expected count as stutter is the parent's count times
   the stutter rate r for that repeat's motif length, its length in units and the step j (`Rates`).
   Two binomial tail probabilities decide, out of n = parent reads + candidate reads:
   - p_stutter = P(at least the candidate's reads | each read is stutter with probability
     r / (1 + r));
   - p_het = P(at most the candidate's reads | each read is the second haplotype with probability
     1/2).
   **Stutter** when p_stutter >= 0.001 and p_het < 0.001; **haplotype** when p_stutter < 0.001;
   **ambiguous** when both are >= 0.001 (the reads fit stutter and a heterozygote alike).
3. A sequence that is not a unit change of a stronger haplotype is a haplotype when it has at
   least a tenth of the sample's reads, and a misread otherwise (as before).
4. The genotype. Any ambiguous sequence, or three haplotypes: **ambiguous**. Two haplotypes with 3
   or more reads each: heterozygous. One haplotype: homozygous only if the reads rule out a second
   one — the most-read other sequence that is not judged stutter (one read counts) must be too
   rare for a heterozygote, P(at most that many | half the reads) < 0.05; otherwise, and with
   fewer reads, **unscored**. (This is what needs about five reads for a homozygote with no other
   read, where the earlier rule took three.)

The two cut-offs (0.001 for stutter against haplotype, 0.05 for homozygous) were chosen on the
stuttering benchmark (validate_stutter.py), which is also where they are measured; they are not
tuned on tomato or HG002.

**The stutter rates** come from the data itself (`estimate_rates`): over every window and sample
where the strongest sequence has 8 or more reads, each sequence that is a unit change of it with
at most 30% of its reads counts as stutter of it, and the rate for (motif length, units, step) is
the sum of such reads over the sum of the parents' reads. Units are binned (below 8, 8 to 11, 12 to
15, 16 or more) and a bin with fewer than 200 parent reads falls back to all units of that motif
length and step, then to a floor of 1 in 1,000. The 30% cut keeps real ±1-unit heterozygotes out
of the estimate at the price of a slight downward bias where stutter is heavy.
"""

import math
from collections import defaultdict

P_CUT = 0.001
HOM_CUT = 0.05
MIN_READS = 2
MIN_SHARE = 0.1
MAX_STEP = 2
RATE_FLOOR = 0.001


def _primitive(m):
    return all(m[:len(m) - d] != m[d:] for d in range(1, len(m)) if len(m) % d == 0)


def unit_change(parent, child):
    """(period, step, units) when `child` is `parent` with whole units of one tandem repeat removed
    (step < 0) or added (step > 0), |step| <= MAX_STEP; `units` is the parent's copies of that
    repeat. None otherwise."""
    d = len(child) - len(parent)
    if d == 0:
        return None
    longer, shorter = (child, parent) if d > 0 else (parent, child)
    k = abs(d)
    # The position where the two first differ, then every placement of the extra k bases that
    # leaves the rest equal.
    i = 0
    while i < len(shorter) and longer[i] == shorter[i]:
        i += 1
    for start in range(max(0, i - k - 6), i + 1):
        if longer[:start] + longer[start + k:] != shorter:
            continue
        extra = longer[start:start + k]
        for p in range(1, 7):
            if k % p or not _primitive(extra[:p]) or extra != extra[:p] * (k // p):
                continue
            step = k // p
            if step > MAX_STEP:
                continue
            motif = extra[:p]
            # the run of this motif in the parent around the change, in whole units
            a = start
            seq = parent
            while a - p >= 0 and seq[a - p:a] == motif:
                a -= p
            b = a
            while seq[b:b + p] == motif:
                b += p
            units = (b - a) // p
            # stutter needs a repeat: at least two copies of the motif in the parent
            if units < 2:
                continue
            return p, (step if d > 0 else -step), units
    return None


def units_bin(units):
    return "<8" if units < 8 else "8-11" if units < 12 else "12-15" if units < 16 else "16+"


class Rates:
    def __init__(self, table, coarse, num=None, den=None):
        self.table, self.coarse = table, coarse
        self.num, self.den = num or {}, den or {}

    def rate(self, period, units, step):
        key = (period, units_bin(units), step)
        if key in self.table:
            return self.table[key]
        return self.coarse.get((period, step), RATE_FLOOR)

    def rows(self):
        for key, r in sorted(self.table.items()):
            yield (*key, self.num.get(key, 0), self.den.get(key, 0), r)


FLOOR = {1: 8, 2: 6, 3: 6, 4: 6, 5: 5, 6: 4}


def tandem_runs(seq):
    """(period, units) of every pure tandem run in seq with at least the calling floor's copies."""
    out = []
    for p in range(1, 7):
        i = 0
        while i < len(seq) - p:
            j = i
            while j + p < len(seq) and seq[j] == seq[j + p]:
                j += 1
            units = (j + p - i) // p
            if units >= FLOOR[p] and _primitive(seq[i:i + p]):
                out.append((p, units))
                i = j + 1
            else:
                i += 1
    return out


def estimate_rates(windows):
    """windows: iterable of {sample: {sequence: reads}} (one dict per window)."""
    num, den = defaultdict(int), defaultdict(int)
    cnum, cden = defaultdict(int), defaultdict(int)
    steps = [s for s in range(-MAX_STEP, MAX_STEP + 1) if s]
    for per_sample in windows:
        for counts in per_sample.values():
            if not counts:
                continue
            parent, n = max(counts.items(), key=lambda kv: kv[1])
            if n < 8:
                continue
            for child, k in counts.items():
                if child == parent:
                    continue
                uc = unit_change(parent, child)
                if uc is None or k > 0.3 * n:
                    continue
                p, step, units = uc
                num[(p, units_bin(units), step)] += k
                cnum[(p, step)] += k
            # every repeat of the parent could have stuttered by every step
            for p, units in tandem_runs(parent):
                for step in steps:
                    den[(p, units_bin(units), step)] += n
                    cden[(p, step)] += n
    table = {k: max(num[k] / den[k], RATE_FLOOR) for k in den if den[k] >= 200}
    coarse = {k: max(cnum[k] / cden[k], RATE_FLOOR) for k in cden if cden[k] > 0}
    return Rates(table, coarse, num, den)


def _binom_upper(k, n, q):
    """P(X >= k), X ~ Binomial(n, q)."""
    if k <= 0:
        return 1.0
    return sum(math.comb(n, x) * q ** x * (1 - q) ** (n - x) for x in range(k, n + 1))


def _binom_lower(k, n, q):
    """P(X <= k)."""
    return sum(math.comb(n, x) * q ** x * (1 - q) ** (n - x) for x in range(0, k + 1))


def judge_candidate(parent_reads, child_reads, rate):
    """'stutter', 'haplotype' or 'ambiguous', with the two tail probabilities."""
    n = parent_reads + child_reads
    q = rate / (1 + rate)
    p_stutter = _binom_upper(child_reads, n, q)
    p_het = _binom_lower(child_reads, n, 0.5)
    if p_stutter < P_CUT:
        verdict = "haplotype"
    elif p_het < P_CUT:
        verdict = "stutter"
    else:
        verdict = "ambiguous"
    return verdict, p_stutter, p_het


def classify(counts, rates):
    """{sequence: (verdict, parent or None)} for one sample's sequences with MIN_READS or more
    reads; verdicts: haplotype, stutter, ambiguous, misread."""
    total = sum(counts.values())
    seqs = sorted((s for s, k in counts.items() if k >= MIN_READS),
                  key=lambda s: (-counts[s], s))
    out = {}
    for s in seqs:
        parents = [h for h, (v, _p) in out.items() if v in ("haplotype", "ambiguous")]
        best = None
        for h in parents:
            uc = unit_change(h, s)
            if uc is not None:
                p, step, units = uc
                v, _ps, _ph = judge_candidate(counts[h], counts[s], rates.rate(p, units, step))
                best = (v, h)
                break
        if best is not None:
            out[s] = best
        elif not out or counts[s] >= MIN_SHARE * total:
            out[s] = ("haplotype", None)
        else:
            out[s] = ("misread", None)
    return out


def genotype(counts, rates):
    """('hom'|'het', (h1, h2)) or ('ambiguous', None) or ('unscored', None), and the classes."""
    cls = classify(counts, rates)
    haps = [s for s, (v, _p) in cls.items() if v == "haplotype" and counts[s] >= 3]
    if any(v == "ambiguous" for v, _p in cls.values()):
        return "ambiguous", None, cls
    if len(haps) == 1:
        # Homozygous only when the reads rule out a second haplotype: the most-read other
        # sequence (whatever its count, one read included) must be too rare for a heterozygote.
        h = haps[0]
        others = [k for s, k in counts.items() if s != h and cls.get(s, ("", None))[0] != "stutter"]
        second = max(others, default=0)
        if _binom_lower(second, counts[h] + second, 0.5) >= HOM_CUT:
            return "unscored", None, cls
        return "hom", (h, h), cls
    if len(haps) == 2:
        return "het", tuple(sorted(haps)), cls
    if len(haps) > 2:
        return "ambiguous", None, cls
    return "unscored", None, cls


def read_counts(path):
    """{window: {sample: {sequence: reads}}} from find_sites.py --counts-out."""
    out = defaultdict(lambda: defaultdict(dict))
    with open(path) as fh:
        next(fh)
        for line in fh:
            w, smp, k, b = line.rstrip("\n").split("\t")
            out[w][smp][b] = int(k)
    return out
