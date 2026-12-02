"""Old rule's rounds per bin fit (two fits a bin), and logistic evaluations old vs new (new: 26 rounds,
n + 1 evaluations a round; old: n a round)."""
import sys, statistics as st
for p in sys.argv[1:]:
    rows = [l.split('\t') for l in open(p)]
    rounds = [int(r[1]) for r in rows]; n = [int(r[2]) for r in rows]
    second = rows[len(rows)//2:]  # second fit, the one the records get
    old_ev = sum(a*b for a, b in zip(rounds, n)); new_ev = sum(26*(b+1) for b in n)
    at_floor = sum(1 for r in rows if float(r[3]) <= 1.0000001e-9)
    hit_cap = sum(1 for x in rounds if x == 50)
    print(f"{p.split('/')[-1][:-4]:18s} fits {len(rows):5d} rounds median {st.median(rounds):4.1f} max {max(rounds):3d} "
          f"at-cap {hit_cap} floor-anchored {at_floor}; evals old {old_ev:,} new {new_ev:,} ({new_ev/old_ev:.1f}x)")
