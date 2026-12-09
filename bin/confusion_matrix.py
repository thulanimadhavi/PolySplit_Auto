#!/usr/bin/env python3
"""Read-level confusion matrix for an autopolyploid read separation, with Acc/Prec/Rec/F1
derived FROM the matrix so a reader can verify every number by hand.

Rows    = the read's true reference haplotype (1..K) of its chromosome.
Columns = the haplotype predicted for it, plus 'unasg' for reads the method left out or put in a
          group the matching did not select.
Because an autopolyploid reference's haplotype numbering is arbitrary per chromosome, the one-to-one
group->haplotype matching that maximises agreement is computed PER CHROMOSOME (best K of N groups,
as in PolySplit-Allo). Both axes are then haplotype indices relative to that chromosome's own
matching, so the counts pool across chromosomes and the diagonal is 'correct'.
usage: confusion_matrix.py TRUTH_PAF ASSIGN_TSV [K]
"""
import re, sys
from collections import defaultdict, Counter
import numpy as np
from scipy.optimize import linear_sum_assignment

TRU, AS = sys.argv[1], sys.argv[2]
K = int(sys.argv[3]) if len(sys.argv) > 3 else 4

hp = re.compile(r'^(.*)_([1-9][0-9]*)$')
best = {}
for l in open(TRU):
    p = l.split('\t')
    if len(p) < 12: continue
    m = hp.match(p[5])
    if not m or int(m.group(2)) > K: continue
    c, h = m.group(1), m.group(2)
    mq = int(p[11]); b = best.get(p[0])
    if b is None or mq > b[2]: best[p[0]] = (c, int(h), mq)
truth = {r: (c, h) for r, (c, h, mq) in best.items() if mq >= 20}
del best

seen = set(); asg = {}
for l in open(AS):
    f = l.rstrip('\n').split('\t')
    if len(f) < 2 or f[0] in seen: continue
    seen.add(f[0]); asg[f[0]] = f[1]

cnt = defaultdict(Counter)
for r, (c, h) in truth.items():
    g = asg.get(r)
    if g is not None: cnt[c][(g, h)] += 1

CM = np.zeros((K, K + 1))          # last column = unassigned / unmatched group
for c, cc in cnt.items():
    groups = sorted({g for g, _ in cc}); gi = {g: i for i, g in enumerate(groups)}
    M = np.zeros((len(groups), K))
    for (g, h), v in cc.items(): M[gi[g]][h - 1] += v
    ri, ci = linear_sum_assignment(-M)
    sel = {groups[i]: j for i, j in zip(ri, ci)}     # group -> predicted hap index
    for (g, h), v in cc.items():
        if g in sel: CM[h - 1][sel[g]] += v
        else:        CM[h - 1][K] += v               # group not selected -> unassigned
# reads the method gave no group at all
nog = Counter()
for r, (c, h) in truth.items():
    if r not in asg: nog[h] += 1
for h in range(1, K + 1): CM[h - 1][K] += nog[h]

NT = CM.sum()
print(f"  evaluated reads: {int(NT):,}\n")
hdr = ''.join(f'{f"pred {j+1}":>12}' for j in range(K)) + f'{"unasg":>12}{"total":>12}'
print(f"  {'':8}{hdr}")
for i in range(K):
    row = ''.join(f'{int(CM[i][j]):>12,}' for j in range(K + 1))
    print(f"  true {i+1:<3}{row}{int(CM[i].sum()):>12,}")
print(f"  {'total':8}" + ''.join(f'{int(CM[:,j].sum()):>12,}' for j in range(K + 1)) + f"{int(NT):>12,}")

corr = np.array([CM[i][i] for i in range(K)])
# keep per-class arrays aligned by class index; a class with an empty denominator is dropped
# from its own macro average only
pc = [100*corr[j]/CM[:,j].sum() if CM[:,j].sum() else None for j in range(K)]
rc = [100*corr[i]/CM[i].sum()   if CM[i].sum()   else None for i in range(K)]
f1c = [None if (p is None or r is None or p + r == 0) else 2*p*r/(p+r)
       for p, r in zip(pc, rc)]
fmt = lambda v: ' '.join('  -  ' if x is None else f'{x:.1f}' for x in v)
mean = lambda v: np.mean([x for x in v if x is not None]) if any(x is not None for x in v) else float('nan')
acc = 100*corr.sum()/NT
print(f"\n  Acc  {acc:.1f}   (diagonal {int(corr.sum()):,} / {int(NT):,})")
print(f"  Prec {mean(pc):.1f}   per class: {fmt(pc)}")
print(f"  Rec  {mean(rc):.1f}   per class: {fmt(rc)}")
print(f"  macroF1 {mean(f1c):.1f}   per class: {fmt(f1c)}")
