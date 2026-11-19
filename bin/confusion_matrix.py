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
import sys
from collections import defaultdict, Counter
import numpy as np
from scipy.optimize import linear_sum_assignment

TRU, AS = sys.argv[1], sys.argv[2]
K = int(sys.argv[3]) if len(sys.argv) > 3 else 4

best = {}
for l in open(TRU):
    p = l.split('\t')
    if len(p) < 12: continue
    t = p[5]
    if '_' not in t: continue
    c, h = t.rsplit('_', 1)
    if not h.isdigit() or int(h) > K: continue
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
P = [100*corr[j]/CM[:,j].sum() for j in range(K) if CM[:,j].sum()]
R = [100*corr[i]/CM[i].sum()   for i in range(K) if CM[i].sum()]
acc = 100*corr.sum()/NT; mp, mr = np.mean(P), np.mean(R)
print(f"\n  Acc  {acc:.1f}   (diagonal {int(corr.sum()):,} / {int(NT):,})")
print(f"  Prec {mp:.1f}   per class: {' '.join(f'{x:.1f}' for x in P)}")
print(f"  Rec  {mr:.1f}   per class: {' '.join(f'{x:.1f}' for x in R)}")
print(f"  F1   {2*mp*mr/(mp+mr):.1f}")
