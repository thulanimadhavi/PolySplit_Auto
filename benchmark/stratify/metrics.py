import sys, argparse
from collections import defaultdict, Counter
import numpy as np
from scipy.optimize import linear_sum_assignment

ap = argparse.ArgumentParser()
ap.add_argument('truth_table'); ap.add_argument('assign'); ap.add_argument('K', type=int)
ap.add_argument('--dump')
a = ap.parse_args()
K = a.K

truth = {}
for l in open(a.truth_table):
    f = l.rstrip('\n').split('\t')
    truth[f[0]] = (f[1], int(f[2]), int(f[3]))
NT = len(truth)

seen = set(); asg = {}
for l in open(a.assign):
    f = l.rstrip('\n').split('\t')
    if len(f) < 2 or f[0] in seen: continue
    seen.add(f[0]); asg[f[0]] = f[1]
groups_emitted = len(set(asg.values()))

by = defaultdict(list)
for r, (c, h, mid) in truth.items():
    g = asg.get(r)
    if g is not None: by[c].append((r, g, h, mid))

CM = np.zeros((K, K + 1))
tot = ok = pur = 0
per_chrom = []
dump = open(a.dump, 'w') if a.dump else None
if dump: dump.write('read\tchrom\ttrue_hap\tmid\tpred_hap\tcorrect\n')
for c, rows in sorted(by.items()):
    gs = sorted({g for _, g, _, _ in rows}); gi = {g: i for i, g in enumerate(gs)}
    M = np.zeros((len(gs), K))
    for _, g, h, _ in rows: M[gi[g]][h - 1] += 1
    ri, ci = linear_sum_assignment(-M)
    sel = {gs[i]: int(j) + 1 for i, j in zip(ri, ci)}
    hit = M[ri, ci].sum()
    tot += len(rows); ok += hit; pur += M.max(1).sum()
    per_chrom.append((c, len(rows), 100 * hit / len(rows), len(gs)))
    for r, g, h, mid in rows:
        p = sel.get(g)
        if p is None: CM[h - 1][K] += 1
        else:         CM[h - 1][p - 1] += 1
        if dump: dump.write(f'{r}\t{c}\t{h}\t{mid}\t{p if p else 0}\t{1 if p == h else 0}\n')
for r, (c, h, mid) in truth.items():
    if r not in asg:
        CM[h - 1][K] += 1
        if dump: dump.write(f'{r}\t{c}\t{h}\t{mid}\t0\t0\n')
if dump: dump.close()

af = 100 * tot / NT; fw = 100 * ok / max(tot, 1)
print(f"truth reads (MAPQ>=20)      : {NT:,}")
print(f"assigned                    : {tot:,} ({af:.1f}%)")
print(f"{K}-way accuracy when assigned: {fw:.1f}%")
print(f"purity                      : {100*pur/max(tot,1):.1f}%")
print(f"ALL-READ                    : {af*fw/100:.1f}%")
print(f"groups emitted              : {groups_emitted:,}\n")

print(f"  {'':9}" + ''.join(f'{f"pred {j+1}":>12}' for j in range(K)) + f'{"unasg":>12}{"total":>12}')
for i in range(K):
    print(f"  true {i+1:<4}" + ''.join(f'{int(CM[i][j]):>12,}' for j in range(K + 1)) + f"{int(CM[i].sum()):>12,}")
print(f"  {'total':9}" + ''.join(f'{int(CM[:,j].sum()):>12,}' for j in range(K + 1)) + f"{int(CM.sum()):>12,}")

corr = np.array([CM[i][i] for i in range(K)])
pc = [100*corr[j]/CM[:,j].sum() if CM[:,j].sum() else None for j in range(K)]
rc = [100*corr[i]/CM[i].sum()   if CM[i].sum()   else None for i in range(K)]
f1c = [None if (p is None or r is None or p + r == 0) else 2*p*r/(p+r) for p, r in zip(pc, rc)]
fmt = lambda v: ' '.join('  -  ' if x is None else f'{x:.1f}' for x in v)
mn = lambda v: np.mean([x for x in v if x is not None]) if any(x is not None for x in v) else float('nan')
print(f"\n  Acc (vs all truth reads) {100*corr.sum()/CM.sum():.1f}")
print(f"  Prec    {mn(pc):.1f}   per class: {fmt(pc)}")
print(f"  Rec     {mn(rc):.1f}   per class: {fmt(rc)}")
print(f"  macroF1 {mn(f1c):.1f}   per class: {fmt(f1c)}")
print("\n  (unassigned reads sit in the unasg column: they lower recall, not precision)")
