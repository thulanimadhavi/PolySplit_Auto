import sys
from collections import defaultdict, Counter
import numpy as np
from scipy.optimize import linear_sum_assignment
tt, rs, sp, fai, K = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5])

truth = {}
for l in open(tt):
    f = l.rstrip('\n').split('\t'); truth[f[0]] = (f[1], int(f[2]))
votes = defaultdict(Counter)
nread = 0
for l in open(rs):
    f = l.rstrip('\n').split('\t')
    if len(f) < 2: continue
    t = truth.get(f[0])
    if t is None: continue
    votes[f[1]][t] += 1; nread += 1
del truth

L = {}
for l in open(fai):
    f = l.split('\t'); L[f[0]] = int(f[1])
putg_total = sum(L.values())

bin = {}
for l in open(sp):
    f = l.rstrip('\n').split('\t')
    if len(f) >= 3: bin[f[0]] = f[2]
labelled_bp = sum(L.get(u, 0) for u in bin)

by = defaultdict(list)
no_truth_bp = 0; chim_bp = 0; chim_num = 0.0; vote_num = 0; vote_den = 0
for u, g in bin.items():
    v = votes.get(u)
    bp = L.get(u, 0)
    if not v: no_truth_bp += bp; continue
    (c, h), n = v.most_common(1)[0]
    tot = sum(v.values())
    vote_num += n; vote_den += tot
    cshare = sum(x for (cc, hh), x in v.items() if cc == c) / tot
    chim_num += cshare * bp
    if cshare < 0.95: chim_bp += bp
    by[c].append((u, g, h, bp))

tot_bp = ok_bp = 0
per = []
for c, rows in sorted(by.items()):
    gs = sorted({g for _, g, _, _ in rows}); gi = {g: i for i, g in enumerate(gs)}
    M = np.zeros((len(gs), K))
    for _, g, h, bp in rows: M[gi[g]][h - 1] += bp
    ri, ci = linear_sum_assignment(-M)
    hit = M[ri, ci].sum(); s = M.sum()
    tot_bp += s; ok_bp += hit
    per.append((c, len(rows), s / 1e6, 100 * hit / s if s else 0))

print(f"p_utg unitigs                : {len(L):,}  ({putg_total/1e6:,.1f} Mb)")
print(f"unitigs labelled by step 7   : {len(bin):,}  ({labelled_bp/1e6:,.1f} Mb, {100*labelled_bp/putg_total:.1f}% of p_utg)")
print(f"  of those, no truth reads   : {no_truth_bp/1e6:,.1f} Mb")
print(f"  graded                     : {tot_bp/1e6:,.1f} Mb")
print(f"read-vote agreement on the majority label : {100*vote_num/max(vote_den,1):.1f}%")
print(f"mean share of a unitig's reads on its majority chromosome (length weighted): {100*chim_num/max(tot_bp,1):.2f}%")
print(f"graded length on unitigs where that share is under 95%: {chim_bp/1e6:,.1f} Mb ({100*chim_bp/max(tot_bp,1):.1f}%)\n")
print(f"UNITIG {K}-WAY ACCURACY, by length")
print(f"  over graded unitig length  : {100*ok_bp/max(tot_bp,1):.2f}%")
print(f"  over all labelled length   : {100*ok_bp/max(labelled_bp,1):.2f}%")
print(f"  over all p_utg length      : {100*ok_bp/max(putg_total,1):.2f}%\n")
print(f"  {'chrom':10}{'unitigs':>10}{'Mb':>10}{'acc':>9}")
for c, n, mb, a in per: print(f"  {c:10}{n:>10,}{mb:>10.1f}{a:>8.1f}%")
