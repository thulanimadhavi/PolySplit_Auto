#!/usr/bin/env python3
import re, sys
from collections import defaultdict, Counter
import numpy as np
from scipy.optimize import linear_sum_assignment
TRU, AS = sys.argv[1], sys.argv[2]; K = int(sys.argv[3]) if len(sys.argv) > 3 else 4
hp = re.compile(r'^(.*)_([1-9][0-9]*)$'); best = {}
for l in open(TRU):
    p = l.split('\t')
    if len(p) < 12: continue
    m = hp.match(p[5])
    if not m or int(m.group(2)) > K: continue
    mq = int(p[11]); b = best.get(p[0])
    if b is None or mq > b[2]: best[p[0]] = (m.group(1), int(m.group(2)), mq)
truth = {r: (c, h) for r, (c, h, mq) in best.items() if mq >= 20}; del best
NT = len(truth); by = defaultdict(list); groups = set(); seen = set()
for l in open(AS):
    f = l.rstrip('\n').split('\t')
    if len(f) < 2 or f[0] in seen: continue
    seen.add(f[0]); groups.add(f[1])
    if f[0] in truth: c, h = truth[f[0]]; by[c].append((f[1], h))
tot = ok = pur = 0; per = []
for c, pairs in sorted(by.items()):
    gs = sorted({g for g, _ in pairs}); gi = {g: i for i, g in enumerate(gs)}
    M = np.zeros((len(gs), K))
    for g, h in pairs: M[gi[g]][h - 1] += 1
    ri, ci = linear_sum_assignment(-M); hit = M[ri, ci].sum()
    tot += len(pairs); ok += hit; pur += M.max(1).sum(); per.append((c, len(pairs), 100 * hit / len(pairs), len(gs)))
print(f"{'chrom':8}{'reads':>10}{'4-way':>8}{'groups on chrom':>17}")
for c, n, a, g in per: print(f"{c:8}{n:>10,}{a:>7.1f}%{g:>17,}")
af = 100 * tot / NT; fw = 100 * ok / max(tot, 1)
print(f"\ntruth reads (MAPQ>=20): {NT:,}   assigned: {tot:,} ({af:.1f}%)   groups emitted: {len(groups):,}")
print(f"purity {100*pur/max(tot,1):.1f}%   four-way {fw:.1f}%   ALL-READ {af*fw/100:.1f}%")
