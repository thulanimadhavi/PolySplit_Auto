#!/usr/bin/env python3
import sys
import numpy as np
from collections import namedtuple
a = namedtuple('A', 'gfa k onex')(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 4, 0.0)
K = a.k
RD, LN = {}, {}
for ln in open(a.gfa):
    if ln[0] != 'S': continue
    f = ln.split()
    for t in f[3:]:
        if t.startswith('rd:i:'): RD[f[1]] = int(t[5:])
        elif t.startswith('LN:i:'): LN[f[1]] = int(t[5:])
if not RD:
    sys.exit('[eliminate] no rd:i: depth tags in the gfa; cannot infer copy number')

ONEX = a.onex
if ONEX <= 0:
    from scipy.stats import nbinom
    us = [u for u in RD if u in LN]
    dep = np.array([RD[u] for u in us]); wl = np.array([LN[u] for u in us], float)
    wl = wl / wl.sum()
    cap = max(2, int(dep.max()) // K)
    def _ll(theta, od):
        comps = []
        for c in range(1, K + 1):
            mu = c * theta; var = max(mu * od, mu * 1.0001)
            pr = mu / var
            comps.append(nbinom.pmf(dep, mu * pr / (1 - pr), pr))
        lam = max(1.0, theta / 2.0)
        comps.append(np.exp(-dep / lam) / lam)
        P = np.array(comps); pi = np.ones(K + 1) / (K + 1)
        prev = None
        for _ in range(1000):
            num = pi[:, None] * P
            pi = ((num / (num.sum(0) + 1e-300)) * wl).sum(1); pi /= pi.sum()
            cur = float((wl * np.log((pi[:, None] * P).sum(0) + 1e-300)).sum())
            if prev is not None and cur - prev <= 1e-10 * abs(prev): break
            prev = cur
        return float((wl * np.log((pi[:, None] * P).sum(0) + 1e-300)).sum())
    mxd = int(np.percentile(dep, 99.5)); msk = dep <= mxd
    spec = np.bincount(dep[msk], weights=(wl * wl.sum())[msk], minlength=mxd + 1)
    spec = np.convolve(spec, np.ones(3) / 3.0, mode='same')
    cands = [i for i in range(2, min(cap, len(spec) - 1))
             if spec[i] >= spec[i - 1] and spec[i] > spec[i + 1]]
    if not cands:
        sys.stderr.write('[eliminate] no depth mode found, falling back to a free grid\n')
        cands = list(range(2, cap + 1))
    raw = np.bincount(dep[msk], weights=(wl * wl.sum())[msk], minlength=mxd + 1)
    pairs = []
    for t in cands:
        for od in (1.5, 2.0, 3.0, 5.0, 8.0):
            sd = np.sqrt(od * t); r = int(3 * sd) + 1
            ker = np.exp(-0.5 * (np.arange(-r, r + 1) / sd) ** 2); ker /= ker.sum()
            sm = np.convolve(raw, ker, mode='same')
            lo, hi = max(0, int(np.floor(t - sd))), min(len(sm) - 1, int(np.ceil(t + sd)))
            j = int(np.argmax(sm[lo:hi + 1]))
            if 0 < j < hi - lo: pairs.append((t, od))
    if not pairs:
        sys.stderr.write('[eliminate] no depth mode survives its own noise width; using all local maxima\n')
        pairs = [(t, od) for t in cands for od in (1.5, 2.0, 3.0, 5.0, 8.0)]
    grid = sorted(((_ll(t, od), t, od) for t, od in pairs), reverse=True)
    ONEX = float(grid[0][1])
    sys.stderr.write(f'[eliminate] 1x depth by ML ladder fit = {ONEX:.0f} '
                     f'(overdispersion {grid[0][2]}, runners-up {[t for _, t, _ in grid[1:5]]})\n')
print(f"{ONEX:.0f}")
