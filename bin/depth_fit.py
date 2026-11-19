#!/usr/bin/env python3
"""1x read depth from the r_utg rd:i: tags: ML negative-binomial ladder over the length-weighted depth
spectrum, candidates restricted to modes that survive smoothing at their own noise width. Identical code
to v5 bin/eliminate.py (XJD 20, potato 23, AlBVR2 37). Prints the value on stdout.
usage: depth_fit.py GFA [K]"""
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
    # A copy-number ladder is a mixture of K negative-binomial components with means
    # 1..K times a single theta, plus a decaying component for the fragmented low-depth
    # tips. Fit theta and the overdispersion jointly by likelihood on the length-weighted
    # depths. Peak-picking and harmonic-product methods both fail: the tips carry so much
    # mass at low depth that they win. On potato this returns theta=22, overdispersion 1.5,
    # with 21 and 23 next, a smooth likelihood surface around the answer.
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
        # EM to convergence rather than a fixed count; cap is a safety stop only
        prev = None
        for _ in range(1000):
            num = pi[:, None] * P
            pi = ((num / (num.sum(0) + 1e-300)) * wl).sum(1); pi /= pi.sum()
            cur = float((wl * np.log((pi[:, None] * P).sum(0) + 1e-300)).sum())
            if prev is not None and cur - prev <= 1e-10 * abs(prev): break
            prev = cur
        return float((wl * np.log((pi[:, None] * P).sum(0) + 1e-300)).sum())
    # The fundamental must be a MODE of the length-weighted depth spectrum. Searching a
    # free grid lets the fit alias down to a sub-harmonic: on alfalfa a free grid returns
    # 17 when the true ladder is 37/73, because it can put its 2x component on the main
    # peak and let the tip component absorb the rest. Every true single-copy unitig would
    # then be called 2-copy and this whole stage would run on the wrong unitigs.
    # Restricting the candidates to local maxima removes that failure: alfalfa -> 37,
    # potato -> 23 (its free-grid answer was 22; the one-bin difference is a smoothing
    # artefact and is harmless, 66.7% vs 67.0% ALL-READ).
    mxd = int(np.percentile(dep, 99.5)); msk = dep <= mxd
    spec = np.bincount(dep[msk], weights=(wl * wl.sum())[msk], minlength=mxd + 1)
    spec = np.convolve(spec, np.ones(3) / 3.0, mode='same')
    cands = [i for i in range(2, min(cap, len(spec) - 1))
             if spec[i] >= spec[i - 1] and spec[i] > spec[i + 1]]
    if not cands:
        sys.stderr.write('[eliminate] no depth mode found, falling back to a free grid\n')
        cands = list(range(2, cap + 1))
    # A local maximum is not enough. On XinJiang DaYe the spectrum has one peak (18-23) over a
    # flat low-depth shelf and NO 2x peak, so noise bumps in the shelf (7, 11) become candidates
    # and the ladder at 7 wins: it calls the real peak 3x and uses rungs 1-2 to absorb the shelf.
    # Every single-copy unitig is then 3-copy. A real 1x component with mean theta has its own
    # sampling spread sd = sqrt(od*theta), so require theta to still be a peak at that
    # resolution: after smoothing the raw spectrum with a Gaussian of that sd, the maximum over
    # theta +/- sd must lie strictly inside the window, not on its edge (a shelf rising toward
    # some other peak). No new constant: the width comes from the model being tested.
    # XJD 7 -> 20; potato stays 23; AlBVR2 stays 37.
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
