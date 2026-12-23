import os, sys, pickle, numpy as np
from collections import defaultdict, Counter
D = os.path.join(sys.argv[1], '')
I = pickle.load(open(D + 'idx.pkl', 'rb')); pieces = I['pieces']; pidx = I['pidx']; N = len(pieces)
P = pickle.load(open(D + 'prep1.pkl', 'rb')); utg_piece = P['utg_piece']
grp = pickle.load(open(D + 'chromgrp.pkl', 'rb'))['grp']
pr = np.array([I['piece_reads'][p] for p in pieces], dtype=np.float64)
gw = defaultdict(Counter)
for u, rs in P['bb_rows'].items():
    i = pidx[utg_piece[u]]
    for (b, s, e, m) in rs:
        g = grp.get(b)
        if g is not None: gw[i][g] += m
pg = np.full(N, -1, np.int32)
for i, c in gw.items(): pg[i] = c.most_common(1)[0][0]
W = np.load(D + 'Mloc_W.npy'); R = np.load(D + 'Mloc_R.npy')
np.fill_diagonal(W, 0.); np.fill_diagonal(R, 0.)
lam = float(open(D + 'Mloc_lam.txt').read())
tw = np.abs(W).sum(); tr = R.sum()
rows = []
for g in sorted(set(pg[pg >= 0])):
    ix = np.where(pg == g)[0]
    w = np.abs(W[np.ix_(ix, ix)]).sum(); r = R[np.ix_(ix, ix)].sum()
    rows.append((g, len(ix), pr[ix].sum(), w, r))
rt = pr.sum(); sw = sum(x[3] for x in rows); sr = sum(x[4] for x in rows)
print('lam %.6f  sum|W| %.6g  sumR %.6g  lam*sumR/sum|W| %.3f' % (lam, tw, tr, lam * tr / tw))
print('within groups: |W| %.1f%%  R %.1f%%  lam*R/|W| %.3f' % (100 * sw / tw, 100 * sr / tr, lam * sr / sw))
print('group\tpaths\treads%\t|W|%\tR%\tlamR/|W|')
for g, n, rd, w, r in sorted(rows, key=lambda x: -x[2]):
    if rd / rt < 0.002: continue
    print('%d\t%d\t%.1f\t%.1f\t%.1f\t%.3f' % (g, n, 100 * rd / rt, 100 * w / tw, 100 * r / tr, lam * r / w if w > 0 else float('nan')))
