import os, sys, pickle, numpy as np, scipy.sparse as sp
from collections import defaultdict, Counter
D = os.path.join(sys.argv[1], ''); K = int(sys.argv[2])
I = pickle.load(open(D + 'idx.pkl', 'rb')); pidx = I['pidx']; pieces = I['pieces']; N = len(pieces)
P = pickle.load(open(D + 'prep1.pkl', 'rb')); utg_piece = P['utg_piece']; bb_rows = P['bb_rows']
pr = np.array([I['piece_reads'][p] for p in pieces], dtype=np.float64)
iv = defaultdict(list); plen = np.zeros(N)
for u, rs in bb_rows.items():
    i = pidx[utg_piece[u]]
    for (b, s, e, m) in rs:
        if e > s: iv[b].append((s, e, i))
bylen = Counter(); nsets = Counter()
for b, lst in iv.items():
    ev = defaultdict(list)
    for s, e, i in lst: ev[s].append((1, i)); ev[e].append((-1, i))
    cnt = defaultdict(int); prev = None
    for x in sorted(ev):
        if prev is not None and x > prev and cnt:
            bylen[len(cnt)] += x - prev
        for d, i in ev[x]:
            cnt[i] += d
            if cnt[i] == 0: del cnt[i]
        prev = x
T = sum(bylen.values()); PT = sum(k * v for k, v in bylen.items())
cum = 0; med = None
for k in sorted(bylen):
    cum += bylen[k]
    if med is None and cum >= T / 2: med = k
print('paths %d  covered primary-contig length %.1f Mb' % (N, T / 1e6))
print('share of covered length by number of paths: ' + '  '.join('%s:%.1f' % (k, 100 * bylen[k] / T) for k in range(1, K + 1)) + '  >K:%.1f' % (100 * sum(v for k, v in bylen.items() if k > K) / T))
print('median paths per interval (length-weighted) %d; max %d' % (med, max(bylen)))
print('share of path length in intervals with one path %.1f; with more than K paths %.1f' % (100 * bylen[1] / PT, 100 * sum(k * v for k, v in bylen.items() if k > K) / PT))
grp = pickle.load(open(D + 'chromgrp.pkl', 'rb'))['grp']
gw = defaultdict(Counter)
for u, rs in bb_rows.items():
    i = pidx[utg_piece[u]]
    for (b, s, e, m) in rs:
        g = grp.get(b)
        if g is not None: gw[i][g] += m
pg = np.full(N, -1, np.int32)
for i, c in gw.items(): pg[i] = c.most_common(1)[0][0]
lam = float(open(D + 'Mloc_lam.txt').read())
M = np.load(D + 'Mloc_W.npy'); M -= lam * np.load(D + 'Mloc_R.npy')
ngrp = 0; ncomp = []; inlarge = 0; inother = 0; single = 0; small = 0
for g in sorted(set(pg[pg >= 0].tolist())):
    ng = np.where(pg == g)[0]
    if len(ng) < 2: small += pr[ng].sum(); continue
    Mg = M[np.ix_(ng, ng)]
    nc, cl = sp.csgraph.connected_components(sp.csr_matrix((np.abs(Mg) > 1e-9).astype(np.int8)), directed=False)
    sz = np.bincount(cl); big = sz.argmax()
    if sz[big] < 150: small += pr[ng].sum(); continue
    ngrp += 1; ncomp.append((int((sz >= 2).sum()), int((sz == 1).sum())))
    inlarge += pr[ng[cl == big]].sum()
    inother += pr[ng[(cl != big) & (sz[cl] >= 2)]].sum(); single += pr[ng[sz[cl] == 1]].sum()
tot = pr.sum()
print('chromosome groups with a component of 150 paths or more: %d' % ngrp)
print('components of 2 or more paths per group: ' + ' '.join(str(a) for a, b in ncomp) + ' ; unconnected paths per group: ' + ' '.join(str(b) for a, b in ncomp))
print('share of reads on paths: largest component %.2f  other components %.2f  unconnected paths %.2f  paths in small groups %.2f  paths with no group %.2f' % (100 * inlarge / tot, 100 * inother / tot, 100 * single / tot, 100 * small / tot, 100 * pr[pg < 0].sum() / tot))
