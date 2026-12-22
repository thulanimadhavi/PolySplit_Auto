import sys, os, pickle
from collections import defaultdict, Counter
import numpy as np, scipy.sparse as sp

W, truth, C_chrom = sys.argv[1], sys.argv[2], int(sys.argv[3])
D = os.path.join(W, '')

G = pickle.load(open(D + 'chromgrp.pkl', 'rb')); ubb = G['ubb']; grp = G['grp']
tchr = {}
for ln in open(truth):
    p = ln.split('\t'); tchr[p[0]] = p[1]
tab = defaultdict(Counter); nogrp = 0; tot = 0
for ln in open(D + 'read_seg.tsv'):
    r, u = ln.rstrip('\n').split('\t')[:2]
    c = tchr.get(r)
    if c is None: continue
    tot += 1
    g = grp.get(ubb.get(u))
    if g is None: nogrp += 1; continue
    tab[g][c] += 1
big = sorted(tab, key=lambda g: -sum(tab[g].values()))[:C_chrom]
inbig = sum(sum(tab[g].values()) for g in big)
maj = sum(max(tab[g].values()) for g in big)
own = len({tab[g].most_common(1)[0][0] for g in big})
print('truth reads on unitigs %d; in a group %.2f%%; in the %d largest groups %.2f%%' % (tot, 100 * (tot - nogrp) / tot, C_chrom, 100 * inbig / tot))
print('PURITY %.2f  OWN %d of %d' % (100 * maj / inbig, own, C_chrom))
for g in big:
    n = sum(tab[g].values()); c, m = tab[g].most_common(1)[0]
    sec = tab[g].most_common(2)[1] if len(tab[g]) > 1 else ('-', 0)
    print('  grp %s reads %d majority %s %.1f%% second %s %.1f%%' % (g, n, c, 100 * m / n, sec[0], 100 * sec[1] / n))

I = pickle.load(open(D + 'idx.pkl', 'rb')); pidx = I['pidx']
P = pickle.load(open(D + 'prep1.pkl', 'rb')); utg_piece = P['utg_piece']
Cm = sp.load_npz(D + 'C.npz').tocsr()
rowsum = np.asarray(Cm.sum(1)).ravel()
rows = []
fp = open(D + 'rutg_bb.paf'); n = 0
for ln in open(D + 'rutg_on_backbone.tsv'):
    q = fp.readline().split('\t'); p = ln.rstrip('\n').split('\t'); n += 1
    assert q[0] == p[0] and q[5] == p[1].split('#')[0], n
    prim = 'tp:A:S' not in q[12:]
    if p[0] in utg_piece and int(p[3]) > int(p[2]):
        rows.append((p[1], int(p[2]), int(p[3]), pidx[utg_piece[p[0]]], prim))
assert fp.readline() == ''
def rsum(use):
    iv = defaultdict(list)
    for b, s, e, i, prim in rows:
        if use or prim: iv[b].append((s, e, i))
    Lset = defaultdict(int)
    for b, lst in iv.items():
        ev = defaultdict(list)
        for s, e, i in lst: ev[s].append((1, i)); ev[e].append((-1, i))
        cnt = defaultdict(int); prev = None
        for x in sorted(ev):
            if prev is not None and x > prev:
                S = tuple(sorted(k for k, v in cnt.items() if v > 0))
                if len(S) >= 2: Lset[S] += x - prev
            for d, i in ev[x]:
                cnt[i] += d
                if cnt[i] == 0: del cnt[i]
            prev = x
    tot = 0.0; pairs = set()
    for S, L in Lset.items():
        S = np.array(S)
        out = rowsum[S].sum() - Cm[S][:, S].sum()
        k = len(S)
        tot += L * out / k * k * (k - 1)
        if k <= 60:
            for a in range(k):
                for b2 in range(a + 1, k): pairs.add((S[a], S[b2]))
    return tot, len(Lset), sum(Lset.values()), len(pairs)
allr = rsum(True); pr = rsum(False)
nsec = sum(1 for r in rows if not r[4])
print('placements %d, secondary %d (%.1f%%)' % (len(rows), nsec, 100 * nsec / len(rows)))
print('all placements: sets %d covering %.1f Mb, pairs %d' % (allr[1], allr[2] / 1e6, allr[3]))
print('primary only  : sets %d covering %.1f Mb, pairs %d' % (pr[1], pr[2] / 1e6, pr[3]))
print('RSHARE secondary %.2f' % (100 * (1 - pr[0] / allr[0])))
