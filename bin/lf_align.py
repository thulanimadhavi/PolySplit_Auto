#!/usr/bin/env python3
import os, sys, pickle, collections, itertools, numpy as np
D = os.path.join(os.environ['LF_WORK'], ''); src, dst, K = sys.argv[1], sys.argv[2], int(sys.argv[3])
MINC = float(os.environ.get('LF_ALIGN_MIN', '200'))
d = pickle.load(open(D + src + '.pkl', 'rb')); I = pickle.load(open(D + 'idx.pkl', 'rb')); pidx = I['pidx']
lab, pg, ok = d['labels'].copy(), d['pg'], d['solved']
u2p = {}
for ln in open(D + 'pieces.tsv'):
    f = ln.rstrip('\n').split('\t'); u2p[f[0]] = pidx.get(f[1])
# contacts between label k of one group and label l of another
C = collections.defaultdict(lambda: np.zeros((K, K)))
for ln in open(D + 'hic_utg_pairs.tsv'):
    u, v, c = ln.rstrip('\n').split('\t'); a, b = u2p.get(u), u2p.get(v)
    if a is None or b is None or not ok[a] or not ok[b]: continue
    ga, gb = pg[a], pg[b]
    if ga == gb or ga < 0 or gb < 0 or lab[a] >= K or lab[b] >= K: continue
    if ga > gb: a, b, ga, gb = b, a, gb, ga
    C[(ga, gb)][lab[a], lab[b]] += float(c)
perms = list(itertools.permutations(range(K)))
def best(M):
    E = np.outer(M.sum(1), M.sum(0)) / max(M.sum(), 1); X = (M - E) / np.sqrt(E + 1)
    s = sorted(((sum(X[k, p[k]] for k in range(K)), p) for p in perms), reverse=True)
    return s[0][0] - s[1][0], s[0][1]
cand = sorted(((best(M)[0], g, h) for (g, h), M in C.items() if M.sum() >= MINC), reverse=True)
comp = {}; P = {}
def find(g):
    comp.setdefault(g, g); P.setdefault(g, np.arange(K))
    while comp[g] != g: g = comp[g]
    return g
n = 0
for m, g, h in cand:
    rg, rh = find(g), find(h)
    if rg == rh: continue
    M = C[(g, h)]; Mc = np.zeros((K, K))
    for k in range(K):
        for l in range(K): Mc[P[g][k], P[h][l]] += M[k, l]
    m2, p = best(Mc)
    q = np.empty(K, dtype=int)
    for k in range(K): q[p[k]] = k
    for x in list(comp):
        if find(x) == rh: P[x] = q[P[x]]
    comp[rh] = rg; n += 1
    print('align grp %d to grp %d  contacts %d  margin %.1f' % (h, g, M.sum(), m2))
for g, p in P.items():
    ii = np.where((pg == g) & (lab < K))[0]; lab[ii] = p[lab[ii]]
d['labels'] = lab; pickle.dump(d, open(D + dst + '.pkl', 'wb'))
with open(D + dst + '.tsv', 'w') as o:
    for ln in open(D + src + '.tsv'):
        u, pc, l = ln.rstrip('\n').split('\t'); i = pidx.get(pc)
        o.write('%s\t%s\t%d\n' % (u, pc, lab[i] + 1) if i is not None else ln)
print('aligned %d group pairs' % n)
