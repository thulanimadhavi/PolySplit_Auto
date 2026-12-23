import os, sys, pickle, itertools, numpy as np
from collections import defaultdict, Counter
from scipy.optimize import linear_sum_assignment
S = os.path.join(sys.argv[1], ''); K = int(sys.argv[2]); pairs = sys.argv[3:]
I = pickle.load(open(S + 'idx.pkl', 'rb')); pidx = I['pidx']
P = pickle.load(open(S + 'prep1.pkl', 'rb')); utg_piece = P['utg_piece']; nru = P['nreads_utg']
grp = pickle.load(open(S + 'chromgrp.pkl', 'rb'))['grp']
gw = defaultdict(Counter)
for u, rs in P['bb_rows'].items():
    for (b, s, e, m) in rs:
        g = grp.get(b)
        if g is not None: gw[utg_piece[u]][g] += m
pg = {p: c.most_common(1)[0][0] for p, c in gw.items()}
def load(f):
    d = {}
    for ln in open(f):
        u, pc, l = ln.rstrip('\n').split('\t'); d[u] = (pc, int(l))
    return d
def agree(fa, fb):
    A, B = load(fa), load(fb); M = defaultdict(lambda: np.zeros((K + 1, K + 1)))
    for u in set(A) & set(B):
        g = pg.get(A[u][0])
        if g is None: continue
        M[g][A[u][1], B[u][1]] += nru.get(u, 0)
    same = tot = 0.
    for g, m in M.items():
        m = m[1:, 1:] if m[0].sum() == 0 and m[:, 0].sum() == 0 else m[:K, :K]
        r, c = linear_sum_assignment(-m); same += m[r, c].sum(); tot += m.sum()
    return 100 * same / tot, tot
for pr in pairs:
    a, b = pr.split(',')
    v, t = agree(a, b); print('%s\t%s\t%.2f\t%d' % (os.path.basename(a), os.path.basename(b), v, t))
