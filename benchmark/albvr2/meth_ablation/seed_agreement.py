import sys, pickle, itertools, numpy as np
W = sys.argv[1].rstrip('/') + '/'; K = int(sys.argv[2])
Wm = np.load(W + 'Mloc_W.npy', mmap_mode='r')
ix = pickle.load(open(W + 'idx.pkl', 'rb')); pid = ix['pidx']; pr = ix['piece_reads']
cg = pickle.load(open(W + 'chromgrp.pkl', 'rb')); ubb, grp = cg['ubb'], cg['grp']
n = len(pid); g = np.full(n, -1); wt = np.zeros(n)
for k, i in pid.items():
    b = ubb.get(k)
    if b is not None and b in grp: g[i] = grp[b]
    wt[i] = pr.get(k, 0)
labs = []
for s in range(1, 12):
    lab = np.zeros(n, dtype=int)
    for ln in open(W + ('arm_singleseed.tsv' if s == 1 else 'arm_seed%d.tsv' % s)):
        f = ln.split()
        if len(f) >= 3 and f[1] in pid: lab[pid[f[1]]] = int(f[2])
    labs.append(lab)
L = np.array(labs)
print('pieces %d, in a chromosome group %d, groups %d' % (n, (g >= 0).sum(), len(set(g[g >= 0]))))
num = np.zeros((11, 11)); den = np.zeros((11, 11)); pn = np.zeros((11, 11)); pd = np.zeros((11, 11))
for c in sorted(set(g[g >= 0])):
    idx = np.where(g == c)[0]
    sub = np.abs(np.asarray(Wm[np.ix_(idx, idx)])); iu = np.triu_indices(len(idx), 1); w = sub[iu]
    rel = [(L[s, idx][iu[0]] == L[s, idx][iu[1]]) for s in range(11)]
    okp = [((L[s, idx][iu[0]] > 0) & (L[s, idx][iu[1]] > 0)) for s in range(11)]
    for a, b in itertools.combinations(range(11), 2):
        ok = okp[a] & okp[b]
        num[a, b] += (w[ok] * (rel[a][ok] == rel[b][ok])).sum(); den[a, b] += w[ok].sum()
        x, y = L[a, idx], L[b, idx]; m = (x > 0) & (y > 0)
        cm = np.zeros((K, K))
        np.add.at(cm, (x[m] - 1, y[m] - 1), wt[idx][m])
        pn[a, b] += max(sum(cm[i, p[i]] for i in range(K)) for p in itertools.permutations(range(K))); pd[a, b] += cm.sum()
pairs = list(itertools.combinations(range(11), 2))
A = np.array([100 * num[a, b] / den[a, b] for a, b in pairs]); P = np.array([100 * pn[a, b] / pd[a, b] for a, b in pairs])
print('contact-weighted pair agreement, within groups, 55 seed pairs: mean %.2f  min %.2f  max %.2f' % (A.mean(), A.min(), A.max()))
print('reads in the same bin after matching labels per group, 55 seed pairs: mean %.2f  min %.2f  max %.2f' % (P.mean(), P.min(), P.max()))
