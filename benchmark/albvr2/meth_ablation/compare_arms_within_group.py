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
def load(p):
    lab = np.zeros(n, dtype=int)
    for ln in open(W + p):
        f = ln.split()
        if len(f) >= 3 and f[1] in pid: lab[pid[f[1]]] = int(f[2])
    return lab
names = []; L = []
for s in range(1, 12):
    for t, p in (('plain', 'arm_singleseed.tsv' if s == 1 else 'arm_seed%d.tsv' % s), ('meth', 'meth_seed%d.tsv' % s), ('ctl', 'ctl_seed%d.tsv' % s)):
        names.append((s, t)); L.append(load(p))
L = np.array(L); N = len(L)
cmpn = [(3 * s + a, 3 * s + b) for s in range(11) for a, b in ((0, 1), (0, 2), (1, 2))]
num = {c: 0.0 for c in cmpn}; den = {c: 0.0 for c in cmpn}; pn = {c: 0.0 for c in cmpn}; pd = {c: 0.0 for c in cmpn}
for c in sorted(set(g[g >= 0])):
    idx = np.where(g == c)[0]
    if len(idx) < 2: continue
    sub = np.abs(np.asarray(Wm[np.ix_(idx, idx)])); iu = np.triu_indices(len(idx), 1); w = sub[iu]
    rel = [(L[s, idx][iu[0]] == L[s, idx][iu[1]]) for s in range(N)]
    okp = [((L[s, idx][iu[0]] > 0) & (L[s, idx][iu[1]] > 0)) for s in range(N)]
    for a, b in cmpn:
        ok = okp[a] & okp[b]
        num[(a, b)] += (w[ok] * (rel[a][ok] == rel[b][ok])).sum(); den[(a, b)] += w[ok].sum()
        x, y = L[a, idx], L[b, idx]; m = (x > 0) & (y > 0)
        cm = np.zeros((K, K)); np.add.at(cm, (x[m] - 1, y[m] - 1), wt[idx][m])
        pn[(a, b)] += max(sum(cm[i, p[i]] for i in range(K)) for p in itertools.permutations(range(K))); pd[(a, b)] += cm.sum()
print('seed  contact-weighted: plain-meth plain-ctl meth-ctl | reads same bin: plain-meth plain-ctl meth-ctl')
R = []
for s in range(11):
    v = [100 * num[c] / den[c] for c in cmpn[3 * s:3 * s + 3]] + [100 * pn[c] / pd[c] for c in cmpn[3 * s:3 * s + 3]]
    R.append(v); print('%4d  %.2f %.2f %.2f | %.2f %.2f %.2f' % tuple([s + 1] + v))
R = np.array(R); print('mean  %.2f %.2f %.2f | %.2f %.2f %.2f' % tuple(R.mean(0)))
print('seeds where meth is closer to plain than ctl is: contact %d of 11, reads %d of 11' % ((R[:, 0] > R[:, 1]).sum(), (R[:, 3] > R[:, 4]).sum()))
