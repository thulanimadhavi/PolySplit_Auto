import os, sys, pickle, numpy as np
D = os.path.join(os.environ['LF_WORK'], '')
lam = float(sys.argv[1]); K = int(sys.argv[2]); out = sys.argv[3]; runs = sys.argv[4:]
W = np.load(D + 'Mloc_W.npy'); R = np.load(D + 'Mloc_R.npy')
np.fill_diagonal(W, 0.); np.fill_diagonal(R, 0.)
I = pickle.load(open(D + 'idx.pkl', 'rb')); pidx = I['pidx']
pr = np.array([I['piece_reads'][x] for x in I['pieces']], dtype=np.float64)
ds = [pickle.load(open(D + r + '.pkl', 'rb')) for r in runs]
base = ds[0]; pg = base['pg']; lab = base['labels'].copy(); picks = {}
for g in np.unique(pg[pg >= 0]):
    best = None
    for n, d in enumerate(ds):
        idx = np.where((pg == g) & d['solved'])[0]
        if len(idx) < 2: continue
        l = d['labels']; m = np.zeros(K); e = 0.0
        for k in range(K):
            ii = idx[l[idx] == k]; m[k] = pr[ii].sum()
            if len(ii) > 1:
                sub = np.ix_(ii, ii); e += -0.5 * float(W[sub].sum()) + lam * 0.5 * float(R[sub].sum())
        bad = int(m.sum() >= 0.002 * pr.sum() and (m > 0).sum() < K)
        if best is None or (bad, e) < best[:2]: best = (bad, e, n)
    if best is None: continue
    d = ds[best[2]]; idx = np.where(pg == g)[0]; lab[idx] = d['labels'][idx]; picks[int(g)] = runs[best[2]]
base['labels'] = lab
pickle.dump(base, open(D + out + '.pkl', 'wb'), protocol=4)
with open(D + out + '.tsv', 'w') as o:
    for ln in open(D + runs[0] + '.tsv'):
        u, pc, _ = ln.rstrip('\n').split('\t')
        o.write('%s\t%s\t%d\n' % (u, pc, lab[pidx[pc]] + 1))
print('groups from each solution:', sorted(picks.items()))
print('distinct solutions used: %d' % len(set(picks.values())))
