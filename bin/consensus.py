#!/usr/bin/env python3
import os, sys, pickle
import numpy as np
D = os.path.join(os.environ['LF_WORK'], '')
OUT = sys.argv[1]; FILES = sys.argv[2:]
K = int(os.environ.get("K", 4))
I = pickle.load(open(D+'idx.pkl','rb')); pidx = I['pidx']; N = len(I['pieces'])
L = []
for f in FILES:
    lab = np.full(N, -1, np.int32)
    for ln in open(f):
        p = ln.rstrip('\n').split('\t')
        if len(p) >= 3:
            i = pidx.get(p[1])
            if i is not None: lab[i] = int(p[2]) - 1
    L.append(lab)
L = np.array(L); R = len(L)
print('runs %d, pieces %d' % (R, N), flush=True)
C = np.zeros((N, N), dtype=np.float32)
for lab in L:
    for k in range(4):
        idx = np.where(lab == k)[0]
        if len(idx): C[np.ix_(idx, idx)] += 1
valid = (L >= 0).astype(np.float32)
cnt = valid.T @ valid
Cf = np.where(cnt > 0, C / np.maximum(cnt, 1), 0.0).astype(np.float32)
np.fill_diagonal(Cf, 0.0)
iu = np.triu_indices(N, 1)
print('co-association: mean %.3f, frac at 1.0 %.3f, frac at 0.0 %.3f'
      % (Cf[iu].mean(), (Cf[iu] >= 0.999).mean(), (Cf[iu] <= 0.001).mean()), flush=True)
np.save(D + OUT + '_coassoc.npy', Cf)
# turn the co-association into a coupling the annealer can read directly: centre it at chance
# agreement (1/K) so pairs that agreed more often than chance attract and the rest repel, then
# scale as lf_build_w_loci.py scales W. R is zero because the consensus carries no separate
# repulsion, so lf_anneal4.py is run with --lam 0 on it.
M = Cf - 1.0/K
np.fill_diagonal(M, 0.0)
sM = float(np.abs(M).sum())
if sM > 0: M /= sM
np.save(D + OUT + '_W.npy', M.astype(np.float32))
np.save(D + OUT + '_R.npy', np.zeros_like(M, dtype=np.float32))
open(D + OUT + '_lam.txt', 'w').write('0.0\n')
print('wrote %s_coassoc.npy, %s_W.npy, %s_R.npy, %s_lam.txt  (sum|W| = %.3f, %d attract / %d repel pairs)'
      % (OUT, OUT, OUT, OUT, np.abs(M).sum(), int((M > 0).sum()//2), int((M < 0).sum()//2)))
