import argparse, numpy as np

ap = argparse.ArgumentParser()
ap.add_argument('--work', required=True)
ap.add_argument('--prefix', required=True)
ap.add_argument('--mode', choices=['w', 'r'], required=True)
ap.add_argument('--seed', type=int, required=True)
ap.add_argument('--out', required=True)
a = ap.parse_args()

D = a.work.rstrip('/') + '/'
P = np.load(D + a.prefix + '_P.npy')
W = np.load(D + a.prefix + '_W.npy')
R = np.load(D + a.prefix + '_R.npy')
N = P.shape[0]
iu = np.triu_indices(N, 1)

vals = P[iu][P[iu] != 0]
real = P[iu] != 0

pool = (W[iu] != 0) if a.mode == 'w' else (R[iu] != 0)
pool = pool & ~real
idx = np.flatnonzero(pool)
if len(idx) < len(vals):
    raise SystemExit('pool %d smaller than %d values' % (len(idx), len(vals)))

rng = np.random.default_rng(a.seed)
pick = rng.choice(idx, size=len(vals), replace=False)
sv = vals.copy(); rng.shuffle(sv)

C = np.zeros((N, N), dtype=np.float32)
flat = np.zeros(len(iu[0]), dtype=np.float32)
flat[pick] = sv
C[iu] = flat
C = C + C.T
np.save(D + a.out + '_P.npy', C)

cu = C[iu]
print('%s mode=%s seed=%d  nonzero %d  sum|.| %.6f  on R!=0 %d  shared with real %d'
      % (a.out, a.mode, a.seed, int((cu != 0).sum()), float(np.abs(cu).sum()),
         int(((cu != 0) & (R[iu] != 0)).sum()),
         int(((cu != 0) & real).sum())))
