#!/usr/bin/env python3
"""Locus-matched coupling W and same-locus repulsion R, with loci defined by the data.

Same comparison as lf_build_w.py, without its settings:
  locus   a maximal backbone stretch where the set S of covering pieces is constant (sweep line over
          all unitig placements). Replaces fixed bins (100/200/400 kb) and the occupancy cut (bin/10):
          a piece either covers the stretch or it does not.
  weight  each distinct set S counts in proportion to the total backbone length it covers, which is
          what summing over many small bins approximated.
  W       for every piece i outside S with ANY contact to S (no minimum count: the zero-sum excess is
          already scaled by the contact evidence rs, so a single contact contributes almost nothing):
              e(i,j|S) = (c(i,j)/v_j share over S - 1/|S|) * rs,   v_j = total Hi-C depth of piece j
  R       pieces covering the same stretch cannot be the same homolog: R_jk += weight * mean evidence
          flowing through S. No cap on |S| (99% of loci hold <= 15 pieces on XJD).
Both matrices are scaled so sum|W| = 1, as lf_combine.py does. Reads NO truth.
usage (LF_WORK set): lf_build_w_loci.py --out NAME"""
import os, sys, pickle, argparse, numpy as np, scipy.sparse as sp
from collections import defaultdict
D = os.path.join(os.environ['LF_WORK'], '')
ap = argparse.ArgumentParser(); ap.add_argument('--out', default='Mloc'); a = ap.parse_args()
I = pickle.load(open(D + 'idx.pkl', 'rb')); pidx = I['pidx']; N = len(I['pieces'])
P = pickle.load(open(D + 'prep1.pkl', 'rb')); utg_piece = P['utg_piece']; bb_rows = P['bb_rows']
C = sp.load_npz(D + 'C.npz').tocsr()
vis = np.asarray(C.sum(1)).ravel() + 1e-9
iv = defaultdict(list)
for u, rs in bb_rows.items():
    i = pidx[utg_piece[u]]
    for (b, s, e, m) in rs:
        if e > s: iv[b].append((s, e, i))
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
print(f"distinct co-locus piece sets: {len(Lset):,}  covering {sum(Lset.values())/1e6:.1f} Mb", flush=True)
Lnorm = float(np.median(list(Lset.values())))
W = np.zeros((N, N), dtype=np.float32); R = np.zeros((N, N), dtype=np.float32); ncmp = 0
for t, (S, L) in enumerate(Lset.items()):
    S = np.array(S); w = L / Lnorm
    A = C[S, :]; rs = np.asarray(A.sum(0)).ravel()
    cand = np.setdiff1d(np.nonzero(rs)[0], S, assume_unique=False)
    if len(cand) == 0: continue
    sub = A[:, cand].toarray().astype(np.float64)
    vw = vis[S] / vis[S].mean(); nsub = sub / vw[:, None]; ns = nsub.sum(0) + 1e-12
    exc = (nsub / ns - 1.0 / len(S)) * rs[cand] * w
    W[np.ix_(cand, S)] += exc.T.astype(np.float32); W[np.ix_(S, cand)] += exc.astype(np.float32)
    ncmp += len(cand)
    Tb = float(rs[cand].sum()) / len(S) * w
    blk = np.full((len(S), len(S)), Tb, dtype=np.float32); np.fill_diagonal(blk, 0)
    R[np.ix_(S, S)] += blk
    if t % 50000 == 0: print(f"  set {t:,}/{len(Lset):,}", flush=True)
s = float(np.abs(W).sum()); W /= s; R /= s
print(f"comparisons {ncmp:,}; W nnz frac {(W != 0).mean():.4f}; after scaling sum|W| = {np.abs(W).sum():.3f}, sum R = {R.sum():.3f}")
np.save(D + a.out + '_W.npy', W); np.save(D + a.out + '_R.npy', R); print('saved', a.out)
# repulsion weight by the balance rule: attraction and repulsion carry equal total weight (sum|W| is 1 here).
# Tested against truth: accuracy is flat for weights 0 to 1 on potato and XJD, and without repulsion the weak
# AlBVR2 Hi-C puts 57% of same-locus pieces in one pile, so repulsion is kept with a weight taken from the data.
lam = float(np.abs(W).sum() / max(R.sum(), 1e-12))
open(D + a.out + '_lam.txt', 'w').write(f"{lam:.6f}\n"); print(f"balance-rule repulsion weight {lam:.4f}")
