#!/usr/bin/env python3
"""Methylation coupling P: a third force on co-located piece pairs, from per-read 5mC.

Only runs if meth_probe.py's permutation gate PASSED on this dataset; on a dataset where 5mC is
null (potato) nothing is built and nothing changes. Measured on sainfoin against a phased
reference: AUC 0.726 over all labelled co-locus pairs, and 0.815 on the pairs where the Hi-C pull
W has the WRONG sign, so it carries information W lacks rather than duplicating it.

  P_ij = (median distance - d_ij) * n_ij / median(n),  for scored co-locus pairs only
         d_ij  mean |5mC difference| over the backbone sites both pieces cover
         n_ij  how many sites they share, so a confident pair counts more

Positive P means "closer 5mC pattern than a typical pair" = same haplotype, the same sign
convention as W. The weight nu is set by a balance rule as lambda is: nu * sum|P| = sum|W|,
scaled by COVERAGE, because P speaks about ~3% of the pairs R acts on and must not be given the
same total say as a force that speaks about all of them.

Applied only where the gate measured signal: both pieces carry a sequence label, and W is not
zero. 5mC was BELOW chance on unlabelled fragments (0.307) and where W is silent (0.452), so
those strata are excluded rather than trusted.
usage (LF_WORK set): meth_couple.py --out Mloc [--pairs FILE]"""
import os, re, sys, pickle, argparse
import numpy as np
from collections import defaultdict
ap = argparse.ArgumentParser()
ap.add_argument('--out', default='Mloc')
ap.add_argument('--pairs', default=None, help='cached pair table, written if absent')
ap.add_argument('--cov-scale', action='store_true', default=True)
ap.add_argument('--min-calls', type=float, default=-1,
                help='calls needed at a site; <0 = median per-site depth')
ap.add_argument('--min-shared', type=int, default=-1,
                help='shared sites needed to score a pair; <0 = median shared-site count')
a = ap.parse_args()
D = os.path.join(os.environ['LF_WORK'], '')
csre = re.compile(r'([:\*\+\-~])([0-9]+|[A-Za-z]+)')

pile = {}
for ln in open(D + 'seg_pile.tsv'):
    f = ln.rstrip('\n').split('\t')
    if len(f) >= 3: pile[f[0]] = int(f[2])

PAIRS = a.pairs or (D + 'meth_pairs.tsv')
if not os.path.exists(PAIRS):
    bestaln = {}
    for ln in open(D + 'rutg_bb.paf'):
        f = ln.rstrip('\n').split('\t')
        if len(f) < 12 or f[0] not in pile: continue
        bl = int(f[10])
        if f[0] in bestaln and bestaln[f[0]][0] >= bl: continue
        bestaln[f[0]] = (bl, f)
    runs = {}
    for u, (bl, f) in bestaln.items():
        qs, qe, st, tn, ts = int(f[2]), int(f[3]), f[4], f[5], int(f[7])
        cs = next((x[5:] for x in f[12:] if x.startswith('cs:Z:')), None)
        if cs is None: continue
        rl = []; qp = 0; tp = ts
        for op, arg in csre.findall(cs):
            if op == ':': L = int(arg); rl.append((qp, tp, L)); qp += L; tp += L
            elif op == '*': qp += 1; tp += 1
            elif op == '+': qp += len(arg)
            elif op == '-': tp += len(arg)
        runs[u] = (tn, st, qs, qe, rl)
    def map_pos(u, p):
        tn, st, qs, qe, rl = runs[u]
        if not (qs <= p < qe): return None
        x = (p - qs) if st == '+' else (qe - 1 - p)
        lo, hi = 0, len(rl) - 1
        while lo <= hi:
            m = (lo + hi) // 2; q0, t0, L = rl[m]
            if x < q0: hi = m - 1
            elif x >= q0 + L: lo = m + 1
            else: return (tn, t0 + (x - q0))
        return None
    rows = []
    with open(D + 'utg_meth_sites.tsv') as fh:
        fh.readline()
        for ln in fh:
            u, p, m, t = ln.rstrip('\n').split('\t')
            if u in runs: rows.append((u, int(p), float(m), float(t)))
    mc = a.min_calls
    if mc < 0:
        mc = float(np.median([r[3] for r in rows])) if rows else 0.0
    print(f'[meth] min calls per site = {mc:.1f}', flush=True)
    site = defaultdict(dict)
    for u, p, m, t in rows:
        if t < mc: continue
        k = map_pos(u, p)
        if k is not None: site[k][u] = m / t
    del rows
    pr = defaultdict(lambda: [0.0, 0])
    for d in site.values():
        if len(d) < 2: continue
        us = sorted(d)
        for i in range(len(us)):
            for j in range(i + 1, len(us)):
                e = pr[(us[i], us[j])]; e[0] += abs(d[us[i]] - d[us[j]]); e[1] += 1
    del site
    with open(PAIRS, 'w') as o:
        o.write('utgA\tutgB\tdist\tnshared\n')
        for (x, y), v in pr.items(): o.write(f'{x}\t{y}\t{v[0]/v[1]:.6f}\t{v[1]}\n')
    print(f'[meth] wrote {PAIRS} ({len(pr):,} co-locus pairs)', flush=True)

rec = []
with open(PAIRS) as fh:
    fh.readline()
    for ln in fh:
        x, y, d, n = ln.rstrip('\n').split('\t')
        rec.append((x, y, float(d), int(n)))
MINSHARED = a.min_shared
if MINSHARED < 0:
    MINSHARED = int(np.median([r[3] for r in rec])) if rec else 0
rec = [r for r in rec if r[3] >= MINSHARED]
med_d = float(np.median([r[2] for r in rec]))
med_n = float(np.median([r[3] for r in rec]))
print(f'[meth] scored pairs {len(rec):,} (>= {MINSHARED} shared sites); '
      f'median distance {med_d:.4f}', flush=True)

I = pickle.load(open(D + 'idx.pkl', 'rb')); pidx = I['pidx']; N = len(I['pieces'])
PP = pickle.load(open(D + 'prep1.pkl', 'rb')); utg_piece = PP['utg_piece']
W = np.load(D + a.out + '_W.npy')
P = np.zeros((N, N), dtype=np.float32)
used = skipped_nolabel = skipped_w0 = 0
for x, y, d, n in rec:
    if x not in pile or y not in pile: skipped_nolabel += 1; continue
    px, py = pidx.get(utg_piece.get(x)), pidx.get(utg_piece.get(y))
    if px is None or py is None or px == py: continue
    if W[px, py] == 0: skipped_w0 += 1; continue
    v = (med_d - d) * (n / med_n)
    P[px, py] += v; P[py, px] += v; used += 1
print(f'[meth] pairs used {used:,}; skipped {skipped_nolabel:,} unlabelled, {skipped_w0:,} with W=0')
sp = float(np.abs(P).sum())
if used == 0 or sp == 0:
    print('[meth] no usable pairs; P not written, nothing changes'); sys.exit(0)
P /= sp
iu = np.triu_indices(N, 1)
cov = float((P[iu] != 0).sum()) / max(float((np.load(D + a.out + '_R.npy')[iu] != 0).sum()), 1.0)
nu = float(np.abs(W).sum()) * cov
np.save(D + a.out + '_P.npy', P)
open(D + a.out + '_nu.txt', 'w').write(f'{nu:.8f}\n')
print(f'[meth] sum|P| scaled to 1; coverage vs R = {cov:.4f}; balance weight nu = {nu:.6f}')
print(f'[meth] wrote {a.out}_P.npy and {a.out}_nu.txt')
