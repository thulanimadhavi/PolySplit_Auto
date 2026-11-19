#!/usr/bin/env python3
import sys, argparse
import numpy as np
from collections import defaultdict, Counter
from scipy.stats import rankdata, spearmanr

ap = argparse.ArgumentParser()
ap.add_argument('--truth-paf', required=True)
ap.add_argument('--read-seg', required=True)
ap.add_argument('--seg-pile', required=True)
ap.add_argument('--meth-pairs', required=True)
ap.add_argument('--K', type=int, required=True)
ap.add_argument('--label', default='dataset')
ap.add_argument('--tie', type=float, default=0.98)
ap.add_argument('--min-shared', type=int, default=-1)
ap.add_argument('--purity', type=float, default=0.80)
ap.add_argument('--perm', type=int, default=200)
ap.add_argument('--out-pairs', default=None)
a = ap.parse_args()
rng = np.random.default_rng(0)

aln = defaultdict(list)
for l in open(a.truth_paf):
    p = l.split('\t')
    if len(p) < 12: continue
    t = p[5]; k = t.rfind('_')
    if k < 0: continue
    h = t[k+1:]
    if not (h.isdigit() and int(h) <= a.K): continue
    aln[p[0]].append((t[:k], int(h), int(p[9]), int(p[11])))

truth = {}; ambr = {}
for r, L in aln.items():
    L.sort(key=lambda x: -x[2])
    if L[0][3] < 20: continue
    bc, bh, bs, _ = L[0]
    truth[r] = (bc, bh)
    oth = [s for c, h, s, _ in L if h != bh and c == bc]
    ambr[r] = 1 if (oth and max(oth) >= a.tie * bs) else 0
del aln
sys.stderr.write('reads with truth %d; sequence-ambiguous %.2f%%\n' % (
    len(truth), 100 * sum(ambr.values()) / max(1, len(ambr))))

sp = {}
for ln in open(a.seg_pile):
    f = ln.rstrip('\n').split('\t')
    if len(f) >= 2: sp[f[0]] = f[1]

pc = defaultdict(Counter); pa = defaultdict(lambda: [0, 0])
for ln in open(a.read_seg):
    f = ln.rstrip('\n').split('\t')
    if len(f) < 2: continue
    r, u = f[0], f[1]
    if r in truth and u in sp:
        p_ = sp[u]; pc[p_][truth[r]] += 1
        pa[p_][0] += ambr[r]; pa[p_][1] += 1

ptruth = {}; pamb = {}
for p_, cnt in pc.items():
    (c, h), n = cnt.most_common(1)[0]
    if n / sum(cnt.values()) >= a.purity:
        ptruth[p_] = (c, h); pamb[p_] = pa[p_][0] / max(1, pa[p_][1])

rec = []
with open(a.meth_pairs) as fh:
    fh.readline()
    for ln in fh:
        f = ln.rstrip('\n').split('\t')
        if len(f) < 4: continue
        x, y, d, n = f[0], f[1], float(f[2]), int(f[3])
        pA, pB = sp.get(x), sp.get(y)
        if pA is None or pB is None or pA == pB: continue
        tA, tB = ptruth.get(pA), ptruth.get(pB)
        if tA is None or tB is None or tA[0] != tB[0]: continue
        rec.append((d, n, (pamb[pA] + pamb[pB]) / 2.0, 1 if tA[1] == tB[1] else 0, pA, pB))
if not rec:
    sys.exit('no co-locus methylation pairs with truth on both pieces')

MIN = a.min_shared if a.min_shared >= 0 else int(np.median([r[1] for r in rec]))
keep = [r for r in rec if r[1] >= MIN]

def auc(S, D):
    if len(S) < 8 or len(D) < 8: return float('nan')
    r = rankdata(np.concatenate([S, D]))
    return (r[len(S):].sum() - len(D) * (len(D) + 1) / 2.0) / (len(S) * len(D))

print('### %s   pairs %d, kept %d at >=%d shared sites' % (a.label, len(rec), len(keep), MIN))
print('\n[1] does 5mC work BETTER where sequence is ambiguous?')
q = np.quantile([r[2] for r in keep], [0, 1/3, 2/3, 1.0])
print('  %-28s%7s%7s%10s' % ('sequence-ambiguity stratum', 'same', 'diff', 'meth AUC'))
for i in range(3):
    lo, hi = q[i], q[i+1]
    S = [r[0] for r in keep if lo <= r[2] <= hi and r[3] == 1]
    D = [r[0] for r in keep if lo <= r[2] <= hi and r[3] == 0]
    print('  %.3f - %.3f%s%7d%7d%10.3f' % (lo, hi, ' ' * 14, len(S), len(D), auc(S, D)))
S = [r[0] for r in keep if r[3] == 1]; D = [r[0] for r in keep if r[3] == 0]
obs = auc(S, D)
null = [auc(S, D) for S, D in (
    (lambda v: (list(v[:len(S)]), list(v[len(S):])))(rng.permutation(np.array(S + D)))
    for _ in range(a.perm))]
null = np.array([x for x in null if not np.isnan(x)])
print('  %-28s%7d%7d%10.3f   null %.3f +/- %.3f' % ('ALL pairs', len(S), len(D), obs,
      null.mean() if len(null) else float('nan'), null.std() if len(null) else float('nan')))

print('\n[2] are 5mC divergence and sequence divergence CORRELATED?')
dd = [(r[2], r[0]) for r in keep if r[3] == 0]
if len(dd) > 30:
    x = np.array([u for u, _ in dd]); y = np.array([v for _, v in dd])
    rho, p = spearmanr(x, y)
    print('  different-copy pairs n=%d' % len(dd))
    print('  Spearman(sequence ambiguity, 5mC distance) = %+.3f   p=%.3g' % (rho, p))
    print('  median 5mC distance, LOW  ambiguity : %.4f' % np.median(y[x <= np.median(x)]))
    print('  median 5mC distance, HIGH ambiguity : %.4f' % np.median(y[x > np.median(x)]))
    print('  negative rho => 5mC fails where sequence fails (not complementary)')
else:
    print('  too few different-copy pairs (%d)' % len(dd))

if a.out_pairs:
    with open(a.out_pairs, 'w') as fh:
        fh.write('pieceA\tpieceB\tmeth_dist\tshared_sites\tseq_ambiguity\tsame_copy\n')
        for d, n, amb, lab, pA, pB in rec:
            fh.write('%s\t%s\t%.6f\t%d\t%.4f\t%d\n' % (pA, pB, d, n, amb, lab))
    sys.stderr.write('wrote %s\n' % a.out_pairs)
