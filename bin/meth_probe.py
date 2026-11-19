#!/usr/bin/env python3
"""PolySplit-Auto v5 stage 6 (OPTIONAL): does per-read 5mC carry copy identity on THIS dataset?

This stage is a GATE, not a labeler. Methylation was measured NULL on potato: co-locus unitig
pairs from different copies were no more different in their per-site 5mC pattern than pairs from
the same copy (stratified AUC 0.412 / 0.475, i.e. at or below chance). The pooled AUC of 0.662
that looked promising was a stratification artefact of unlabelled fragment pairs.

So v5 refuses to let methylation move any read until it clears a permutation null on the dataset
in front of it. Run it on alfalfa, where ONT is much deeper per copy and basecalled on R10.4.1;
if the AUC clears, the same machinery is already here to act on it.

Reports AUC stratified by whether both unitigs carry a sequence label, because pooling those
strata is exactly what produced the false positive on potato.
"""
import sys, re, argparse
import numpy as np
from collections import defaultdict
from scipy.stats import rankdata

ap = argparse.ArgumentParser()
ap.add_argument('--sites', required=True, help='unitig pos meth total (bin/meth_sites.py output)')
ap.add_argument('--cs-paf', required=True, help='r_utg vs backbone PAF with cs:Z: tags')
ap.add_argument('--seg-pile', required=True)
ap.add_argument('--truth-utg', default=None,
                help='OPTIONAL unitig <TAB> true_copy, to measure the signal against ground truth')
ap.add_argument('--proxy-labels', action='store_true',
                help='no truth available: group unitigs by the PIPELINE\'s own pile labels '
                     'instead. Weaker, because the pipeline\'s errors become the proxy\'s '
                     'errors, but the permutation null still holds and a real 5mC signal '
                     'still has to beat it. Use for a species with no phased truth.')
# These two set statistical POWER, not a decision: the gate's verdict comes from a
# permutation null that is computed under whatever filtering is in force, so it stays valid
# either way. They still default to the data rather than to a number: each is the median of
# its own distribution, so half the sites and half the pairs qualify.
ap.add_argument('--min-calls', type=float, default=-1,
                help='calls needed at a site; <0 = median per-site depth')
ap.add_argument('--min-shared', type=int, default=-1,
                help='shared sites needed to score a pair; <0 = median shared-site count')
ap.add_argument('--perm', type=int, default=200, help='label permutations for the null')
a = ap.parse_args()
csre = re.compile(r'([:\*\+\-~])([0-9]+|[A-Za-z]+)')

pile = {}
for ln in open(a.seg_pile):
    f = ln.rstrip('\n').split('\t')
    if len(f) >= 3: pile[f[0]] = int(f[2])

truth = {}
PROXY = False
if a.truth_utg:
    for ln in open(a.truth_utg):
        f = ln.split()
        if len(f) >= 2: truth[f[0]] = int(f[1])
    sys.stderr.write(f'[meth] unitigs with a true copy: {len(truth):,}\n')
elif a.proxy_labels:
    PROXY = True
    truth = dict(pile)
    sys.stderr.write(f'[meth] PROXY MODE: no truth given, grouping by the pipeline\'s own '
                     f'labels ({len(truth):,} unitigs). Read the verdict as "does 5mC agree '
                     f'with the sequence labels", not as ground truth.\n')

want = set(truth) if truth else set(pile)
bestaln = {}
for ln in open(a.cs_paf):
    f = ln.rstrip('\n').split('\t')
    if len(f) < 12: continue
    u = f[0]
    if u not in want: continue
    bl = int(f[10])
    # no length cutoff: only the single best alignment per unitig is kept anyway
    if u in bestaln and bestaln[u][0] >= bl: continue
    bestaln[u] = (bl, f)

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
sys.stderr.write(f'[meth] unitigs with an exact backbone map: {len(runs):,}\n')
if not runs: sys.exit('[meth] nothing mapped; check --cs-paf has cs:Z: tags')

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
with open(a.sites) as fh:
    fh.readline()
    for ln in fh:
        u, p, m, t = ln.rstrip('\n').split('\t')
        if u in runs: rows.append((u, int(p), float(m), float(t)))
MINCALLS = a.min_calls
if MINCALLS < 0:
    MINCALLS = float(np.median([r[3] for r in rows])) if rows else 0.0
    sys.stderr.write(f'[meth] min calls per site = {MINCALLS:.1f} (median per-site depth)\n')
site = defaultdict(dict); nm = 0
for u, p, m, t in rows:
    if t < MINCALLS: continue
    k = map_pos(u, p)
    if k is None: continue
    site[k][u] = m / t; nm += 1
del rows
shared = {k: v for k, v in site.items() if len(v) >= 2}
sys.stderr.write(f'[meth] site observations {nm:,}  backbone sites {len(site):,}  '
                 f'co-locus sites {len(shared):,}\n')

pair = defaultdict(lambda: [0.0, 0])
for d in shared.values():
    us = sorted(d)
    for i in range(len(us)):
        for j in range(i + 1, len(us)):
            e = pair[(us[i], us[j])]; e[0] += abs(d[us[i]] - d[us[j]]); e[1] += 1
MINSHARED = a.min_shared
if MINSHARED < 0:
    MINSHARED = int(np.median([v[1] for v in pair.values()])) if pair else 0
    sys.stderr.write(f'[meth] min shared sites = {MINSHARED} (median shared-site count)\n')
scored = {k: v[0] / v[1] for k, v in pair.items() if v[1] >= MINSHARED}
sys.stderr.write(f'[meth] scored co-locus pairs (>={MINSHARED} shared sites): {len(scored):,}\n')

def auc(S, D):
    if len(S) < 30 or len(D) < 30: return None
    A, B = np.array(S), np.array(D)
    r = rankdata(np.concatenate([A, B]))
    return (r[len(A):].sum() - len(B) * (len(B) + 1) / 2.0) / (len(B) * len(A))

if not truth:
    print('[meth] no --truth-utg given: reporting descriptive stats only, no gate decision.')
    v = np.array(list(scored.values()))
    print(f'  pattern distance over {len(v):,} co-locus pairs: '
          f'median {np.median(v):.4f}  IQR {np.percentile(v,25):.4f}-{np.percentile(v,75):.4f}')
    sys.exit(0)

if PROXY:
    # every unitig in the proxy carries a pipeline label by construction, so the
    # labelled/unlabelled stratification that mattered on potato does not apply here.
    S_all, D_all = [], []
    for (x, y), d in scored.items():
        if x not in truth or y not in truth: continue
        (S_all if truth[x] == truth[y] else D_all).append(d)
    obs = auc(S_all, D_all)
    print('=== does 5mC agree with the pile labels? (PROXY: no ground truth) ===')
    print(f'  same pile {len(S_all):,}   different pile {len(D_all):,}   '
          + (f'AUC {obs:.3f}' if obs is not None else '(too few pairs)'))
    if obs is None:
        print('\n[meth] GATE: cannot decide, too few co-locus pairs. No relabelling.')
        sys.exit(0)
    rng = np.random.default_rng(0)
    allv = np.array(S_all + D_all); n = len(S_all); null = []
    for _ in range(a.perm):
        rng.shuffle(allv); null.append(auc(list(allv[:n]), list(allv[n:])))
    null = np.array([x for x in null if x is not None])
    pv = float((null >= obs).mean())
    print(f'\n[meth] GATE  observed AUC {obs:.3f}   permutation null {null.mean():.3f} '
          f'+/- {null.std():.3f}   p = {pv:.3f}')
    if obs > 0.5 and pv < 0.05:
        print('[meth] PASS (proxy): 5mC tracks the pile structure on this dataset. Worth '
              'using as a tie-breaker. Confirm against real truth before claiming it.')
    else:
        print('[meth] FAIL (proxy): 5mC does not track the pile structure here. No reads moved.')
    sys.exit(0)

strata = {'both LABELLED (real substrate)': ([], []),
          'both UNLABELLED (fragments)': ([], []),
          'mixed': ([], [])}
S_all, D_all = [], []
for (x, y), d in scored.items():
    if x not in truth or y not in truth: continue
    sc = truth[x] == truth[y]
    (S_all if sc else D_all).append(d)
    lx, ly = x in pile, y in pile
    key = 'both LABELLED (real substrate)' if (lx and ly) else \
          ('both UNLABELLED (fragments)' if not (lx or ly) else 'mixed')
    strata[key][0 if sc else 1].append(d)

print('=== does 5mC separate copies? (higher distance for DIFFERENT copies = AUC > 0.5) ===')
pooled = auc(S_all, D_all)
print(f'  {"POOLED (do not trust this one)":34} same {len(S_all):>7,}  diff {len(D_all):>7,}   '
      f'AUC {pooled:.3f}' if pooled else '  POOLED: too few pairs')
for tag, (S, D) in strata.items():
    v = auc(S, D)
    print(f'  {tag:34} same {len(S):>7,}  diff {len(D):>7,}   '
          + (f'AUC {v:.3f}' if v is not None else '(too few to score)'))

S, D = strata['both LABELLED (real substrate)']
obs = auc(S, D)
if obs is None:
    print('\n[meth] GATE: cannot decide, too few labelled co-locus pairs. No relabelling.')
    sys.exit(0)
rng = np.random.default_rng(0)
allv = np.array(S + D); n = len(S); null = []
for _ in range(a.perm):
    rng.shuffle(allv); null.append(auc(list(allv[:n]), list(allv[n:])))
null = np.array([x for x in null if x is not None])
p = float((null >= obs).mean())
print(f'\n[meth] GATE  observed AUC {obs:.3f}   permutation null {null.mean():.3f} '
      f'+/- {null.std():.3f}   p = {p:.3f}')
if obs > 0.5 and p < 0.05:
    print('[meth] PASS: 5mC carries copy identity on this dataset. It is worth using as a '
          'tie-breaker; wire it into the piece scoring the way Hi-C is wired.')
else:
    print('[meth] FAIL: 5mC does not separate copies here (this is what potato returned). '
          'No reads are moved. Nothing downstream changes.')
