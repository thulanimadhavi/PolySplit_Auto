#!/usr/bin/env python3
"""Grade read separation vs a K-hap truth PAF, PER CHROMOSOME (hap labels are per-chromosome-meaningful).
Reports, per chromosome: majority-vote purity and strict Hungarian K-way accuracy; then a genome summary."""
import sys, gzip, re, argparse
import numpy as np
from collections import defaultdict, Counter
from scipy.optimize import linear_sum_assignment
ap = argparse.ArgumentParser()
ap.add_argument('--read-seg', help='read <TAB> segment (best) [gz ok]')
ap.add_argument('--seg-pile', help='segment <TAB> component <TAB> pile')
ap.add_argument('--read-pile', help='read <TAB> pile, used instead of --read-seg/--seg-pile when given')
ap.add_argument('--truth', required=True, help='reads_vs_Khap PAF (col1 read, col6 <chrom>_<hap>, col12 mapq)')
ap.add_argument('--k', type=int, required=True); ap.add_argument('--mapq', type=int, default=20)
a = ap.parse_args(); K = a.k
read_pile = {}
if a.read_pile:
    for ln in open(a.read_pile):
        p = ln.rstrip('\n').split('\t')
        if len(p) >= 2 and p[0] not in read_pile: read_pile[p[0]] = int(p[1])
else:
    if not (a.read_seg and a.seg_pile): ap.error('give --read-pile, or both --read-seg and --seg-pile')
    seg_pile = {}
    for ln in open(a.seg_pile):
        p = ln.rstrip('\n').split('\t'); seg_pile[p[0]] = int(p[2])
    op = gzip.open(a.read_seg, 'rt') if a.read_seg.endswith('.gz') else open(a.read_seg)
    for ln in op:
        p = ln.rstrip('\n').split('\t')
        if len(p) >= 2 and p[1] in seg_pile: read_pile[p[0]] = seg_pile[p[1]]
    op.close()
# truth: read -> (chrom, hap)
hp = re.compile(r'^(.*)_([1-9][0-9]*)$'); best = {}
for ln in open(a.truth):
    p = ln.split('\t')
    if len(p) < 12: continue
    m = hp.match(p[5])
    if not m: continue
    h = int(m.group(2))
    if h > K: continue
    try: mq = int(p[11])
    except ValueError: continue
    r = p[0]; b = best.get(r)
    if b is None or mq > b[2]: best[r] = (m.group(1), h, mq)
truth = {r: (c, h) for r, (c, h, mq) in best.items() if mq >= a.mapq}
bychrom = defaultdict(list)
for r, pile in read_pile.items():
    if r in truth: c, h = truth[r]; bychrom[c].append((pile, h))
print(f"{'chrom':<12}{'reads':>9}{'purity':>9}{'Hungarian-K':>13}")
tot = tot_maj = tot_hun = 0
for c in sorted(bychrom):
    pairs = bychrom[c]; n = len(pairs)
    bypile = defaultdict(Counter)
    for pile, h in pairs: bypile[pile][h] += 1
    maj = sum(cc.most_common(1)[0][1] for cc in bypile.values())
    piles = sorted(bypile); M = np.zeros((len(piles), K))
    for i, pl in enumerate(piles):
        for h, cnt in bypile[pl].items(): M[i][h-1] += cnt
    ri, ci = linear_sum_assignment(-M); hun = sum(M[r][ci_] for r, ci_ in zip(ri, ci))
    print(f"{c:<12}{n:>9}{100*maj/n:>8.0f}%{100*hun/n:>12.0f}%")
    tot += n; tot_maj += maj; tot_hun += hun
print(f"{'GENOME':<12}{tot:>9}{100*tot_maj/max(1,tot):>8.0f}%{100*tot_hun/max(1,tot):>12.0f}%")
# ---- headline: assigned fraction x four-way accuracy, over ONE denominator ----
n_truth = len(truth)
n_assigned_truth = sum(len(v) for v in bychrom.values())
frac = n_assigned_truth / max(1, n_truth)
hun = tot_hun / max(1, tot)
print(f"\nreads with truth (MAPQ>={a.mapq}) : {n_truth:,}")
print(f"  of those, assigned to a pile : {n_assigned_truth:,}  ({100*frac:.1f}%)")
print(f"  {K}-way accuracy when assigned: {100*hun:.1f}%")
print(f"  ALL-READ = assigned x {K}-way : {100*frac*hun:.1f}%   <-- the headline number")
print(f"  piles emitted                  : {len(set(read_pile.values()))}")
print(f"\n(purity = pieces graded by their majority homolog, generous; Hungarian-K = strict K piles")
print(f" per chromosome; ALL-READ is the only one that cannot be gamed by assigning fewer reads.)")
