#!/usr/bin/env python3
import sys, gzip, re, argparse
import numpy as np
from collections import defaultdict, Counter
from scipy.optimize import linear_sum_assignment
ap = argparse.ArgumentParser()
ap.add_argument('--read-seg', help='read <TAB> segment (best) [gz ok]')
ap.add_argument('--seg-bin', help='segment <TAB> component <TAB> bin')
ap.add_argument('--read-bin', help='read <TAB> bin, used instead of --read-seg/--seg-bin when given')
ap.add_argument('--truth', required=True, help='reads_vs_Khap PAF (col1 read, col6 <chrom>_<hap>, col12 mapq)')
ap.add_argument('--k', type=int, required=True); ap.add_argument('--mapq', type=int, default=20)
a = ap.parse_args(); K = a.k
read_bin = {}
if a.read_bin:
    for ln in open(a.read_bin):
        p = ln.rstrip('\n').split('\t')
        if len(p) >= 2 and p[0] not in read_bin: read_bin[p[0]] = int(p[1])
else:
    if not (a.read_seg and a.seg_bin): ap.error('give --read-bin, or both --read-seg and --seg-bin')
    seg_bin = {}
    for ln in open(a.seg_bin):
        p = ln.rstrip('\n').split('\t'); seg_bin[p[0]] = int(p[2])
    op = gzip.open(a.read_seg, 'rt') if a.read_seg.endswith('.gz') else open(a.read_seg)
    for ln in op:
        p = ln.rstrip('\n').split('\t')
        if len(p) >= 2 and p[1] in seg_bin: read_bin[p[0]] = seg_bin[p[1]]
    op.close()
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
for r, bin in read_bin.items():
    if r in truth: c, h = truth[r]; bychrom[c].append((bin, h))
print(f"{'chrom':<12}{'reads':>9}{'purity':>9}{'Hungarian-K':>13}")
tot = tot_maj = tot_hun = 0
for c in sorted(bychrom):
    pairs = bychrom[c]; n = len(pairs)
    bypile = defaultdict(Counter)
    for bin, h in pairs: bypile[bin][h] += 1
    maj = sum(cc.most_common(1)[0][1] for cc in bypile.values())
    bins = sorted(bypile); M = np.zeros((len(bins), K))
    for i, pl in enumerate(bins):
        for h, cnt in bypile[pl].items(): M[i][h-1] += cnt
    ri, ci = linear_sum_assignment(-M); hun = sum(M[r][ci_] for r, ci_ in zip(ri, ci))
    print(f"{c:<12}{n:>9}{100*maj/n:>8.0f}%{100*hun/n:>12.0f}%")
    tot += n; tot_maj += maj; tot_hun += hun
print(f"{'GENOME':<12}{tot:>9}{100*tot_maj/max(1,tot):>8.0f}%{100*tot_hun/max(1,tot):>12.0f}%")
n_truth = len(truth)
n_assigned_truth = sum(len(v) for v in bychrom.values())
frac = n_assigned_truth / max(1, n_truth)
hun = tot_hun / max(1, tot)
print(f"\nreads with truth (MAPQ>={a.mapq}) : {n_truth:,}")
print(f"  of those, assigned to a bin : {n_assigned_truth:,}  ({100*frac:.1f}%)")
print(f"  {K}-way accuracy when assigned: {100*hun:.1f}%")
print(f"  ALL-READ = assigned x {K}-way : {100*frac*hun:.1f}%   <-- the headline number")
print(f"  bins emitted                  : {len(set(read_bin.values()))}")
print(f"\n(purity = pieces graded by their majority homolog, generous; Hungarian-K = strict K bins")
print(f" per chromosome; ALL-READ is the only one that cannot be gamed by assigning fewer reads.)")
