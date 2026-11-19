#!/usr/bin/env python3
"""Write one read-name list per pile, from seg_pile.tsv + read_seg.tsv."""
import argparse
ap = argparse.ArgumentParser()
ap.add_argument('--seg-pile', default='seg_pile.tsv')
ap.add_argument('--read-seg', default='read_seg.tsv')
ap.add_argument('--prefix', default='pile_')
a = ap.parse_args()
sp = {}
for ln in open(a.seg_pile):
    p = ln.rstrip('\n').split('\t')
    if len(p) >= 3: sp[p[0]] = p[2]
out = {k: open(f'{a.prefix}{k}.reads', 'w') for k in sorted(set(sp.values()))}
n = 0
for ln in open(a.read_seg):
    p = ln.rstrip('\n').split('\t')
    if len(p) >= 2 and p[1] in sp: out[sp[p[1]]].write(p[0] + '\n'); n += 1
for f in out.values(): f.close()
print(f'wrote {len(out)} pile read-lists ({n:,} reads): {sorted(out)}')
