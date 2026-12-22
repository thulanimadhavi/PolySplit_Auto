#!/usr/bin/env python3
import sys, argparse, collections

ap = argparse.ArgumentParser()
ap.add_argument('--win', required=True)
ap.add_argument('--out', required=True)
ap.add_argument('--base', type=float, default=0.0)
ap.add_argument('--min-depth', type=float, default=5.0)
a = ap.parse_args()

hist = collections.Counter()
tot = collections.defaultdict(float)
n = collections.defaultdict(int)
for line in open(a.win):
    if line.startswith('#') or 'RegionLength' in line: continue
    f = line.rstrip('\n').split('\t')
    if len(f) < 8: continue
    try: d = float(f[7])
    except ValueError: continue
    c = f[0]
    tot[c] += d; n[c] += 1
    if d >= a.min_depth: hist[int(round(d))] += 1

base = a.base
if base <= 0:
    top = hist.most_common(1)[0]
    base = float(top[0])
    print(f"derived single-copy depth = {base:.0f} (mode, {top[1]} windows)")
    for d, c in sorted(hist.most_common(12)):
        print(f"   depth {d:5d}  windows {c}")
else:
    print(f"using given single-copy depth = {base:.0f}")

def cls(d):
    if 0.5*base <= d < 1.5*base: return 'haplotig'
    if 1.5*base <= d < 2.5*base: return 'diplotig'
    if 2.5*base <= d < 3.5*base: return 'triplotig'
    if 3.5*base <= d < 4.5*base: return 'tetraplotig'
    if d >= 4.5*base: return 'replotig'
    return 'other'

counts = collections.Counter()
with open(a.out, 'w') as o:
    o.write('contig_ID\taverage_depth\tcontig_type\n')
    for c in sorted(tot):
        d = round(tot[c]/n[c], 2)
        t = cls(d)
        counts[t] += 1
        o.write(f"{c}\t{d}\t{t}\n")
print('  ' + '  '.join(f"{k}={v}" for k, v in counts.most_common()))
