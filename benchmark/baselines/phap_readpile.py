#!/usr/bin/env python3
import sys, os, glob, collections
d = sys.argv[1]; out_strict = sys.argv[2]; out_first = sys.argv[3]
files = sorted(glob.glob(os.path.join(d, '*.HiFi.txt')))
gid = {os.path.basename(f)[:-len('.HiFi.txt')]: i+1 for i, f in enumerate(files)}
seen = collections.defaultdict(list)
for f in files:
    g = gid[os.path.basename(f)[:-len('.HiFi.txt')]]
    for ln in open(f):
        r = ln.strip()
        if r: seen[r].append(g)
ws = open(out_strict, 'w'); wf = open(out_first, 'w')
multi = 0
for r, gs in seen.items():
    u = set(gs)
    wf.write(f"{r}\t{gs[0]}\n")
    if len(u) == 1: ws.write(f"{r}\t{gs[0]}\n")
    else: multi += 1
ws.close(); wf.close()
print(f"groups={len(files)}  reads={len(seen):,}  multi-assigned={multi:,} ({100*multi/len(seen):.1f}%)")
