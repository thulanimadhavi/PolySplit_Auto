import sys
from collections import defaultdict
dump, lenf = sys.argv[1], sys.argv[2]
L = {}
for l in open(lenf):
    f = l.rstrip('\n').split('\t'); L[f[0]] = int(f[1])
tracks = defaultdict(list)
nskip = ntot = 0
for i, l in enumerate(open(dump)):
    if i == 0: continue
    f = l.rstrip('\n').split('\t'); ntot += 1
    p = int(f[4])
    if p == 0: nskip += 1; continue
    tracks[(f[1], int(f[2]))].append((int(f[3]), p))
sw = opp = 0; tot_bp = 0; rows = []
for k in sorted(tracks):
    v = sorted(tracks[k]); c, h = k
    s = sum(1 for a, b in zip(v, v[1:]) if a[1] != b[1])
    bp = L.get(f'{c}_{h}', 0)
    sw += s; opp += len(v) - 1; tot_bp += bp
    rows.append((c, h, len(v), bp / 1e6, s, 100.0*s/max(len(v)-1, 1),
                 s/(bp/1e6) if bp else float('nan'), len(set(p for _, p in v))))
print(f"reads in dump                 : {ntot:,}")
print(f"unassigned (no call, skipped) : {nskip:,} ({100*nskip/max(ntot,1):.1f}%)")
print(f"adjacent pairs                : {opp:,}")
print(f"haplotype length              : {tot_bp/1e6:,.1f} Mb")
print(f"switches                      : {sw:,}")
print(f"SWITCH ERROR  per read pair   : {100*sw/max(opp,1):.3f}%")
print(f"SWITCH ERROR  per Mb          : {sw/(tot_bp/1e6):.2f} switches/Mb\n")
print(f"  {'chrom':10}{'hap':>4}{'reads':>11}{'Mb':>9}{'switch':>9}{'/pair':>8}{'/Mb':>8}{'labels':>8}")
for c, h, n, mb, s, r, pm, nl in rows:
    print(f"  {c:10}{h:>4}{n:>11,}{mb:>9.1f}{s:>9,}{r:>7.2f}%{pm:>8.2f}{nl:>8}")
