import sys, argparse
from collections import defaultdict

ap = argparse.ArgumentParser()
ap.add_argument('windows'); ap.add_argument('dump'); ap.add_argument('W', type=int)
ap.add_argument('--ploidy', type=int, required=True)
ap.add_argument('--label', default='')
ap.add_argument('--chrom', default=None)
a = ap.parse_args()
W = a.W

ID_EDGES = [0.0, 0.95, 0.96, 0.97, 0.98, 0.99, 0.995, 1.01]
AL_EDGES = [0.0, 0.25, 0.50, 0.75, 0.95, 1.01]

def binof(v, edges):
    for i in range(len(edges) - 1):
        if edges[i] <= v < edges[i + 1]: return i
    return len(edges) - 2

win = {}
hapseqs = set()
for i, l in enumerate(open(a.windows)):
    if i == 0: continue
    f = l.rstrip('\n').split('\t')
    hapseqs.add(f[0])
    al = float(f[3])
    nid = float(f[5]) if f[5] else None
    win[(f[0], int(f[1]))] = (al, nid)

tot = nowin = 0
nd_n = nd_c = 0
un_n = un_c = 0
idb = defaultdict(lambda: [0, 0])
idc = defaultdict(lambda: defaultdict(lambda: [0, 0]))
chrn = defaultdict(lambda: [0, 0])
alb = defaultdict(lambda: [0, 0])
seen = set()

for i, l in enumerate(open(a.dump)):
    if i == 0: continue
    f = l.rstrip('\n').split('\t')
    if a.chrom and f[1] != a.chrom: continue
    tot += 1
    key = (f[1] + '_' + f[2], int(f[3]) // W)
    seen.add(f[1] + '_' + f[2])
    w = win.get(key)
    c = 1 if f[5] == '1' else 0
    if w is None:
        nowin += 1; nd_n += 1; nd_c += c; continue
    al, nid = w
    chrn[f[1]][0] += 1; chrn[f[1]][1] += c
    alb[binof(al, AL_EDGES)][0] += 1; alb[binof(al, AL_EDGES)][1] += c
    if nid is None:
        un_n += 1; un_c += c
    else:
        b = binof(nid, ID_EDGES)
        idb[b][0] += 1; idb[b][1] += c
        idc[f[1]][b][0] += 1; idc[f[1]][b][1] += c

missing = sorted(seen - hapseqs)
chance = 100.0 / a.ploidy

print(f"=== {a.label}{'  chrom ' + a.chrom if a.chrom else ''}  window {W//1000} kb  ploidy {a.ploidy}  chance {chance:.1f}%")
print(f"graded reads {tot:,}")
if missing:
    print(f"INCOMPLETE: {len(missing)} haplotype sequences have no alignment yet "
          f"({nowin:,} reads, {100*nowin/tot:.1f}%): {', '.join(missing[:8])}"
          f"{' ...' if len(missing) > 8 else ''}")
    print("Do NOT quote these bins until every sequence is present.")
elif nowin:
    print(f"note: {nowin:,} reads ({100*nowin/tot:.1f}%) fell outside every window")

print()
print("accuracy by identity to the best-covering other haplotype, on the read's own haplotype")
print(f"  {'stratum':>16} {'reads':>13} {'%reads':>8} {'accuracy':>10}")
lab = lambda i: ("<95%" if i == 0 else
                 f"{ID_EDGES[i]*100:.1f}-{min(ID_EDGES[i+1],1.0)*100:.1f}%")
rows = [("no alignment", un_n, un_c)] + [(lab(i), idb[i][0], idb[i][1]) for i in sorted(idb)]
if nd_n: rows.append(("no window data", nd_n, nd_c))
for name, n, c in rows:
    if not n: continue
    print(f"  {name:>16} {n:>13,} {100*n/tot:>7.1f}% {100*c/n:>9.1f}%")

print()
print("accuracy by alignability (share of the other homologs that align to this window)")
print(f"  {'stratum':>16} {'reads':>13} {'%reads':>8} {'accuracy':>10}")
albl = lambda i: f"{AL_EDGES[i]*100:.0f}-{min(AL_EDGES[i+1],1.0)*100:.0f}%"
for i in sorted(alb):
    n, c = alb[i]
    if not n: continue
    print(f"  {albl(i):>16} {n:>13,} {100*n/tot:>7.1f}% {100*c/n:>9.1f}%")
if nd_n:
    print(f"  {'no window data':>16} {nd_n:>13,} {100*nd_n/tot:>7.1f}% {100*nd_c/nd_n:>9.1f}%")

if not a.chrom and len(chrn) > 1:
    print()
    print("the same identity bins WITHIN chromosome, which removes chromosome-level failures")
    print("  delta = read-weighted mean of (bin accuracy - that chromosome's own accuracy)")
    print(f"  {'stratum':>16} {'reads':>13} {'delta':>10} {'adjusted':>10}")
    base_n = sum(v[0] for v in chrn.values())
    base_c = sum(v[1] for v in chrn.values())
    base = 100 * base_c / base_n if base_n else 0.0
    for i in sorted(idb):
        num = den = 0.0
        for ch, bins in idc.items():
            n, c = bins.get(i, [0, 0])
            if not n: continue
            cn, cc = chrn[ch]
            num += n * (100 * c / n - 100 * cc / cn); den += n
        if not den: continue
        d = num / den
        print(f"  {lab(i):>16} {int(den):>13,} {d:>+9.1f}% {base + d:>9.1f}%")
    print(f"  baseline (all graded reads) {base:.1f}%")
