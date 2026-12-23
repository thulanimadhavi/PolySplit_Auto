import sys, argparse
from collections import defaultdict

ap = argparse.ArgumentParser()
ap.add_argument('windows'); ap.add_argument('dump'); ap.add_argument('W', type=int)
ap.add_argument('--ploidy', type=int, required=True)
ap.add_argument('--label', default='')
ap.add_argument('--min-cell', type=int, default=20000)
ap.add_argument('--tsv', default=None)
a = ap.parse_args()
W = a.W

ID_EDGES = [0.0, 0.95, 0.96, 0.97, 0.98, 0.99, 0.995, 1.01]
AL_EDGES = [0.0, 0.25, 0.50, 0.75, 0.95, 1.01]

def binof(v, edges):
    for i in range(len(edges) - 1):
        if edges[i] <= v < edges[i + 1]: return i
    return len(edges) - 2

idlab = lambda i: "<95" if i == 0 else "%.1f-%.1f" % (ID_EDGES[i]*100, min(ID_EDGES[i+1],1.0)*100)
allab = lambda i: "%.0f-%.0f" % (AL_EDGES[i]*100, min(AL_EDGES[i+1],1.0)*100)

win = {}
for i, l in enumerate(open(a.windows)):
    if i == 0: continue
    f = l.rstrip('\n').split('\t')
    nid = float(f[5]) if f[5] else None
    win[(f[0], int(f[1]))] = (float(f[3]), nid)

cell = defaultdict(lambda: [0, 0])
band = defaultdict(lambda: [0, 0])
cellc = defaultdict(lambda: [0, 0])
chband = defaultdict(lambda: [0, 0])
tot = nowin = noid = 0

for i, l in enumerate(open(a.dump)):
    if i == 0: continue
    f = l.rstrip('\n').split('\t')
    tot += 1
    w = win.get((f[1] + '_' + f[2], int(f[3]) // W))
    if w is None: nowin += 1; continue
    al, nid = w
    if nid is None: noid += 1; continue
    c = 1 if f[5] == '1' else 0
    ab = binof(al, AL_EDGES); ib = binof(nid, ID_EDGES)
    cell[(ab, ib)][0] += 1; cell[(ab, ib)][1] += c
    band[ab][0] += 1; band[ab][1] += c
    cellc[(f[1], ab, ib)][0] += 1; cellc[(f[1], ab, ib)][1] += c
    chband[(f[1], ab)][0] += 1; chband[(f[1], ab)][1] += c

if a.tsv:
    with open(a.tsv, "a") as o:
        o.write("# %s\tgraded\t%d\tnoalign\t%d\n" % (a.label, tot, noid))
        for ab in sorted(band):
            for ib in range(len(ID_EDGES)-1):
                n, c = cell[(ab, ib)]
                if not n: continue
                o.write("CELL\t%s\t%s\t%s\t%d\t%.1f\n"
                        % (a.label, allab(ab), idlab(ib), n, 100.0*c/n))
            bn, bc = band[ab]
            o.write("BAND\t%s\t%s\t%d\t%.1f\n" % (a.label, allab(ab), bn, 100.0*bc/bn))
        for ab in sorted(band):
            for ib in (5, 6):
                num = den = 0.0
                for (ch, b, i2), (n, c) in cellc.items():
                    if b != ab or i2 != ib or not n: continue
                    cn, cc = chband[(ch, ab)]
                    if not cn: continue
                    num += n * (100.0*c/n - 100.0*cc/cn); den += n
                if den >= a.min_cell:
                    o.write("DELTA\t%s\t%s\t%s\t%d\t%+.1f\n"
                            % (a.label, allab(ab), idlab(ib), int(den), num/den))

print("=== %s  window %d kb  ploidy %d  chance %.1f%%" % (a.label, W//1000, a.ploidy, 100.0/a.ploidy))
print("graded reads %s; outside every window %s; window with nothing aligned %s"
      % ("{:,}".format(tot), "{:,}".format(nowin), "{:,}".format(noid)))
print()
print("accuracy (%) by identity to the best-covering other haplotype, WITHIN alignability band")
print("reads in thousands under each accuracy; a band is the share of other homologs that align")
hdr = "  %-11s" % "alignability" + "".join("%12s" % idlab(i) for i in range(len(ID_EDGES)-1)) + "%11s" % "band"
print(hdr)
for ab in sorted(band):
    bn, bc = band[ab]
    if not bn: continue
    r1 = "  %-11s" % allab(ab); r2 = "  %-11s" % ""
    for ib in range(len(ID_EDGES)-1):
        n, c = cell[(ab, ib)]
        if n: r1 += "%12.1f" % (100.0*c/n); r2 += "%12s" % ("%.0f" % (n/1000.0))
        else: r1 += "%12s" % "-"; r2 += "%12s" % "-"
    r1 += "%11.1f" % (100.0*bc/bn); r2 += "%11s" % ("%.0f" % (bn/1000.0))
    print(r1); print(r2)
print()
print("near-identical penalty, measured inside each band (bin accuracy - band accuracy)")
print("  %-11s %10s %10s %12s %12s" % ("alignability", "band acc", "reads(k)", "99.5-100", "99.0-99.5"))
for ab in sorted(band):
    bn, bc = band[ab]
    if bn < a.min_cell: continue
    out = []
    for ib in (6, 5):
        n, c = cell[(ab, ib)]
        out.append("%+12.1f" % (100.0*c/n - 100.0*bc/bn) if n >= a.min_cell else "%12s" % "thin")
    print("  %-11s %10.1f %10s %s %s" % (allab(ab), 100.0*bc/bn, "%.0f" % (bn/1000.0), out[0], out[1]))
print()
print("the same, inside each band AND within chromosome (read-weighted over chromosomes)")
print("  %-11s %10s %12s %12s" % ("alignability", "reads(k)", "99.5-100", "99.0-99.5"))
for ab in sorted(band):
    if band[ab][0] < a.min_cell: continue
    out = []; den_rep = 0
    for ib in (6, 5):
        num = den = 0.0
        for (ch, b, i2), (n, c) in cellc.items():
            if b != ab or i2 != ib or not n: continue
            cn, cc = chband[(ch, ab)]
            if not cn: continue
            num += n * (100.0*c/n - 100.0*cc/cn); den += n
        if den >= a.min_cell:
            out.append("%+12.1f" % (num/den)); den_rep = max(den_rep, den)
        else: out.append("%12s" % "thin")
    print("  %-11s %10s %s %s" % (allab(ab), "%.0f" % (den_rep/1000.0), out[0], out[1]))
