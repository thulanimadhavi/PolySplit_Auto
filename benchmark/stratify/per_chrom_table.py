import sys, argparse
from collections import defaultdict

ap = argparse.ArgumentParser()
ap.add_argument('windows'); ap.add_argument('dump'); ap.add_argument('W', type=int)
ap.add_argument('--label', required=True)
a = ap.parse_args()
W = a.W

ID_EDGES = [0.0, 0.95, 0.96, 0.97, 0.98, 0.99, 0.995, 1.01]

def binof(v, edges):
    for i in range(len(edges) - 1):
        if edges[i] <= v < edges[i + 1]: return i
    return len(edges) - 2

win = {}
for i, l in enumerate(open(a.windows)):
    if i == 0: continue
    f = l.rstrip('\n').split('\t')
    al = float(f[3])
    nid = float(f[5]) if f[5] else None
    win[(f[0], int(f[1]))] = (al, nid)

chrn = defaultdict(lambda: [0, 0])
alsum = defaultdict(lambda: [0.0, 0])
noaln = defaultdict(lambda: [0, 0])
idc = defaultdict(lambda: defaultdict(lambda: [0, 0]))
tot = nowin = 0

for i, l in enumerate(open(a.dump)):
    if i == 0: continue
    f = l.rstrip('\n').split('\t')
    tot += 1
    ch = f[1]
    w = win.get((ch + '_' + f[2], int(f[3]) // W))
    c = 1 if f[5] == '1' else 0
    if w is None:
        nowin += 1; continue
    al, nid = w
    chrn[ch][0] += 1; chrn[ch][1] += c
    alsum[ch][0] += al; alsum[ch][1] += 1
    if nid is None:
        noaln[ch][0] += 1; noaln[ch][1] += c
    else:
        b = binof(nid, ID_EDGES)
        idc[ch][b][0] += 1; idc[ch][b][1] += c

lab = lambda i: ("<95" if i == 0 else
                 "%.1f-%.1f" % (ID_EDGES[i]*100, min(ID_EDGES[i+1], 1.0)*100))
cell = lambda n, c: "%.1f(%d)" % (100.0*c/n, n) if n else ""

def chromkey(s):
    d = ''.join(ch for ch in s if ch.isdigit())
    return (int(d) if d else 0, s)

print("### %s per-chromosome" % a.label)
print("\t".join(["chrom", "reads", "acc", "meanAlign", "noAln"] +
                [lab(i) for i in range(len(ID_EDGES) - 1)]))
for ch in sorted(chrn, key=chromkey):
    n, c = chrn[ch]
    asum, an_ = alsum[ch]
    row = [ch, str(n), "%.1f" % (100.0*c/n), "%.3f" % (asum/an_) if an_ else "",
           cell(*noaln[ch])]
    for i in range(len(ID_EDGES) - 1):
        bn, bc = idc[ch].get(i, [0, 0])
        row.append(cell(bn, bc))
    print("\t".join(row))
tn = sum(v[0] for v in chrn.values()); tc = sum(v[1] for v in chrn.values())
print("ALL\t%d\t%.1f" % (tn, 100.0*tc/tn))
print("reads outside every window: %d" % nowin)
