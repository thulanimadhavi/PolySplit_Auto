import sys, collections, numpy as np
from scipy.optimize import linear_sum_assignment
W, truth, gfa, onex, K, mode, out = sys.argv[1].rstrip('/') + '/', sys.argv[2], sys.argv[3], float(sys.argv[4]), int(sys.argv[5]), sys.argv[6], sys.argv[7]
bin = {}
for l in open(W + 'seg_bin.tsv'):
    f = l.rstrip('\n').split('\t'); bin[f[0]] = f[2]
paths = {l.split('\t')[0] for l in open(W + 'pieces.tsv')}
low = set(); adj = collections.defaultdict(set); LN = {}
for l in open(gfa):
    if l[0] == 'S':
        g = l.split(); t = {x[:2]: x[5:] for x in g[3:]}; LN[g[1]] = int(t['LN'])
        if int(t.get('rd', 0)) / onex < 0.5: low.add(g[1])
    elif l[0] == 'L':
        f = l.split('\t'); adj[f[1]].add(f[3]); adj[f[3]].add(f[1])
todo = {u for u in paths if u not in bin}
new = {}
def vote(u, lab, strict):
    v = collections.Counter(lab[y] for y in adj.get(u, ()) if y in lab and (not strict or y not in low)).most_common(2)
    if v and not (len(v) > 1 and v[0][1] == v[1][1]): return v[0][0]
if mode in ('hop', 'hopany'):
    for u in todo:
        x = vote(u, bin, mode == 'hop')
        if x: new[u] = x
else:
    lab = dict(bin); left = set(todo)
    while True:
        add = {}
        for u in left:
            x = vote(u, lab, False)
            if x: add[u] = x
        if not add: break
        lab.update(add); new.update(add); left -= set(add)
seg = {}
for l in open(W + 'read_seg.tsv'):
    r, u = l.rstrip('\n').split('\t')[:2]; seg[r] = u
base = {}
for l in open(W + 'read_bin_shared.tsv'):
    f = l.split()
    if len(f) >= 2 and f[1].isdigit() and 1 <= int(f[1]) <= K: base[f[0]] = int(f[1])
T = {}
C = collections.defaultdict(lambda: np.zeros((K, K)))
for l in open(truth):
    r, c, h = l.split('\t')[:3]; T[r] = (c, int(h) - 1)
    if r in base: C[c][int(h) - 1, base[r] - 1] += 1
hp = {}
for c, M in C.items():
    ri, ci = linear_sum_assignment(-M); hp[c] = dict(zip(ri, ci))
n = ok = 0; byhap = collections.Counter(); okhap = collections.Counter()
with open(out, 'w') as o:
    for r, p in base.items(): o.write('%s\t%d\n' % (r, p))
    for r, u in seg.items():
        if r in base or u not in new: continue
        p = int(new[u]); o.write('%s\t%d\n' % (r, p))
        if r in T:
            c, h = T[r]; n += 1; byhap[h] += 1
            if c in hp and hp[c][h] == p - 1: ok += 1; okhap[h] += 1
print('%s: unlabelled paths %d (%.1f Mb), labelled by neighbours %d (%.1f Mb); new truth reads %d, correct %.1f%% | by truth hap: %s' % (
    mode, len(todo), sum(LN[u] for u in todo) / 1e6, len(new), sum(LN[u] for u in new) / 1e6, n, 100 * ok / max(1, n),
    ' '.join('h%d %d %.0f%%' % (h + 1, byhap[h], 100 * okhap[h] / max(1, byhap[h])) for h in range(K))))
