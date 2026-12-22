import sys
from collections import Counter, defaultdict
W, G, ONEX = sys.argv[1], sys.argv[2], float(sys.argv[3])
rows = [l.rstrip('\n').split('\t') for l in open(W + '/seg_bin.tsv')]
bin = {r[0]: r[2] for r in rows}
low = set(); adj = defaultdict(set)
for ln in open(G):
    if ln[0] == 'S':
        g = ln.split(); rd = L = 0
        for t in g[3:]:
            if t.startswith('rd:i:'): rd = int(t[5:])
            elif t.startswith('LN:i:'): L = int(t[5:])
        if rd / ONEX < 0.5 and g[1] in bin: low.add(g[1])
    elif ln[0] == 'L':
        f = ln.split('\t'); adj[f[1]].add(f[3]); adj[f[3]].add(f[1])
ch = 0
for u in low:
    v = Counter(bin[y] for y in adj.get(u, ()) if y in bin and y not in low).most_common(2)
    if v and not (len(v) > 1 and v[0][1] == v[1][1]):
        ch += bin[u] != v[0][0]; bin[u] = v[0][0]
with open(W + '/seg_bin.tsv', 'w') as o:
    for r in rows: o.write('%s\t%s\t%s\n' % (r[0], r[1], bin[r[0]]))
n = 0
with open(W + '/read_bin.tsv', 'w') as o:
    for ln in open(W + '/read_seg.tsv'):
        r, u = ln.rstrip('\n').split('\t')
        if u in bin: o.write('%s\t%s\n' % (r, bin[u])); n += 1
print('low-depth labelled unitigs %d, label changed by graph vote %d, reads assigned %d' % (len(low), ch, n))
