import sys, os, pickle
src, dst = sys.argv[1], sys.argv[2]
prim = set(); n = 0
fp = open(os.path.join(src, 'rutg_bb.paf'))
for ln in open(os.path.join(src, 'rutg_on_backbone.tsv')):
    q = fp.readline().split('\t'); p = ln.rstrip('\n').split('\t'); n += 1
    assert q[0] == p[0] and q[5] == p[1].split('#')[0], n
    if 'tp:A:S' not in q[12:]:
        prim.add((p[0], p[1], int(p[2]), int(p[3]), int(p[4])))
assert fp.readline() == ''
P = pickle.load(open(os.path.join(src, 'prep1.pkl'), 'rb'))
a = b = 0; out = {}
for u, rs in P['bb_rows'].items():
    keep = [r for r in rs if (u,) + tuple(r) in prim]
    a += len(rs); b += len(keep)
    if keep: out[u] = keep
P['bb_rows'] = out
pickle.dump(P, open(os.path.join(dst, 'prep1.pkl'), 'wb'), protocol=4)
print('placements kept %d of %d' % (b, a))
