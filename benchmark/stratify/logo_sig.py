import sys, os, pickle, hashlib
D = os.path.join(sys.argv[1], '')
g = pickle.load(open(D + 'chromgrp.pkl', 'rb'))['grp']
rep = {}
for c, k in g.items(): rep[k] = min(rep.get(k, c), c)
h = hashlib.md5()
for c in sorted(g): h.update(('%s\t%s\n' % (c, rep[g[c]])).encode())
h.update(open(D + 'rutg_on_backbone.tsv', 'rb').read())
print(h.hexdigest())
