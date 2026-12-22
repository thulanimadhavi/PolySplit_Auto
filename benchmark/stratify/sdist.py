import sys, os, pickle
from collections import defaultdict
D = os.path.join(sys.argv[1], ''); K = int(sys.argv[2])
I = pickle.load(open(D + 'idx.pkl', 'rb')); pidx = I['pidx']
P = pickle.load(open(D + 'prep1.pkl', 'rb')); utg_piece = P['utg_piece']
iv = defaultdict(list)
for u, rs in P['bb_rows'].items():
    i = pidx[utg_piece[u]]
    for (b, s, e, m) in rs:
        if e > s: iv[b].append((s, e, i))
G = pickle.load(open(D + 'chromgrp.pkl', 'rb')); total = sum(G['blen'].values())
h = defaultdict(int)
for b, lst in iv.items():
    ev = defaultdict(list)
    for s, e, i in lst: ev[s].append((1, i)); ev[e].append((-1, i))
    cnt = defaultdict(int); prev = None
    for x in sorted(ev):
        if prev is not None and x > prev and cnt: h[len(cnt)] += x - prev
        for d, i in ev[x]:
            cnt[i] += d
            if cnt[i] == 0: del cnt[i]
        prev = x
cov = sum(h.values())
print('primary contig extent %.1f Mb; covered by a path %.1f%%' % (total / 1e6, 100 * cov / total))
row = [100 * (total - cov) / total] + [100 * h[k] / total for k in range(1, K + 1)] + [100 * sum(v for k, v in h.items() if k > K) / total]
print('SDIST 0..K,>K: ' + ' '.join('%.1f' % x for x in row))
print('MEAN paths per covered base %.2f' % (sum(k * v for k, v in h.items()) / cov))
