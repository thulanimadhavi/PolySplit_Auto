import sys, pickle, collections, numpy as np
W, truth, gfa, K = sys.argv[1].rstrip('/') + '/', sys.argv[2], sys.argv[3], int(sys.argv[4])
d = pickle.load(open(W + 'arm_none.pkl', 'rb')); I = pickle.load(open(W + 'idx.pkl', 'rb'))
solved, pg, pidx = d['solved'], d['pg'], I['pidx']
Wm = np.load(W + 'Mloc_W.npy'); R = np.load(W + 'Mloc_R.npy')
LN = {}
for l in open(gfa):
    if l[0] == 'S':
        f = l.split('\t'); LN[f[1]] = int(f[3][5:])
u2p = {}
for l in open(W + 'pieces.tsv'):
    f = l.rstrip('\n').split('\t'); u2p[f[0]] = f[1]
gsize = collections.Counter(pg[pg >= 0].tolist())
def why(u):
    i = pidx[u2p[u]]
    if solved[i]: return None
    if pg[i] < 0: return 'no chromosome group'
    same = (pg == pg[i]); same[i] = False
    w = np.abs(Wm[i][same]).sum(); r = np.abs(R[i][same]).sum()
    if gsize[pg[i]] < 2: return 'alone in its chromosome group'
    if w < 1e-9 and r < 1e-9: return 'no Hi-C contact and no shared interval within its group'
    return 'in a small component of its group'
seg = {}
for l in open(W + 'read_seg.tsv'):
    r, u = l.rstrip('\n').split('\t')[:2]; seg[r] = u
placed = set()
for l in open(W + 'read_bin_shared.tsv'):
    f = l.split()
    if len(f) >= 2 and f[1].isdigit() and 1 <= int(f[1]) <= K: placed.add(f[0])
cat = collections.defaultdict(lambda: collections.Counter()); us = collections.defaultdict(set); bychr = collections.defaultdict(lambda: collections.Counter())
tot = collections.Counter(); totc = collections.Counter()
for l in open(truth):
    r, c, h = l.split('\t')[:3]; h = int(h); tot[h] += 1; totc[(c, h)] += 1
    if r in placed: continue
    u = seg.get(r)
    if u is None or u not in u2p: continue
    k = why(u)
    if k is None: continue
    cat[k][h] += 1; us[(k, h)].add(u); bychr[c][h] += 1
print('cause, % of the reads of each truth haplotype'.ljust(60) + ''.join('%8d' % h for h in range(1, K + 1)))
for k in cat:
    print(('  ' + k).ljust(60) + ''.join('%8.1f' % (100 * cat[k][h] / tot[h]) for h in range(1, K + 1)))
    for h in (1, 3):
        L = sorted(LN[u] for u in us[(k, h)])
        if L: print('     hap%d: %d unitigs, %.1f Mb, median %.0f kb, largest %.0f kb' % (h, len(L), sum(L) / 1e6, L[len(L) // 2] / 1e3, L[-1] / 1e3))
print('\nunlabelled-path reads, % of each chromosome-haplotype')
for c in sorted(bychr, key=lambda x: int(''.join(ch for ch in x if ch.isdigit()))):
    print('  %-6s' % c + ''.join('%8.1f' % (100 * bychr[c][h] / totc[(c, h)]) for h in range(1, K + 1)))
print('\ngroups:', len(gsize), 'sizes', sorted(gsize.values(), reverse=True)[:30], ' paths without group:', int((pg < 0).sum()), ' unsolved:', int((~solved).sum()))
