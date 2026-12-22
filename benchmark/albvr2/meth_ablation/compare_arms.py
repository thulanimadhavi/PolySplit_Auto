import sys, itertools, numpy as np
W, S, K = sys.argv[1].rstrip('/') + '/', sys.argv[2].rstrip('/') + '/', int(sys.argv[3])

def reads(p):
    d = {}
    for ln in open(p):
        f = ln.split()
        if len(f) >= 2 and f[1].isdigit(): d[f[0]] = int(f[1])
    return d

def moved(a, b):
    c = np.zeros((K + 1, K + 1))
    both = 0
    for r, x in a.items():
        y = b.get(r)
        if y is None or not (1 <= x <= K and 1 <= y <= K): continue
        c[x, y] += 1; both += 1
    best = max(sum(c[i + 1, p[i] + 1] for i in range(K)) for p in itertools.permutations(range(K)))
    return both, 100 * (1 - best / both)

def labels(p):
    return {f[1]: int(f[2]) for f in (ln.split() for ln in open(p)) if len(f) >= 3}

def pieces(a, b):
    c = np.zeros((K + 1, K + 1)); n = 0
    for k, x in a.items():
        y = b.get(k)
        if y is None: continue
        c[x, y] += 1; n += 1
    return n, c

base = reads(S + 'read_bin_shared.tsv')
print('reads with a bin, uncoupled: %d' % len(base))
for tag in ('meth', 'ctl'):
    r = reads(W + 'fin_%s/read_bin_shared.tsv' % tag)
    n, m = moved(base, r)
    print('%-5s reads with a bin %d; in both %d; in a different bin than uncoupled: %.2f%%' % (tag, len(r), n, m))
a = reads(W + 'fin_meth/read_bin_shared.tsv'); b = reads(W + 'fin_ctl/read_bin_shared.tsv')
print('meth vs ctl: in a different bin %.2f%%' % moved(a, b)[1])

Wm = np.load(W + 'Mloc_W.npy'); iu = np.triu_indices(Wm.shape[0], 1); w = np.abs(Wm[iu]); nz = w > 0
import pickle
pid = pickle.load(open(W + 'idx.pkl', 'rb'))['pidx']
def same(p):
    lab = np.zeros(Wm.shape[0], dtype=int)
    for k, v in labels(p).items():
        if k in pid: lab[pid[k]] = v
    s = lab[iu[0]] == lab[iu[1]]
    ok = (lab[iu[0]] > 0) & (lab[iu[1]] > 0) & nz
    return s, ok
print('per-solution agreement with the uncoupled solution of the same seed, over piece pairs in Hi-C contact (weighted by contact):')
for s in range(1, 12):
    u = W + ('arm_singleseed.tsv' if s == 1 else 'arm_seed%d.tsv' % s)
    s0, ok0 = same(u); out = []
    for tag in ('meth', 'ctl'):
        s1, ok1 = same(W + '%s_seed%d.tsv' % (tag, s)); ok = ok0 & ok1
        out.append('%s %.2f%%' % (tag, 100 * (w[ok] * (s0[ok] == s1[ok])).sum() / w[ok].sum()))
    print('  seed %2d  %s' % (s, '  '.join(out)))
for tag in ('meth', 'ctl'):
    print(tag, 'selection:', ' '.join(ln.strip() for ln in open(W + 'log_select_%s.txt' % tag) if ln.startswith('selected')))
