import sys, collections, numpy as np
from scipy.optimize import linear_sum_assignment
truth, assign, K = sys.argv[1], sys.argv[2], int(sys.argv[3])
bin = {}
for l in open(assign):
    f = l.split()
    if len(f) >= 2 and f[1].isdigit(): bin[f[0]] = int(f[1])
C = collections.defaultdict(lambda: np.zeros((K, K + 1)))
for l in open(truth):
    r, c, h = l.split('\t')[:3]
    p = bin.get(r, 0)
    C[c][int(h) - 1, p if 1 <= p <= K else 0] += 1
tot = np.zeros(K); ok = np.zeros(K); conf = np.zeros((K, K + 1))
print('chrom ' + ' '.join('hap%d' % (h + 1) for h in range(K)))
for c in sorted(C, key=lambda x: int(''.join(ch for ch in x if ch.isdigit()))):
    M = C[c]; ri, ci = linear_sum_assignment(-M[:, 1:])
    hp = {h: p for h, p in zip(ri, ci)}; ph = {p: h for h, p in hp.items()}
    acc = [100 * M[h, hp[h] + 1] / M[h].sum() for h in range(K)]
    print('%-5s ' % c + ' '.join('%5.1f' % a for a in acc))
    for h in range(K):
        tot[h] += M[h].sum(); ok[h] += M[h, hp[h] + 1]
        conf[h, K] += M[h, 0]
        for p in range(K):
            conf[h, ph[p]] += M[h, p + 1]
print('all   ' + ' '.join('%5.1f' % (100 * ok[h] / tot[h]) for h in range(K)))
print('reads ' + ' '.join('%d' % t for t in tot))
print('\nshare of each truth haplotype placed in the bin matched to haplotype (rows truth, last column unplaced):')
for h in range(K):
    print('hap%d ' % (h + 1) + ' '.join('%5.1f' % (100 * conf[h, j] / tot[h]) for j in range(K + 1)))
err = tot - ok
print('\nshare of all errors by truth haplotype: ' + ' '.join('%.1f' % (100 * e / err.sum()) for e in err))
