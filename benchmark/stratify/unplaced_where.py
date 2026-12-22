import sys, collections
W, truth, win, K = sys.argv[1].rstrip('/') + '/', sys.argv[2], sys.argv[3], int(sys.argv[4])
al = {}
for l in open(win):
    f = l.rstrip('\n').split('\t')
    if f[0] == 'hapseq': continue
    al[(f[0], int(f[1]))] = float(f[3])
placed = set()
for l in open(W + 'read_bin_shared.tsv'):
    f = l.split()
    if len(f) >= 2 and f[1].isdigit() and 1 <= int(f[1]) <= K: placed.add(f[0])
bands = [(0, 0.05, 'under 5%'), (0.05, 0.25, '5 to 25%'), (0.25, 0.75, '25 to 75%'), (0.75, 1.01, '75% or more')]
n = collections.defaultdict(lambda: collections.Counter())
for l in open(truth):
    r, c, h, pos = l.rstrip('\n').split('\t')[:4]
    a = al.get(('%s_%s' % (c, h), int(pos) // 100000))
    if a is None: continue
    b = [x[2] for x in bands if x[0] <= a < x[1]][0]
    n[(int(h), b)]['all'] += 1
    if r not in placed: n[(int(h), b)]['un'] += 1
print('share of the window covered by the other copies | per truth haplotype: reads (thousands), unplaced %')
for _, _, b in bands:
    print('%-14s' % b + ''.join('  hap%d %6.0f %5.1f' % (h, n[(h, b)]['all'] / 1e3, 100 * n[(h, b)]['un'] / max(1, n[(h, b)]['all'])) for h in range(1, K + 1)))
for h in range(1, K + 1):
    u = sum(n[(h, b)]['un'] for _, _, b in bands); lo = n[(h, 'under 5%')]['un'] + n[(h, '5 to 25%')]['un']
    print('hap%d: %.1f%% of its unplaced reads are in windows covered under 25%%' % (h, 100 * lo / max(1, u)))
