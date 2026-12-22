import sys, collections
W, truth, gfa, onex, K = sys.argv[1].rstrip('/') + '/', sys.argv[2], sys.argv[3], float(sys.argv[4]), int(sys.argv[5])
LN = {}; RD = {}
for l in open(gfa):
    if l[0] != 'S': continue
    f = l.split('\t'); d = {x[:2]: x[5:] for x in f[3:]}
    LN[f[1]] = int(d['LN']); RD[f[1]] = int(d.get('rd', 0))
seg = {}
for l in open(W + 'read_seg.tsv'):
    r, u = l.rstrip('\n').split('\t')[:2]; seg[r] = u
bin = {}
for l in open(W + 'read_bin_shared.tsv'):
    f = l.split()
    if len(f) >= 2 and f[1].isdigit() and 1 <= int(f[1]) <= K: bin[f[0]] = int(f[1])
piece = {l.split('\t')[0] for l in open(W + 'pieces.tsv')}
named = {l.split('\t')[0] for l in open(W + 'seg_bin.tsv')}
onbb = {l.split('\t')[0] for l in open(W + 'rutg_on_backbone.tsv')}
shared = {l.split('\t')[0] for l in open(W + 'shared_blocks.tsv')}
def cls(r):
    u = seg.get(r)
    if u is None: return 'read on no unitig'
    cn = RD.get(u, 0) / onex
    if u not in piece:
        if cn >= 1.5: return 'collapsed unitig, no bin found'
        if cn < 0.5: return 'low-depth unitig, under 20 kb' if LN.get(u, 0) < 20000 else 'low-depth unitig, 20 kb or more, not a path'
        return 'single-copy depth, not a path'
    if u not in onbb: return 'path with no placement on a primary contig'
    if u not in named: return 'path placed, not labelled'
    return 'labelled unitig, read not assigned'
cats = collections.defaultdict(lambda: [0] * (K + 1)); tot = [0] * (K + 1); un = [0] * (K + 1)
ulen = collections.defaultdict(set)
for l in open(truth):
    r, c, h = l.split('\t')[:3]; h = int(h); tot[h] += 1
    if r in bin: continue
    un[h] += 1; k = cls(r); cats[k][h] += 1; ulen[(k, h)].add(seg.get(r))
print('truth haplotype'.ljust(48) + ''.join('%10d' % h for h in range(1, K + 1)))
print('unplaced reads'.ljust(48) + ''.join('%10d' % un[h] for h in range(1, K + 1)))
print('unplaced, % of the haplotype'.ljust(48) + ''.join('%10.1f' % (100 * un[h] / tot[h]) for h in range(1, K + 1)))
for k in sorted(cats, key=lambda x: -sum(cats[x])):
    print(('  ' + k).ljust(48) + ''.join('%10.1f' % (100 * cats[k][h] / tot[h]) for h in range(1, K + 1)))
print('\nhaplotype 1, unitigs behind each cause (count, Mb):')
for k in sorted(cats, key=lambda x: -cats[x][1]):
    us = [u for u in ulen[(k, 1)] if u]
    print('  %-46s %6d %8.1f' % (k, len(us), sum(LN.get(u, 0) for u in us) / 1e6))
