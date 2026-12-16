import argparse, collections, pickle, sys

ap = argparse.ArgumentParser()
ap.add_argument('--fai', required=True)
ap.add_argument('--paf', required=True)
ap.add_argument('--chromgrp', required=True)
ap.add_argument('--nchr', type=int, required=True)
ap.add_argument('--out', required=True)
a = ap.parse_args()

CG = pickle.load(open(a.chromgrp, 'rb'))
grp, blen = CG['grp'], CG['blen']

# the backbone carries >1 copy of the genome, so most Louvain communities are tiny;
# the real chromosomes are the nchr largest by span
span = collections.Counter()
for c, g in grp.items():
    span[g] += blen.get(c, 0)
main = {g for g, _ in span.most_common(a.nchr)}

parts = collections.defaultdict(lambda: [0])
for c in grp:
    if '#' in c:
        b, o = c.split('#'); parts[b].append(int(o))

clen = {}
for line in open(a.fai):
    f = line.split('\t'); clen[f[0]] = int(f[1])

hits = collections.defaultdict(collections.Counter)
for line in open(a.paf):
    f = line.rstrip('\n').split('\t')
    if len(f) < 10: continue
    # a broken contig is keyed <contig>#<start>; pick the part the hit falls in
    mid = (int(f[7]) + int(f[8])) / 2
    part = max((o for o in parts.get(f[5], [0]) if o <= mid), default=0)
    g = grp.get(f[5] + '#%d' % part if part else f[5])
    if g in main: hits[f[0]][g] += int(f[9])

assign, ambig, nohit = {}, 0, []
for c in clen:
    h = hits.get(c)
    if not h:
        nohit.append(c); continue
    top = h.most_common(2)
    assign[c] = top[0][0]
    if len(top) > 1 and top[1][1] >= 0.5 * top[0][1]: ambig += 1

gs = collections.Counter(); gn = collections.Counter()
for c, g in assign.items(): gs[g] += clen[c]; gn[g] += 1
tot = sum(clen.values())
if not gs:
    sys.stderr.write('transfer_groups: nothing assigned\n'); sys.exit(1)

print('contigs %d  %.1f Mb' % (len(clen), tot/1e6))
print('assigned %d contigs  %.1f Mb (%.1f%%)' % (len(assign), sum(gs.values())/1e6, 100*sum(gs.values())/tot))
print('no backbone hit %d contigs  %.1f Mb' % (len(nohit), sum(clen[c] for c in nohit)/1e6))
print('contigs whose 2nd group is >=50%% of the best: %d' % ambig)
print('%-8s %10s %7s' % ('group', 'span_Mb', 'nctg'))
for g, s in gs.most_common(): print('%-8s %10.1f %7d' % (g, s/1e6, gn[g]))
sp = sorted(gs.values())
print('groups %d  spread %.2fx  target %.1f Mb' % (len(gs), sp[-1]/sp[0], tot/a.nchr/1e6))

with open(a.out, 'w') as f:
    f.write('#Group\tnContigs\tContigs\n')
    for i, (g, s) in enumerate(gs.most_common(), 1):
        cs = sorted([c for c, gg in assign.items() if gg == g], key=lambda c: -clen[c])
        f.write('group%d_%dbp\t%d\t%s\n' % (i, s, len(cs), ' '.join(cs)))
