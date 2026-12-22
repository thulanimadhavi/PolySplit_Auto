import sys, random
clusters, paf, out = sys.argv[1:4]
random.seed(0)
g = {}
for line in open(clusters):
    if line.startswith('#'):
        continue
    f = line.split()
    for c in f[2:]:
        g.setdefault(c, []).append(f[0])
seen = set()
with open(out, 'w') as o:
    for line in open(paf):
        f = line.rstrip('\n').split('\t')
        if f[0] in seen or f[1] not in g:
            continue
        seen.add(f[0])
        o.write(f[0] + '\t' + random.choice(g[f[1]]) + '\n')
