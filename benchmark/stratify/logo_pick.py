import sys, glob, re, collections
ST = sys.argv[1]
acc = collections.defaultdict(dict)
for f in glob.glob(ST + '/logs_v7hyb_logo_*.log'):
    ds = re.search(r'logo_(\w+)\.log', f).group(1)
    for l in open(f):
        m = re.match(r'cfg=(\S+) .*ALL-READ ([0-9.]+)', l)
        if m: acc[ds][m.group(1)] = float(m.group(2))
gen = sorted(acc); cfgs = sorted(set.intersection(*[set(acc[d]) for d in gen]))
print('configs complete on all genomes:', len(cfgs), cfgs)
for d in gen:
    best = max(cfgs, key=lambda c: (sum(acc[o][c] for o in gen if o != d), c == 'fr0.5_sc2.5'))
    print('%s held out: chosen %s -> %.1f ; paper setting fr0.5_sc2.5 -> %.1f' % (d, best, acc[d][best], acc[d].get('fr0.5_sc2.5', float('nan'))))
