import sys, collections, numpy as np

PIN, GFA, POUT = sys.argv[1:4]
seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1

ul, ln = [], []
for l in open(GFA):
    if l[0] != 'S': continue
    g = l.rstrip('\n').split('\t')
    n = len(g[2]) if g[2] != '*' else 0
    for t in g[3:]:
        if t.startswith('LN:i:'): n = int(t[5:])
    ul.append(g[1]); ln.append(n)
ln = np.array(ln, float)
p = ln / ln.sum()

real = 0; real_pairs = 0
for l in open(PIN):
    real += int(l.rstrip('\n').split('\t')[2]); real_pairs += 1
print(f"real: {real_pairs:,} pairs, {real:,} contacts over {len(ul):,} unitigs")

rng = np.random.default_rng(seed)
add = collections.Counter(); done = 0
while done < real:
    k = min(real - done, 5_000_000)
    a = rng.choice(len(ul), size=k, p=p); b = rng.choice(len(ul), size=k, p=p)
    ok = a != b
    for i, j in zip(a[ok], b[ok]):
        u, v = (ul[i], ul[j]) if ul[i] < ul[j] else (ul[j], ul[i])
        add[(u, v)] += 1
    done += k

with open(POUT, 'w') as o:
    tot = 0
    for (u, v), c in add.items():
        o.write(f"{u}\t{v}\t{c}\n"); tot += c
print(f"random: {len(add):,} pairs, {tot:,} contacts -> {POUT}")
