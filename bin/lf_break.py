#!/usr/bin/env python3
import os, pickle, collections, numpy as np
D = os.path.join(os.environ['LF_WORK'], '')
MINW = float(os.environ.get('LF_BREAK_MINLEN', '10e6'))
SCORE = float(os.environ.get('LF_BREAK_SCORE', '2.5'))
EPS = 0.02

rows = collections.defaultdict(list); best = {}
for ln in open(D + 'rutg_on_backbone.tsv'):
    u, b, s, e, m = ln.rstrip('\n').split('\t'); s, e, m = int(s), int(e), int(m)
    rows[u].append((b, s, e, m))
    if u not in best or m > best[u][1]: best[u] = (b, m)
ubb = {u: v[0] for u, v in best.items()}
cg = pickle.load(open(D + 'chromgrp.pkl', 'rb')); grp, blen = cg['grp'], cg['blen']
span = collections.Counter()
for b, g in grp.items(): span[g] += blen.get(b, 0)
T = sum(span.values())
big = sorted(g for g, v in span.items() if v >= 0.01 * T); gi = {g: i for i, g in enumerate(big)}

# position and weight of each unitig on its best contig
cen = {}; wt = {}
for u, b in ubb.items():
    r = [(s, e, m) for bb, s, e, m in rows[u] if bb == b]
    w = sum(x[2] for x in r); wt[u] = w; cen[u] = sum((s + e) / 2 * m for s, e, m in r) / max(w, 1)

# Hi-C contact of each unitig with each chromosome group, own contig excluded
A = collections.defaultdict(lambda: np.zeros(len(big))); tg = np.zeros(len(big))
for ln in open(D + 'hic_utg_pairs.tsv'):
    u, v, c = ln.rstrip('\n').split('\t'); c = float(c)
    a, b = ubb.get(u), ubb.get(v)
    if a is None or b is None or a == b: continue
    ga, gb = gi.get(grp.get(a)), gi.get(grp.get(b))
    if ga is not None: tg[ga] += c; A[v][ga] += c
    if gb is not None: tg[gb] += c; A[u][gb] += c
tg[tg == 0] = 1.0

def excess(v):
    t = v.sum()
    if t <= 0: return np.zeros(len(v))
    x = v / t
    return np.maximum(x - np.median(x), 0)

def top(v):
    e = excess(v); o = np.argsort(-e)
    return o[0], (e[o[0]] + EPS) / (e[o[1]] + EPS)

def foreign(v, o, home):
    e, f = excess(v), excess(o); k = np.argsort(-e); g = k[0]
    if g == home: return 0.0
    return min((e[g] + EPS) / (e[k[1]] + EPS), (e[g] + EPS) / (f[g] + EPS))

def split(us, home):
    if len(us) < 2: return []
    w = np.cumsum([wt[u] for u in us])
    if w[-1] < 2 * MINW: return []
    P = np.cumsum(np.array([A[u] / tg for u in us]), axis=0); bc = None
    for i in range(len(us) - 1):
        if w[i] < MINW or w[-1] - w[i] < MINW: continue
        l, r = P[i], P[-1] - P[i]
        sl, sr = foreign(l, r, home), foreign(r, l, home); sc = max(sl, sr)
        if sc > 0 and (bc is None or sc > bc[0]):
            bc = (sc, sl >= sr, top(l)[0] if sl >= sr else home, top(r)[0] if sr > sl else home)
    if bc is None: return []
    if bc[0] < SCORE: return [('no', bc[0])]
    sc, left, hl, hr = bc; g = hl if left else hr
    # place the cut at the change point of contact with the foreign group
    E = [excess(A[u] / tg) for u in us]
    f = np.array([(e[g] + EPS) / (e[g] + e[home] + 2 * EPS) for e in E])
    ww = np.array([wt[u] if A[u].sum() > 0 else 0.0 for u in us])
    cw, cf = np.cumsum(ww), np.cumsum(ww * f); bo = None
    for i in range(len(us) - 1):
        if w[i] < MINW or w[-1] - w[i] < MINW or cw[i] <= 0 or cw[-1] - cw[i] <= 0: continue
        d = cf[i] / cw[i] - (cf[-1] - cf[i]) / (cw[-1] - cw[i])
        x = (d if left else -d) * np.sqrt(cw[i] * (cw[-1] - cw[i]) / cw[-1])
        if bo is None or x > bo[0]: bo = (x, i)
    if bo is None: return []
    i = bo[1]; x = int((cen[us[i]] + cen[us[i + 1]]) / 2)
    return split(us[:i + 1], hl) + [('cut', x, sc, hl, hr, w[i], w[-1] - w[i])] + split(us[i + 1:], hr)

byc = collections.defaultdict(list)
for u, b in ubb.items(): byc[b].append(u)
cuts = {}
with open(D + 'breaks.tsv', 'a') as rep:
    for b, us in sorted(byc.items()):
        home = gi.get(grp.get(b))
        if home is None: continue
        us.sort(key=lambda u: cen[u])
        res = split(us, home)
        cs = sorted(r[1:] for r in res if r[0] == 'cut')
        # drop a cut whose two sides ended up with the same group
        lab = [cs[0][2]] + [c[3] for c in cs] if cs else []
        cs = [c for k, c in enumerate(cs) if lab[k] != lab[k + 1]]
        for x, sc, hl, hr, wl, wr in cs:
            rep.write(f"{b}\t{blen[b]}\t{x}\t{sc:.2f}\t{big[hl]}\t{wl / 1e6:.1f}\t{big[hr]}\t{wr / 1e6:.1f}\n")
        if cs: cuts[b] = [c[0] for c in cs]
        for r in res:
            if r[0] == 'no' and r[1] >= 1.5: print(f"  {b}: not broken, best score {r[1]:.2f}")

n = 0
with open(D + 'rutg_on_backbone.broken.tsv', 'w') as o:
    for ln in open(D + 'rutg_on_backbone.tsv'):
        p = ln.rstrip('\n').split('\t')
        if p[1] in cuts:
            mid = (int(p[2]) + int(p[3])) / 2; k = sum(1 for x in cuts[p[1]] if mid >= x)
            if k:
                off = cuts[p[1]][k - 1]; base, _, o0 = p[1].partition('#')
                p[1] = f"{base}#{int(o0 or 0) + off}"; n += 1
                p[2] = str(max(int(p[2]) - off, 0)); p[3] = str(max(int(p[3]) - off, 1))
        o.write('\t'.join(p) + '\n')
print(f"cuts {sum(len(v) for v in cuts.values())} in {len(cuts)} contigs; {n} placements renamed")
