#!/usr/bin/env python3
"""Subtract the random-ligation background from the unitig contact table.

Random (uncrosslinked) ligation joins two unitigs in proportion to the product of their lengths, whatever
their distance, so its expected count for a pair is rho * L_u * L_v. We remove that, keep only what is left
above it, and name piles from the rest.

rho is read off the data, not set: the contact density D_gh = C_gh / (L_g L_h) between every pair of
chromosome groups g != h (groups from a first Louvain pass on the raw table), and rho = the median of D_gh
weighted by L_g L_h. Most inter-group sequence mass lies between different chromosomes, whose contacts are
almost all random, so the weighted median lands on the random floor. Groups that are pieces of one chromosome
split apart by Louvain carry real contacts, but they are a minority of that mass, and a median ignores them.

usage: hic_bgsub.py PAIRS_IN LINKS_GFA CHROMGRP_PKL PAIRS_OUT"""
import sys, pickle, collections, numpy as np
PIN, GFA, CG, POUT = sys.argv[1:5]
L = {}
for l in open(GFA):
    if l[0] != 'S': continue
    f = l.rstrip('\n').split('\t'); n = len(f[2]) if f[2] != '*' else 0
    for t in f[3:]:
        if t.startswith('LN:i:'): n = int(t[5:])
    L[f[1]] = n
d = pickle.load(open(CG, 'rb')); ubb, grp = d['ubb'], d['grp']
g_of = {u: grp[b] for u, b in ubb.items() if b in grp}
Lg = collections.Counter()
for u, g in g_of.items(): Lg[g] += L.get(u, 0)
Cgh = collections.Counter(); tot = 0.0
for l in open(PIN):
    a, b, n = l.rstrip('\n').split('\t'); n = float(n); tot += n
    ga, gb = g_of.get(a), g_of.get(b)
    if ga is None or gb is None or ga == gb: continue
    Cgh[(min(ga, gb), max(ga, gb))] += n
gs = sorted(Lg); dens, wts = [], []
for i, g in enumerate(gs):
    for h in gs[i + 1:]:
        w = Lg[g] * Lg[h]
        if w <= 0: continue
        dens.append(Cgh.get((g, h), 0.0) / w); wts.append(w)
dens = np.array(dens); wts = np.array(wts, float)
o = np.argsort(dens); cw = np.cumsum(wts[o]) / wts.sum()
rho = float(dens[o][np.searchsorted(cw, 0.5)])
Ltot = sum(L.values()); all_pairs = (Ltot ** 2 - sum(v * v for v in L.values())) / 2
print(f"[bgsub] groups {len(gs)}; group pairs {len(dens):,}; random-ligation density rho = {rho:.4e} per bp^2")
print(f"[bgsub] expected random contacts over all unitig pairs = {rho * all_pairs:,.0f} of {tot:,.0f} "
      f"({100 * rho * all_pairs / max(tot, 1):.1f}%)")
kept = removed = 0.0; npair = 0
with open(POUT, 'w') as out:
    for l in open(PIN):
        a, b, n = l.rstrip('\n').split('\t'); n = float(n)
        r = n - rho * L.get(a, 0) * L.get(b, 0)
        if r > 0: out.write(f"{a}\t{b}\t{r:.4f}\n"); kept += r; npair += 1
        removed += n - max(r, 0)
print(f"[bgsub] pairs kept {npair:,}; contacts kept {kept:,.0f}, removed {removed:,.0f}")
