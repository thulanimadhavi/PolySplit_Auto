#!/usr/bin/env python3
"""Shared blocks: the multi-copy contigs the naming step cannot label.

A contig whose depth says c copies holds sequence that c homologs share. On this data those copies are
identical (about one balanced difference per 190 kb), so nothing in the reads says which copy a read came
from. Instead of dropping the reads we decide which c piles the block belongs to, from its own Hi-C contacts
to contigs that already carry a label, divided by how much labelled sequence of each pile the block actually
touches (so a pile does not win by having more sequence nearby).

Only contacts to labelled contigs on the block's OWN chromosome group are counted: a pile label means a
different homolog on each chromosome (global matching scores 38.6% against 84.0% per chromosome), so pooling
contacts across chromosomes adds up labels that do not refer to the same thing. Before this restriction 58.4%
of the contacts used on sainfoin came from another chromosome, and 56 of 87 blocks were placed mostly on
off-chromosome evidence.

Two outputs, because the right answer differs by use:
  read_pile_shared.tsv  one pile per read (the best one), for scoring, where a read can hold one label only
  shared_blocks.tsv     the block, its copy number and its c piles, for assembly, where the block belongs in
                        every one of those piles; its reads are dealt out evenly between them so each pile
                        keeps the depth it has everywhere else

usage: shared_blocks.py WORKDIR ONEX [LINKS_GFA]"""
import sys, os, collections, hashlib, pickle, numpy as np
W = sys.argv[1].rstrip('/'); ONEX = float(sys.argv[2])
GFA = sys.argv[3] if len(sys.argv) > 3 else None
if not GFA:
    for c in ('utg.noseq.gfa', 'links.gfa'):
        if os.path.exists(f"{W}/{c}"): GFA = f"{W}/{c}"; break
if not GFA: sys.exit("give the links gfa as the third argument")

rd, L = {}, {}
for l in open(GFA):
    if l[0] != 'S': continue
    f = l.rstrip('\n').split('\t')
    L[f[1]] = len(f[2]) if f[2] != '*' else 0
    for t in f[3:]:
        if t.startswith('rd:i:'): rd[f[1]] = int(t[5:])
        elif t.startswith('LN:i:'): L[f[1]] = int(t[5:])
pile = {}
for l in open(f"{W}/seg_pile.tsv"):
    f = l.rstrip('\n').split('\t')
    if len(f) >= 3: pile[f[0]] = f[2]

# contig -> chromosome group, by its best backbone placement, as lf_chrom_groups.py does
grp = pickle.load(open(f"{W}/chromgrp.pkl", 'rb'))['grp']
bestp = {}
for ln in open(f"{W}/rutg_on_backbone.tsv"):
    p = ln.rstrip('\n').split('\t'); u = p[0]; m = int(p[4])
    if u not in bestp or m > bestp[u][1]: bestp[u] = (p[1], m)
ugrp = {u: grp.get(v[0]) for u, v in bestp.items()}

copies = {u: int(round(rd[u] / ONEX)) for u in rd}
cand = [u for u in rd if u not in pile and copies.get(u, 0) >= 2]
nog = sum(1 for u in cand if ugrp.get(u) is None)
print(f"[shared] labelled contigs {len(pile):,}; unlabelled multi-copy contigs {len(cand):,} "
      f"({sum(L.get(u,0) for u in cand)/1e6:.1f} Mb); {nog:,} of those have no chromosome group")

cs = set(cand)
cnt = collections.defaultdict(collections.Counter); seen = collections.defaultdict(set)
kept = dropped = 0.0
for l in open(f"{W}/hic_utg_pairs.tsv"):
    a, b, n = l.rstrip('\n').split('\t'); n = float(n)
    for u, v in ((a, b), (b, a)):
        if u in cs and v in pile:
            gu, gv = ugrp.get(u), ugrp.get(v)
            if gu is None or gv is None or gu != gv: dropped += n; continue
            kept += n; cnt[u][pile[v]] += n; seen[u].add(v)
print(f"[shared] contacts kept (same chromosome) {kept:,.0f}; dropped (other chromosome) {dropped:,.0f}")
blen = collections.defaultdict(collections.Counter)
for u, ms in seen.items():
    for v in ms: blen[u][pile[v]] += L.get(v, 0)

rows = []
for u in cand:
    cn = cnt.get(u)
    if not cn: continue
    sc = {p: v / max(blen[u][p], 1) for p, v in cn.items()}
    order = sorted(sc, key=sc.get, reverse=True)
    c = min(copies[u], len(order))
    tot = sum(sc.values())
    rows.append((u, copies[u], order[:c], sc[order[0]] / tot if tot else 0, int(sum(cn.values()))))
print(f"[shared] blocks placed: {len(rows):,} of {len(cand):,} (the rest have no same-chromosome Hi-C contact to a label)")
if rows:
    sh = np.array([r[3] for r in rows])
    print(f"[shared] normalised contact on the best pile: median {np.median(sh)*100:.1f}% "
          f"(1/K would mean no preference)")
with open(f"{W}/shared_blocks.tsv", 'w') as o:
    o.write("contig\tcopies\tpiles\tbest_share\tcontacts\n")
    for u, c, ps, s, n in rows: o.write(f"{u}\t{c}\t{','.join(ps)}\t{s:.3f}\t{n}\n")

best = {r[0]: r[2][0] for r in rows}; allp = {r[0]: r[2] for r in rows}
have = set()
n1 = n2 = 0
with open(f"{W}/read_pile_shared.tsv", 'w') as o:
    for l in open(f"{W}/read_pile.tsv"): o.write(l); have.add(l.split('\t')[0])
    for l in open(f"{W}/read_seg.tsv"):
        r, u = l.rstrip('\n').split('\t')[:2]
        if r in have or u not in best: continue
        o.write(f"{r}\t{best[u]}\n"); n1 += 1
# assembly view: deal each block's reads out evenly between its piles, by a hash of the read name
with open(f"{W}/read_pile_assembly.tsv", 'w') as o:
    for l in open(f"{W}/read_pile.tsv"): o.write(l)
    for l in open(f"{W}/read_seg.tsv"):
        r, u = l.rstrip('\n').split('\t')[:2]
        if r in have or u not in allp: continue
        ps = allp[u]; h = int(hashlib.md5(r.encode()).hexdigest()[:8], 16)
        o.write(f"{r}\t{ps[h % len(ps)]}\n"); n2 += 1
print(f"[shared] reads added: {n1:,} (one best pile, for scoring) / {n2:,} (dealt between piles, for assembly)")
