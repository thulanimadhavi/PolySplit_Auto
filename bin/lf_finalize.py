#!/usr/bin/env python3
"""Keep the pieces Hi-C could name (a piece with no coupling to any other piece has no evidence and is
dropped rather than guessed), write seg_pile.tsv (unitig, piece, pile) and read_pile.tsv (read, pile).
usage: lf_finalize.py WORKDIR"""
import sys, os, pickle
from collections import Counter, defaultdict
W = sys.argv[1].rstrip('/')
d = pickle.load(open(f"{W}/arm_none.pkl", "rb")); I = pickle.load(open(f"{W}/idx.pkl", "rb"))
solved, pidx = d["solved"], I["pidx"]; pile = {}; kept = dropped = 0
with open(f"{W}/seg_pile.tsv", "w") as o:
    for ln in open(f"{W}/arm_none.tsv"):
        u, pc, l = ln.rstrip("\n").split("\t")
        if solved[pidx[pc]]: o.write(ln); pile[u] = l; kept += 1
        else: dropped += 1
# low-depth unitigs take the label of the labelled unitigs they are linked to in the unitig graph.
# LF_LOWNB=2: every low-depth unitig with such a link takes that label, the others keep the annealed one.
# LF_LOWNB=1: only low-depth unitigs the annealer did not label are given one.
MODE = os.environ.get("LF_LOWNB", "")
G, ONEX = os.environ.get("LF_GFA", ""), float(os.environ.get("LF_ONEX", "0") or 0)
if MODE in ("1", "2") and G and ONEX > 0:
    MINLEN = int(os.environ.get("LF_SC_MINLEN", "20000") or 0)
    low = set(); adj = defaultdict(set)
    for ln in open(G):
        if ln[0] == "S":
            g = ln.split(); rd = L = 0
            for t in g[3:]:
                if t.startswith("rd:i:"): rd = int(t[5:])
                elif t.startswith("LN:i:"): L = int(t[5:])
            if rd / ONEX < 0.5 and (g[1] in pile or (MODE == "1" and L >= MINLEN)): low.add(g[1])
        elif ln[0] == "L":
            f = ln.split("\t"); adj[f[1]].add(f[3]); adj[f[3]].add(f[1])
    new = {}
    for u in low:
        if MODE == "1" and u in pile: continue
        v = Counter(pile[y] for y in adj.get(u, ()) if y in pile and y not in low).most_common(2)
        if v and not (len(v) > 1 and v[0][1] == v[1][1]): new[u] = v[0][0]
    rows = [ln.rstrip("\n").split("\t") for ln in open(f"{W}/seg_pile.tsv")]
    with open(f"{W}/seg_pile.tsv", "w") as o:
        for u, pc, l in rows: o.write(f"{u}\t{pc}\t{new.get(u, l)}\n")
        for u in sorted(new):
            if u not in pile: o.write(f"{u}\t{u}\t{new[u]}\n")
    ch = sum(1 for u in new if pile.get(u) != new[u]); pile.update(new)
    print(f"[7] low-depth unitigs {len(low):,}; labelled or relabelled by graph neighbours: {ch:,}")
n = 0
with open(f"{W}/read_pile.tsv", "w") as o:
    for ln in open(f"{W}/read_seg.tsv"):
        r, u = ln.rstrip("\n").split("\t")
        if u in pile: o.write(f"{r}\t{pile[u]}\n"); n += 1
print(f"[7] named pieces {int(solved.sum()):,}/{len(solved):,}; unitigs kept {kept:,}, dropped {dropped:,}; reads assigned {n:,}")
