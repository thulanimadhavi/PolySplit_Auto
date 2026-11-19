#!/usr/bin/env python3
"""Keep the pieces Hi-C could name (a piece with no coupling to any other piece has no evidence and is
dropped rather than guessed), write seg_pile.tsv (unitig, piece, pile) and read_pile.tsv (read, pile).
usage: lf_finalize.py WORKDIR"""
import sys, pickle
W = sys.argv[1].rstrip('/')
d = pickle.load(open(f"{W}/arm_none.pkl", "rb")); I = pickle.load(open(f"{W}/idx.pkl", "rb"))
solved, pidx = d["solved"], I["pidx"]; pile = {}; kept = dropped = 0
with open(f"{W}/seg_pile.tsv", "w") as o:
    for ln in open(f"{W}/arm_none.tsv"):
        u, pc, l = ln.rstrip("\n").split("\t")
        if solved[pidx[pc]]: o.write(ln); pile[u] = l; kept += 1
        else: dropped += 1
n = 0
with open(f"{W}/read_pile.tsv", "w") as o:
    for ln in open(f"{W}/read_seg.tsv"):
        r, u = ln.rstrip("\n").split("\t")
        if u in pile: o.write(f"{r}\t{pile[u]}\n"); n += 1
print(f"[7] named pieces {int(solved.sum()):,}/{len(solved):,}; unitigs kept {kept:,}, dropped {dropped:,}; reads assigned {n:,}")
