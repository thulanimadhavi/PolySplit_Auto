#!/usr/bin/env python3
"""Piece index and piece x piece Hi-C contact matrix (C.npz, idx.pkl). Same construction as the research
prep2.py, without its backbone-bin occupancy table, which the data-defined loci no longer use. Reads NO truth.
usage (LF_WORK set): lf_contacts.py"""
import os, pickle, numpy as np, scipy.sparse as sp
D = os.path.join(os.environ['LF_WORK'], '')
P = pickle.load(open(D + 'prep1.pkl', 'rb')); utg_piece = P['utg_piece']; piece_reads = P['piece_reads']
pieces = sorted(piece_reads); pidx = {p: i for i, p in enumerate(pieces)}; N = len(pieces)
rows, cols, vals = [], [], []
for ln in open(D + 'hic_utg_pairs.tsv'):
    p = ln.rstrip('\n').split('\t')
    a = utg_piece.get(p[0]); b = utg_piece.get(p[1])
    if a is None or b is None or a == b: continue
    rows.append(pidx[a]); cols.append(pidx[b]); vals.append(float(p[2]))
C = sp.coo_matrix((np.array(vals, dtype=np.float32), (np.array(rows, dtype=np.int32), np.array(cols, dtype=np.int32))), shape=(N, N)).tocsr()
C = C + C.T; C.sum_duplicates()
sp.save_npz(D + 'C.npz', C.tocsr())
pickle.dump(dict(pieces=pieces, pidx=pidx, piece_reads=piece_reads), open(D + 'idx.pkl', 'wb'), protocol=4)
print(f"pieces {N:,}; inter-piece unitig pairs {len(vals):,}; total contacts {C.sum()/2:,.0f}")
