#!/usr/bin/env python3
"""Prep2: piece index, piece-piece Hi-C contact matrix, piece-bin backbone occupancy.
Reads NO truth."""
import sys, pickle, numpy as np, scipy.sparse as sp
from collections import defaultdict, Counter
import os; D=os.path.join(os.environ['LF_WORK'], '')
BIN=int(sys.argv[1]) if len(sys.argv)>1 else 200000
P=pickle.load(open(D+'prep1.pkl','rb'))
utg_piece=P['utg_piece']; bb_rows=P['bb_rows']; piece_reads=P['piece_reads']; utg_pile=P['utg_pile']

pieces=sorted(piece_reads); pidx={p:i for i,p in enumerate(pieces)}; N=len(pieces)
print('pieces',N)
ureads=P['nreads_utg']

# ---- piece-piece contacts ----
rows=[];cols=[];vals=[]
nl=0
for ln in open(D+'hic_utg_pairs.tsv'):
    p=ln.rstrip('\n').split('\t')
    a=utg_piece.get(p[0]); b=utg_piece.get(p[1])
    if a is None or b is None or a==b: continue
    i=pidx[a]; j=pidx[b]
    rows.append(i);cols.append(j);vals.append(float(p[2])); nl+=1
print('inter-piece unitig pairs used',nl)
C=sp.coo_matrix((np.array(vals,dtype=np.float32),(np.array(rows,dtype=np.int32),np.array(cols,dtype=np.int32))),shape=(N,N)).tocsr()
C=C+C.T
C.sum_duplicates()
print('piece-pair nnz',C.nnz,'total contacts',C.sum()/2)

# ---- piece-bin occupancy ----
bbs=sorted({r[0] for rs in bb_rows.values() for r in rs})
bblen={}
for rs in bb_rows.values():
    for (b,s,e,m) in rs: bblen[b]=max(bblen.get(b,0),e)
off={}; tot=0
for b in bbs:
    off[b]=tot; tot+= bblen[b]//BIN + 1
NB=tot
print('backbone contigs',len(bbs),'bins',NB,'binsize',BIN)
occ=defaultdict(float)   # (piece,bin) -> matched bases
nrow=0
for u,rs in bb_rows.items():
    pi=pidx[utg_piece[u]]
    for (b,s,e,m) in rs:
        nrow+=1
        L=max(1,e-s)
        b0=s//BIN; b1=(e-1)//BIN
        base=off[b]
        for k in range(b0,b1+1):
            lo=max(s,k*BIN); hi=min(e,(k+1)*BIN)
            if hi>lo: occ[(pi,base+k)]+= m*(hi-lo)/L
print('placement rows',nrow,'piece-bin cells',len(occ))
ks=np.array(list(occ.keys()),dtype=np.int32); vs=np.array(list(occ.values()),dtype=np.float32)
O=sp.coo_matrix((vs,(ks[:,0],ks[:,1])),shape=(N,NB)).tocsc()
q=np.percentile(vs,[50,75,90,95,99]); print('occupancy percentiles',q)
sp.save_npz(D+'C.npz',C.tocsr()); sp.save_npz(D+'O_%d.npz'%BIN,O)
pickle.dump(dict(pieces=pieces,pidx=pidx,piece_reads=piece_reads,BIN=BIN,NB=NB),open(D+'idx.pkl','wb'),protocol=4)
print('saved')
