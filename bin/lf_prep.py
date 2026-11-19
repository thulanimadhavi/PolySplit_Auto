#!/usr/bin/env python3
"""Prep: build piece-level tables from seg_pile / read_seg / rutg_on_backbone / hic_utg_pairs.
Reads NO truth."""
import sys, pickle, numpy as np
from collections import defaultdict, Counter
import os; D=os.path.join(os.environ['LF_WORK'], '')

# 1. unitig -> piece, current pile
utg_piece={}; utg_pile={}
for ln in open(D+'seg_pile.tsv'):
    p=ln.rstrip('\n').split('\t')
    utg_piece[p[0]]=p[1]; utg_pile[p[0]]=int(p[2])
print('unitigs in seg_pile', len(utg_piece), 'distinct pieces', len(set(utg_piece.values())))

# 2. reads per unitig
rc=Counter()
for ln in open(D+'read_seg.tsv'):
    p=ln.rstrip('\n').split('\t')
    if len(p)>=2: rc[p[1]]+=1
nreads_utg=dict(rc)
piece_reads=Counter()
for u,pc in utg_piece.items(): piece_reads[pc]+=nreads_utg.get(u,0)
print('pieces with >=1 read', sum(1 for v in piece_reads.values() if v>0))
print('pieces with >=100 reads', sum(1 for v in piece_reads.values() if v>=100))
print('total reads on labelled unitigs', sum(piece_reads.values()))

# 3. backbone placements per unitig
bb_rows=defaultdict(list)   # utg -> [(bb,s,e,matches)]
for ln in open(D+'rutg_on_backbone.tsv'):
    p=ln.rstrip('\n').split('\t')
    if p[0] in utg_piece:
        bb_rows[p[0]].append((p[1],int(p[2]),int(p[3]),int(p[4])))
print('labelled unitigs with a backbone placement', len(bb_rows))
tot=0; best=0
for u,rs in bb_rows.items():
    m=[r[3] for r in rs]; tot+=sum(m); best+=max(m)
print('fraction of matched bases in the single best placement: %.3f'%(best/tot))

pickle.dump(dict(utg_piece=utg_piece,utg_pile=utg_pile,nreads_utg=nreads_utg,
                 piece_reads=dict(piece_reads),bb_rows=dict(bb_rows)),
            open(D+'prep1.pkl','wb'),protocol=4)
print('wrote prep1.pkl')
