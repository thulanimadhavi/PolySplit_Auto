#!/usr/bin/env python3
"""Build the locus-matched coupling matrix M.

For every backbone bin b, S_b = pieces occupying b (all homolog copies collapse onto the
same backbone locus).  For any other piece i with enough total contact to S_b, the contacts
c(i,j), j in S_b, are all at the SAME genomic separation, so cis distance-decay is a common
factor and cancels.  The locus-matched excess

        e(i,j|b) = c(i,j) - (1/|S_b|) * sum_{j' in S_b} c(i,j')

is positive for the sibling i actually belongs with and negative for the others, and sums to
zero over the bin, so there is no global bias.  M_ij = sum_b [ e(i,j|b) + e(j,i|b) ].
Optionally add a same-locus repulsion: two pieces occupying the same bin cannot be the same
homolog.
Reads NO truth.
"""
import sys, pickle, numpy as np, scipy.sparse as sp, argparse
import os; D=os.path.join(os.environ['LF_WORK'], '')
ap=argparse.ArgumentParser()
ap.add_argument('--bin',type=int,default=200000)
ap.add_argument('--occmin',type=float,default=20000.)   # matched bases needed to "occupy" a bin
ap.add_argument('--mintot',type=float,default=6.)       # min total contact i->S_b for a comparison
ap.add_argument('--maxs',type=int,default=40)           # skip absurdly crowded bins
ap.add_argument('--vis',default='none',choices=['none','total','occ'],help='divide contacts by a per-sibling visibility (total Hi-C depth of the sibling piece, or its matched bases at this locus) before taking shares, so a bigger/deeper piece does not win the locus comparison just by being bigger')
ap.add_argument('--alpha',type=float,default=1.0,help='weight of a locus comparison = (total contact i->S_b)**alpha; 1=raw counts (near-cis dominates), 0.5=sqrt evidence, 0=every locus comparison counts the same')
ap.add_argument('--out',default='M')
a=ap.parse_args()
I=pickle.load(open(D+'idx.pkl','rb')); pieces=I['pieces']; N=len(pieces)
C=sp.load_npz(D+'C.npz').tocsr()
O=sp.load_npz(D+'O_%d.npz'%a.bin).tocsc()
NB=O.shape[1]
vis_tot=np.asarray(C.sum(1)).ravel()+1e-9
W=np.zeros((N,N),dtype=np.float32)
R=np.zeros((N,N),dtype=np.float32)   # same-locus repulsion (shared occupancy, matched bases)
nbin=0; ncmp=0; szs=[]
agree=0; tot=0
pile=None
for b in range(NB):
    s,e=O.indptr[b],O.indptr[b+1]
    if e-s<2: continue
    idx=O.indices[s:e]; val=O.data[s:e]
    keep=val>=a.occmin
    S=idx[keep]
    if len(S)<2 or len(S)>a.maxs: continue
    v=val[keep]
    nbin+=1; szs.append(len(S))
    A=C[S,:].toarray()                      # |S| x N
    rs=A.sum(0)
    cand=np.where(rs>=a.mintot)[0]
    cand=np.setdiff1d(cand,S,assume_unique=False)
    if len(cand)==0: continue
    sub=A[:,cand]                           # |S| x ncand
    if a.vis=='none':
        exc=sub-rs[cand]/len(S)
    else:
        w=(vis_tot[S] if a.vis=='total' else v).astype(np.float64)
        w=w/w.mean()
        nsub=sub/w[:,None]                  # visibility-corrected contact
        ns=nsub.sum(0)+1e-12
        exc=(nsub/ns-1.0/len(S))*rs[cand]   # zero-sum shares, weighted by raw evidence
    if a.alpha!=1.0: exc=exc*np.power(rs[cand],a.alpha-1.0)[None,:]
    W[np.ix_(cand,S)]+=exc.T
    W[np.ix_(S,cand)]+=exc
    ncmp+=len(cand)
    # same-locus repulsion, scaled by the contact evidence flowing through this locus so it
    # is commensurate with the reward that the same locus generates
    Tb=float(rs[cand].sum())/len(S)
    f=np.minimum(np.minimum.outer(v,v)/a.bin,1.0); np.fill_diagonal(f,0)
    R[np.ix_(S,S)]+=Tb*f
    if b%1000==0: print('bin',b,'/',NB,flush=True)
szs=np.array(szs)
print('bins used',nbin,'median |S|',np.median(szs),'mean',szs.mean(),'comparisons',ncmp)
print('W nnz frac', (W!=0).mean(), 'W abs sum', np.abs(W).sum())
np.save(D+a.out+'_W.npy',W); np.save(D+a.out+'_R.npy',R)
print('saved',a.out)
