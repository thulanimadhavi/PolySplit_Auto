#!/usr/bin/env python3
"""K=4 piece naming by SA + block moves, with an optional external field on the incoming labels.

PER-CHROMOSOME BALANCE (--cbal BETA): adds BETA * sum_k (m_k - 1/K)^2 to each component's energy,
m_k = that component's read-mass share in pile k. Each chromosome group is one connected component,
so this is a per-chromosome constraint, unlike dev/newrules/lf_anneal4_bal.py which summed one
genome-wide bincount and was therefore blind to per-chromosome imbalance that cancels genome-wide.
--cbal 0 reproduces lf_anneal4.py exactly.

ENERGY, per chromosome, over a full labelling l of its pieces:
    E(l) = -1/2 * sum_{i!=j} M_ij [l_i==l_j],      M = W - lam*R
  W  locus-matched excess contact: for every backbone locus b the pieces sitting at b are the
     collapsed homolog copies of that locus, all at the same genomic separation from any other
     piece i, so cis distance-decay cancels exactly inside the comparison;
     W_ij += c(i,j) - mean_{j' at b} c(i,j').  Sums to zero per comparison.
  R  same-locus repulsion: two pieces occupying the same backbone interval cannot be the same
     homolog.  Scaled per locus by the contact evidence that locus generates, so lam is
     dimensionless.
SEARCH: many random restarts of Metropolis annealing on single-node moves, then alternating
  (a) block-permutation moves - take a contiguous run of pieces along the backbone and apply
      one of the 24 relabelings of {1..4} to the whole block at once; this is the only move that
      can repair a phase SWITCH, which single-node moves cannot escape, and
  (b) greedy single-node ICM,
until neither improves.  Best energy over restarts wins.
Components of the coupling graph are solved separately; their arbitrary label names are then
matched (Hungarian on read mass) to the incoming pipeline labels so that the components of one
chromosome end up in one frame.  Renaming never changes a partition.
Reads seg_pile.tsv / read_seg.tsv / rutg_on_backbone.tsv / hic_utg_pairs.tsv.  NO truth.
"""
import sys,pickle,argparse,time,itertools,numpy as np,scipy.sparse as sp
from scipy.optimize import linear_sum_assignment
from collections import defaultdict,Counter
import os; D=os.path.join(os.environ['LF_WORK'], '')
ap=argparse.ArgumentParser()
ap.add_argument('--M',default='M200'); ap.add_argument('--lam',type=float,default=1.0)
ap.add_argument('--mu',type=float,default=0.0,help='external field: cost mu*(total |coupling| of the piece) for disagreeing with the incoming allele-based label. mu=0 is pure Hi-C, mu=inf is the incoming labelling')
ap.add_argument('--nu',type=float,default=0.0,help='weight for the methylation coupling P (meth_couple.py). 0 = off')
ap.add_argument('--K',type=int,default=4); ap.add_argument('--restarts',type=int,default=8)
ap.add_argument('--sweeps',type=int,default=60); ap.add_argument('--seed',type=int,default=1)
ap.add_argument('--init',default='random',choices=['random','incoming','both'])
ap.add_argument('--frame',default='align',choices=['align','none'])
ap.add_argument('--groups',default='all')
ap.add_argument('--cbal',type=float,default=0.0,help='per-chromosome pile-balance penalty beta: adds beta*sum_k (m_k-1/K)^2 per component, m_k = component read-mass share of pile k. 0 = off (the v6 objective)')
ap.add_argument('--out',required=True); ap.add_argument('--dump-restarts',action='store_true')
a=ap.parse_args(); rng=np.random.default_rng(a.seed); K=a.K
I=pickle.load(open(D+'idx.pkl','rb')); pieces=I['pieces']; pidx=I['pidx']; N=len(pieces)
P=pickle.load(open(D+'prep1.pkl','rb')); utg_piece=P['utg_piece']; utg_pile=P['utg_pile']; nru=P['nreads_utg']
CG=pickle.load(open(D+'chromgrp.pkl','rb')); grp=CG['grp']
pr=np.array([I['piece_reads'][p] for p in pieces],dtype=np.float64)
inc=np.zeros(N,dtype=np.int32); cnt=defaultdict(Counter)
for u,pc in utg_piece.items(): cnt[pidx[pc]][utg_pile[u]]+=nru.get(u,0)+1
for i,c in cnt.items(): inc[i]=c.most_common(1)[0][0]-1
# piece -> chromosome group, dominant backbone contig, position
gw=defaultdict(Counter); cw=defaultdict(Counter); posw=defaultdict(lambda: defaultdict(float))
for u,rs in P['bb_rows'].items():
    i=pidx[utg_piece[u]]
    for (b,s,e,m) in rs:
        g=grp.get(b)
        if g is None: continue
        gw[i][g]+=m; cw[i][b]+=m; posw[i][b]+=m*0.5*(s+e)
pg=np.full(N,-1,np.int32); pc_=np.full(N,-1,np.int32); ppos=np.zeros(N)
ctgid={}
for i,c in gw.items():
    pg[i]=c.most_common(1)[0][0]
    b=cw[i].most_common(1)[0][0]
    pc_[i]=ctgid.setdefault(b,len(ctgid)); ppos[i]=posw[i][b]/max(1e-9,cw[i][b])
W=np.load(D+a.M+'_W.npy')
if a.lam!=0:
    R=np.load(D+a.M+'_R.npy'); M=W-a.lam*R
else: M=W.copy()
if a.nu!=0:                                  # methylation coupling, if meth_couple.py built one
    import os.path
    pf=D+a.M+'_P.npy'
    if os.path.exists(pf):
        Pm=np.load(pf); M=M+a.nu*Pm
        print('methylation coupling added: nu=%.6f, %d nonzero pairs'%(a.nu,int((Pm!=0).sum()//2)),flush=True)
    else:
        print('--nu given but %s not found; running without methylation'%pf,flush=True)
np.fill_diagonal(M,0.)
PERMS=[np.array(p,dtype=np.int32) for p in itertools.permutations(range(K))]
CBAL=float(a.cbal); TGT=1.0/K
def bal(m):
    return CBAL*float(((m-TGT)**2).sum())
def dbal1(m,w,fr,to):
    if fr==to: return 0.0
    return CBAL*((m[fr]-w-TGT)**2-(m[fr]-TGT)**2+(m[to]+w-TGT)**2-(m[to]-TGT)**2)
def dbalv(m,w,fr):
    d=CBAL*(((m[fr]-w-TGT)**2-(m[fr]-TGT)**2)+((m+w-TGT)**2-(m-TGT)**2))
    d[fr]=0.0
    return d
def massof(l,wn):
    return np.bincount(l,weights=wn,minlength=K).astype(np.float64)
def Gof(Ms,l):
    n=len(l); Z=np.zeros((n,K),np.float32); Z[np.arange(n),l]=1; return Ms@Z
def Eof(G,l,Pn,m=None): 
    ar=np.arange(len(l)); e=-0.5*float(G[ar,l].sum())-float(Pn[ar,l].sum())
    return e+(bal(m) if (CBAL and m is not None) else 0.0)
def icm(Ms,l,G,rng,Pn,wn=None,m=None,iters=200):
    n=len(l)
    for s in range(iters):
        moved=0
        for i in rng.permutation(n):
            sc=G[i]+Pn[i]
            if CBAL and m is not None: sc=sc-dbalv(m,wn[i],l[i])
            k=int(np.argmax(sc))
            if k!=l[i]:
                col=Ms[:,i]; G[:,l[i]]-=col; G[:,k]+=col
                if CBAL and m is not None: m[l[i]]-=wn[i]; m[k]+=wn[i]
                l[i]=k; moved+=1
        if moved==0: break
    return l,G
def blockpass(Ms,l,G,wins,Pn,wn=None,mv=None):
    """block-permutation moves; wins = list of index arrays into the component"""
    n=len(l); nacc=0
    ar=np.arange(K)
    for A in wins:
        lA=l[A]
        if lA.min()==lA.max(): continue
        ZA=np.zeros((len(A),K),np.float32); ZA[np.arange(len(A)),lA]=1
        Gout=G[A]-Ms[np.ix_(A,A)]@ZA+Pn[A]            # coupling to OUTSIDE + external field
        X=np.zeros((K,K))
        for k in range(K):
            msk=lA==k
            if msk.any(): X[k]=Gout[msk].sum(0)
        usebal=bool(CBAL and mv is not None)
        if usebal:
            bm=np.bincount(lA,weights=wn[A],minlength=K).astype(np.float64)
            base=bal(mv)
        cur=X[ar,ar].sum()-(base if usebal else 0.0)
        bestv=cur; bp=None; bestm=None
        for p in PERMS:
            v=X[ar,p].sum()
            if usebal:
                nm=mv-bm
                np.add.at(nm,p,bm)
                v=v-bal(nm)
            if v>bestv+1e-6:
                bestv=v; bp=p
                if usebal: bestm=nm
        if bp is None: continue
        if usebal and bestm is not None: mv[:]=bestm
        newl=bp[lA]
        ZN=np.zeros((len(A),K),np.float32); ZN[np.arange(len(A)),newl]=1
        G+=Ms[:,A]@(ZN-ZA)
        l[A]=newl; nacc+=1
    return l,G,nacc
def make_windows(nodes_pc,nodes_pos,rng,nmax=200000):
    """contiguous runs along the backbone, all scales, within one contig"""
    n=len(nodes_pc); order=np.lexsort((nodes_pos,nodes_pc)); wins=[]
    bnd=[0]+[i for i in range(1,n) if nodes_pc[order[i]]!=nodes_pc[order[i-1]]]+[n]
    for bi in range(len(bnd)-1):
        s0,e0=bnd[bi],bnd[bi+1]; L=e0-s0
        if L<2: continue
        sc=2
        while sc<=L:
            step=max(1,sc//2)
            for s in range(s0,e0-1,step):
                e=min(e0,s+sc)
                if e-s>=2: wins.append(order[s:e])
            sc*=2
        if L>=2: wins.append(order[s0:e0])
    rng.shuffle(wins)
    return wins[:nmax]
def optimise(Ms,nodes,rng,restarts,sweeps,Pn,init_l=None,wn=None):
    n=Ms.shape[0]
    wins=make_windows(pc_[nodes],ppos[nodes],rng)
    best=None;bE=np.inf;traj=[];sols=[]
    starts=[]
    for r in range(restarts): starts.append(('rand',None))
    if init_l is not None: starts.append(('inc',init_l))
    for kind,l0 in starts:
        if kind=='rand':
            l=rng.integers(0,K,n).astype(np.int32); G=Gof(Ms,l)
            mv=massof(l,wn) if (CBAL and wn is not None) else None
            srt=np.sort(G,axis=1); T0=max(1e-9,float(np.mean(srt[:,-1]-srt[:,0]))*0.5); T1=T0*1e-3
            for s in range(sweeps):
                T=T0*(T1/T0)**(s/max(1,sweeps-1))
                for i in rng.permutation(n):
                    cur=l[i]; k=int(rng.integers(0,K))
                    if k==cur: continue
                    d=-(G[i,k]+Pn[i,k]-G[i,cur]-Pn[i,cur])
                    if mv is not None: d=d+dbal1(mv,wn[i],cur,k)
                    if d<=0 or rng.random()<np.exp(-min(50.,d/T)):
                        col=Ms[:,i]; G[:,cur]-=col; G[:,k]+=col; l[i]=k
                        if mv is not None: mv[cur]-=wn[i]; mv[k]+=wn[i]
        else:
            l=l0.copy(); G=Gof(Ms,l)
            mv=massof(l,wn) if (CBAL and wn is not None) else None
        prevE=np.inf
        for it in range(30):
            l,G=icm(Ms,l,G,rng,Pn,wn,mv)
            l,G,nacc=blockpass(Ms,l,G,wins,Pn,wn,mv)
            l,G=icm(Ms,l,G,rng,Pn,wn,mv)
            E=Eof(G,l,Pn,mv)
            if E>prevE-1e-9*abs(prevE)-1e-9: break
            prevE=E
        E=Eof(G,l,Pn,mv); traj.append((kind,E)); sols.append(l.copy())
        if E<bE: bE=E;best=l.copy()
    return best,bE,traj,sols
labels=inc.copy(); solved=np.zeros(N,bool); t0=time.time(); info={}; allsols=defaultdict(list)
gsel=None if a.groups=='all' else set(int(x) for x in a.groups.split(','))
for g in sorted(set(pg[pg>=0].tolist())):
    if gsel is not None and g not in gsel: continue
    ng=np.where(pg==g)[0]
    if len(ng)<2: continue
    Mg=M[np.ix_(ng,ng)]
    nc,cl=sp.csgraph.connected_components(sp.csr_matrix((np.abs(Mg)>1e-9).astype(np.int8)),directed=False)
    for c in range(nc):
        sel=np.where(cl==c)[0]
        if len(sel)<2: continue
        nodes=ng[sel]; Ms=np.ascontiguousarray(Mg[np.ix_(sel,sel)])
        il=inc[nodes].copy() if a.init in ('incoming','both') else None
        rs_=0 if a.init=='incoming' else (a.restarts if len(sel)>4 else 3)
        Pn=np.zeros((len(sel),K),np.float32)
        if a.mu!=0:
            Si=np.abs(Ms).sum(1)
            Pn[np.arange(len(sel)),inc[nodes]]=a.mu*Si
        wn=None
        if CBAL:
            wn=pr[nodes].astype(np.float64); tot=wn.sum()
            wn=wn/tot if tot>0 else np.full(len(nodes),1.0/max(1,len(nodes)))
        l,E,traj,sols=optimise(Ms,nodes,rng,rs_,a.sweeps,Pn,il,wn)
        def frame(ll):
            if a.frame!='align': return ll
            Mx=np.zeros((K,K))
            for t,i in enumerate(nodes): Mx[ll[t],inc[i]]+=pr[i]
            ri,ci=linear_sum_assignment(-Mx); pm=np.zeros(K,np.int32)
            for r_,c_ in zip(ri,ci): pm[r_]=c_
            return pm[ll]
        if a.dump_restarts:
            for t,ll in enumerate(sols): allsols[t].append((nodes,frame(ll),traj[t][1]))
        labels[nodes]=frame(l); solved[nodes]=True
        if len(nodes)>=150:
            info[(g,c)]=(len(nodes),E,traj)
            print('grp %2d comp %d n=%4d  E=%.5g  restarts %s  %.0fs'%(g,c,len(nodes),E,' '.join('%s:%.4g'%t for t in traj),time.time()-t0),flush=True)
print('total %.0fs'%(time.time()-t0))
def write(lb,path):
    with open(path,'w') as o:
        for u,pc in utg_piece.items(): o.write('%s\t%s\t%d\n'%(u,pc,lb[pidx[pc]]+1))
write(labels,D+a.out+'.tsv'); print('wrote',D+a.out+'.tsv')
pickle.dump(dict(solved=solved,labels=labels,pg=pg,inc=inc,info=info),open(D+a.out+'.pkl','wb'))
if a.dump_restarts:
    for t,lst in allsols.items():
        lb=inc.copy(); E=0.
        for nodes,ll,e in lst: lb[nodes]=ll; E+=e
        write(lb,D+a.out+'.r%d.tsv'%t); print('RESTART %d totalE %.8g -> %s.r%d.tsv'%(t,E,a.out,t))
ch=(labels!=inc); print('pieces relabelled vs incoming: %d/%d (read mass %.3f)'%(ch.sum(),N,pr[ch].sum()/pr.sum()))
