#!/usr/bin/env python3
"""Pick one seed labelling by globally summed energy, instead of co-association consensus.

Scores every arm_*.pkl by  E = -1/2 sum_{same chromosome group, same pile} (W - lam*R)[i,j]
summed over ALL groups, and prints them lowest first. The per-group energies the annealer logs
agree across seeds to ~1e-5 and cannot rank them; the sum over all groups, including the small
groups the log omits (n<150), can.

Measured against the shipped consensus (ALL-READ, 5 datasets, 2026-11-04):
  sainfoin 93.8->95.6  hypericum 62.5->65.1  xjd 78.4->78.3  banana 89.4->92.2  potato 69.0->71.3
  mean +1.88, which is 67% of the oracle headroom. Correlations with accuracy are weak
  (-0.46 to +0.07) so this is a rank-1 heuristic, not a calibrated score.
usage (LF_WORK set): select_seed.py --lam LAM [--write NAME] [runs...]
"""
import os,sys,pickle,argparse,numpy as np
D=os.path.join(os.environ['LF_WORK'],'')
ap=argparse.ArgumentParser()
ap.add_argument('--lam',type=float,required=True)
ap.add_argument('--M',default='Mloc')
ap.add_argument('--nu',type=float,default=0.0,help='weight for the methylation coupling P; must match the annealer')
ap.add_argument('--K',type=int,default=0,help='ploidy; 0 = infer from the labels')
ap.add_argument('--write',default='',help='copy the winning arm_*.tsv to this name (e.g. arm_selected)')
ap.add_argument('runs',nargs='*')
a=ap.parse_args()
runs=a.runs or [f'arm_seed{i}' for i in range(2,12)]+['arm_none']
W=np.load(D+a.M+'_W.npy'); R=np.load(D+a.M+'_R.npy')
np.fill_diagonal(W,0.); np.fill_diagonal(R,0.)
# score on the SAME objective the annealer minimised, or the ranking is of a function
# nothing optimised. nu must be the value passed to lf_anneal4.py --nu.
if a.nu!=0:
    P=np.load(D+a.M+'_P.npy'); np.fill_diagonal(P,0.)
else: P=None
I=pickle.load(open(D+'idx.pkl','rb'))
pr=np.array([I['piece_reads'][x] for x in I['pieces']],dtype=np.float64)
out=[]
for r in runs:
    p=D+r+'.pkl'
    if not os.path.exists(p): continue
    d=pickle.load(open(p,'rb')); lab=d['labels']; pg=d['pg']; ok=d['solved']
    K=a.K if a.K else int(lab.max())+1
    sw=sr=sp=0.0; nbad=0
    for g in np.unique(pg[pg>=0]):
        idx=np.where((pg==g)&ok)[0]
        if len(idx)<2: continue
        m=np.zeros(K)
        for i in idx:
            if lab[i]<K: m[lab[i]]+=pr[i]
        # a chromosome group that uses fewer than K labels has left a homolog with nowhere to go,
        # so that labelling is wrong by construction. Needs no truth. Groups holding under 0.2% of
        # the read mass are ignored as fragments.
        if m.sum()>=0.002*pr.sum() and int((m>0).sum())<K: nbad+=1
        for k in range(K):
            ii=idx[lab[idx]==k]
            if len(ii)>1:
                sub=np.ix_(ii,ii); sw+=-0.5*float(W[sub].sum()); sr+=0.5*float(R[sub].sum())
                if P is not None: sp+=-0.5*float(P[sub].sum())
    out.append((nbad,sw+a.lam*sr+a.nu*sp,sw,r,sp))
out.sort()                      # collapsed candidates sort last, then by energy
for nbad,e,sw,r,sp in out:
    print(f"{r:14} E={e:.6f}  W-only={sw:.6f}" + (f"  P-term={a.nu*sp:+.6f}" if a.nu else "") + f"  collapsed-groups={nbad}" + ("  <-- REJECTED" if nbad else ""))
if not out: sys.exit("no arm_*.pkl found")
clean=[t for t in out if t[0]==0]
if not clean:
    print("\nWARNING: every candidate collapses a label; falling back to lowest energy")
win=(clean or out)[0][3]; print(f"\nselected: {win}")
if a.write:
    import shutil
    for ext in ('.tsv','.pkl'):
        s=D+win+ext
        if os.path.exists(s):
            shutil.copyfile(s,D+a.write+ext); print(f"wrote {D+a.write}{ext} (from {win})")
        else: print(f"WARNING {s} missing; nothing written")
