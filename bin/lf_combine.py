#!/usr/bin/env python3
"""Sum locus-matched couplings computed at several backbone bin sizes (each normalised to the
same total weight) so the locus definition is not tied to one resolution.  Reads NO truth."""
import sys,numpy as np
import os; D=os.path.join(os.environ['LF_WORK'], '')
out=sys.argv[1]; names=sys.argv[2:]
W=None;R=None
for n in names:
    w=np.load(D+n+'_W.npy'); r=np.load(D+n+'_R.npy')
    s=np.abs(w).sum(); w=w/s; r=r/s
    W=w if W is None else W+w; R=r if R is None else R+r
np.save(D+out+'_W.npy',W.astype(np.float32)); np.save(D+out+'_R.npy',R.astype(np.float32))
print('combined',names,'->',out,'sum|W| %.4g sumR %.4g'%(np.abs(W).sum(),R.sum()))
