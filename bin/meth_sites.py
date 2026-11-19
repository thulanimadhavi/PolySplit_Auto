#!/usr/bin/env python3
# Per-EXACT-POSITION 5mC on each unitig. Saved once so later analyses never
# need to re-align. Same MM/ML orientation handling as before.
# Output: unitig <TAB> unitig_pos <TAB> meth <TAB> total
import sys, re
COMP=str.maketrans("ACGTNacgtn","TGCANtgcan")
cig_re=re.compile(r'(\d+)([MIDNSHP=X])')
names=[]; nidx={}
acc={}                      # packed key -> packed counts
n=0
for ln in sys.stdin:
    if ln[0]=='@': continue
    f=ln.rstrip("\n").split("\t")
    if len(f)<11: continue
    flag=int(f[1]); utg=f[2]
    if utg=='*' or (flag & 0x904): continue
    pos=int(f[3])-1; cig=f[5]; seq=f[9]
    if seq=='*' or not cig: continue
    mm=ml=None
    for t in f[11:]:
        if t.startswith("MM:Z:"): mm=t[5:]
        elif t.startswith("ML:B:C,"): ml=t[7:]
    if mm is None or ml is None: continue
    ui=nidx.get(utg)
    if ui is None:
        ui=len(names); nidx[utg]=ui; names.append(utg)
    rev=bool(flag & 16)
    orig = seq.translate(COMP)[::-1] if rev else seq
    L=len(seq)
    blocks=[b for b in mm.split(";") if b]
    probs=[int(x) for x in ml.split(",") if x!='']
    off=0; calls=None
    for b in blocks:
        parts=b.split(","); k=len(parts)-1
        if parts[0].startswith("C+m"):
            deltas=[int(x) for x in parts[1:]]
            seg=probs[off:off+k]
            idx=[]; ptr=0; seen=0
            for p,ch in enumerate(orig):
                if ch not in 'Cc': continue
                if ptr>=len(deltas): break
                if seen==deltas[ptr]: idx.append(p); ptr+=1; seen=0
                else: seen+=1
            calls=list(zip(idx,seg[:len(idx)]))
            break
        off+=k
    if not calls: continue
    r2ref={}; rp=0; tp=pos
    for m_,op in cig_re.findall(cig):
        m_=int(m_)
        if op in 'M=X':
            for i in range(m_): r2ref[rp+i]=tp+i
            rp+=m_; tp+=m_
        elif op in 'IS': rp+=m_
        elif op in 'DN': tp+=m_
    for p_orig,pr in calls:
        p_bam=(L-1-p_orig) if rev else p_orig
        ref=r2ref.get(p_bam)
        if ref is None: continue
        # No probability cutoff. A hard call at some ML value would be a tuned threshold;
        # instead accumulate the EXPECTED number of methylated calls, sum(p), which is the
        # sufficient statistic and throws away nothing. Stored in millionths so the packed
        # counter stays integral.
        key=(ui<<32)|ref
        v=acc.get(key,0)
        acc[key]=v + (1<<40) + int(round(1e6*pr/255.0))
    n+=1
    if n%100000==0: sys.stderr.write("  %d reads, %d cells\n"%(n,len(acc))); sys.stderr.flush()
sys.stderr.write("reads %d ; cells %d\n"%(n,len(acc)))
out=sys.stdout.write
out("unitig\tpos\texpected_meth\tcalls\n")
for key,v in acc.items():
    ui=key>>32; ref=key & 0xFFFFFFFF
    tot=v>>40; met=(v & ((1<<40)-1))/1e6
    out(f"{names[ui]}\t{ref}\t{met:.4f}\t{tot}\n")
