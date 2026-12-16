#!/usr/bin/env python3
"""Unsupervised chromosome grouping of the collapsed backbone from Hi-C alone.
Each backbone contig is a node; edge = Hi-C contacts between unitigs whose best placement is
on those contigs, normalised by each contig's total contact.  Louvain communities = chromosome
groups.  Reads NO truth.

LF_NCHROM (optional): the number of chromosomes. Louvain at resolution 1 silently fails when the Hi-C is
weakly chromosome-specific - on AlBVR2 it put 97% of the backbone in ONE group, and naming inside one group
costs 8 points on clean data and 11-13 with noisy Hi-C (dev/onegroup_test). With LF_NCHROM set, the
resolution is raised until no group exceeds two average chromosomes, then the big groups (>= 1% of the
backbone) are merged back down to n, strongest observed/expected contact first. On AlBVR2 that gives 8 groups
at 98.3% purity and pile sizes within 13% of each other, at no cost in reads assigned; on potato and XJD,
whose Louvain already finds the right number, it changes nothing. Competing scaffolders (HapHiC, ALLHiC) also
take the chromosome number as input.

A warning is printed whenever one group holds more than half the backbone, with or without LF_NCHROM, because
this failure is otherwise silent."""
import pickle, numpy as np, collections, networkx as nx, sys
import os; D=os.path.join(os.environ['LF_WORK'], '')
best={}; blen={}
for ln in open(D+'rutg_on_backbone.tsv'):
    p=ln.rstrip('\n').split('\t'); u=p[0]; b=p[1]; m=int(p[4]); e=int(p[3])
    if b not in blen or e>blen[b]: blen[b]=e
    if u not in best or m>best[u][1]: best[u]=(b,m)
ubb={u:v[0] for u,v in best.items()}
print('unitigs placed',len(ubb),'contigs',len(blen))
cc=collections.Counter()
for ln in open(D+'hic_utg_pairs.tsv'):
    p=ln.rstrip('\n').split('\t')
    a=ubb.get(p[0]); b=ubb.get(p[1])
    if a is None or b is None: continue
    if a>b: a,b=b,a
    cc[(a,b)]+=float(p[2])
print('contig pairs',len(cc))
tot=collections.Counter()
for (a,b),v in cc.items():
    tot[a]+=v; tot[b]+=v
# LF_GRPFILT (percentile, e.g. 95): hold out repeat-like contigs before clustering, then attach them
# afterwards by strongest contact. A collapsed repeat contacts every chromosome, which is what makes
# the contact graph cluster badly; HapHiC filters the same way (its cluster stage writes
# Link_density_threshold_statistics.txt and RE_site_threshold_statistics.txt). Step 5 did no
# filtering at all before this. Default empty = off, no contigs held out.
FILT=os.environ.get('LF_GRPFILT','')
held=set()
if FILT:
    q=float(FILT)
    dens={b:tot.get(b,0.0)/max(blen[b],1) for b in blen}
    vals=np.array([v for v in dens.values() if v>0])
    if len(vals):
        thr=float(np.percentile(vals,q))
        held={b for b,v in dens.items() if v>thr}
        print('LF_GRPFILT=%g: holding out %d of %d contigs (%.1f%% of span) as repeat-like, density > %.4g'
              %(q,len(held),len(blen),100*sum(blen[b] for b in held)/max(sum(blen.values()),1),thr))
# LF_GRPNORM: what to divide the raw contact by. vc (default, unchanged) uses each contig's
# observed total contact; len uses its length; re uses its restriction-site count from
# LF_RECOUNTS (name, length, sites). vc absorbs every bias source but also divides away real
# signal on contigs retained at several haploid copies; len and re do not.
# TESTED 2026-12-10 on hypericum and both lose: integrity 79.5 (vc) -> 76.3 (re) -> 73.3 (len),
# purity flat at 73.6/74.3/73.8, and all three still recover only 6 of 8 chromosomes while re and
# len have TWO chromosomes claimed twice instead of one. They do balance the groups (biggest group
# 2.56x an average chromosome under vc against 1.66x), which is the trap: balance is not purity.
# The reason re cannot help is that GATC density is nearly uniform across the contigs that carry
# the clustering (12.4% CV, 1.33x p5 to p95 over the 45 contigs above 1 Mb), so re is effectively
# len, and len ignores the mappability and retained-copy bias that vc absorbs. Keep vc.
NORM=os.environ.get('LF_GRPNORM','vc')
RE={}
if NORM=='re':
    for ln in open(os.environ['LF_RECOUNTS']):
        f=ln.rstrip('\n').split('\t'); RE[f[0]]=max(float(f[2]),1.0)
    print('LF_GRPNORM=re: %d contigs with site counts'%len(RE))
elif NORM!='vc':
    print('LF_GRPNORM=%s'%NORM)
def denom(a,b):
    if NORM=='vc': return np.sqrt(tot[a]*tot[b])
    if NORM=='len': return np.sqrt(float(blen[a])*float(blen[b]))
    return np.sqrt(RE.get(a,1.0)*RE.get(b,1.0))
G=nx.Graph()
for b,L in blen.items():
    if b not in held: G.add_node(b)
for (a,b),v in cc.items():
    if a==b or a in held or b in held: continue
    d=denom(a,b)
    w=v/d if d>0 else 0.0
    if w>0: G.add_edge(a,b,weight=w)
# LF_PARTIG: sequence-homology edges on the chromosome graph, from a partig run on the same
# unitigs (LF_PARTIG_FAI gives the name order partig's sN indices refer to). Two unitigs whose
# minimizers match over a long stretch are homologous, and homologs sit on one chromosome, so the
# pair is same-chromosome evidence that the Hi-C graph does not carry and that no Hi-C bias touches.
# Measured against truth on all five benchmarks at shared fraction >= 0.3: 96.5% (hypericum), 98.4%
# (potato), 98.6% (sainfoin), 99.6% (banana) and 98.1% (xjd) of pairs are on one chromosome.
# LF_PARTIG_W sets the total added weight as a multiple of the total Hi-C weight already in the
# graph; 1.0 gives sequence and Hi-C equal say, the same balance rule lf_build_w_loci.py uses for
# repulsion. Default empty = off.
PG=os.environ.get('LF_PARTIG','')
if PG:
    SF=float(os.environ.get('LF_PARTIG_SF','0.3'))
    ALPHA=float(os.environ.get('LF_PARTIG_W','1.0'))
    nm=[ln.split('\t')[0] for ln in open(os.environ['LF_PARTIG_FAI'])]
    pg=collections.Counter(); npair=0
    for ln in open(PG):
        if ln[0]!='S': continue
        f=ln.rstrip('\n').split('\t')
        mz=min(int(f[4]),int(f[5]))
        if not mz or min(int(f[6])/mz,1.0)<SF: continue
        a=ubb.get(nm[int(f[1][1:])-1]); b=ubb.get(nm[int(f[2][1:])-1])
        if a is None or b is None or a==b or a in held or b in held: continue
        if a>b: a,b=b,a
        pg[(a,b)]+=1; npair+=1
    # every edge gets the SAME weight, alpha times the median Hi-C edge. Weighting instead by the
    # summed shared minimizers was tried first and is far worse: that sum has a heavy tail, so on
    # hypericum one contig pair carried 21.7% of the added mass and the top ten carried 55%, Louvain
    # contracted them, and accuracy fell 64.52 -> 62.00 while the groups LOOKED better balanced
    # (biggest group 201.9 -> 115.1 Mb against a 78.8 Mb chromosome). Equal weight is also what the
    # truth check supports: it found pair precision near 97% without reference to pair strength.
    wmed=float(np.median([d['weight'] for _,_,d in G.edges(data=True)])) if G.number_of_edges() else 0.0
    nnew=0
    for (a,b) in pg:
        if not (G.has_node(a) and G.has_node(b)): continue
        if G.has_edge(a,b): G[a][b]['weight']+=ALPHA*wmed
        else: G.add_edge(a,b,weight=ALPHA*wmed); nnew+=1
    print('LF_PARTIG: %d pairs at shared fraction >= %g over %d contig edges, %d of them new; '
          'each edge given %g x the median Hi-C edge weight (%.4g)'%(npair,SF,len(pg),nnew,ALPHA,wmed))
NCH=int(os.environ.get('LF_NCHROM','0') or 0)
T=sum(blen.values())
def louvain(res):
    return nx.community.louvain_communities(G,weight='weight',seed=0,resolution=res)
comms=louvain(1.0)
if NCH>0:
    # LF_GRPFR: largest community allowed before the merge, in average chromosomes (default 2).
    # 0.5 splits finer, so the merge starts from purer communities; use it with LF_GRPATTACH=1.
    FR=float(os.environ.get('LF_GRPFR','2') or 2)
    for gam in ((1,1.5,2,3,4,6,8,12,16,24,32,48,64) if FR==2 else (1,1.5,2,3,4,6,8,12,16,24,32,48,64,96,128)):
        comms=louvain(gam)
        if max(sum(blen.get(x,0) for x in s) for s in comms)<=FR*T/NCH: break
    print('LF_NCHROM=%d: resolution %g gives %d communities'%(NCH,gam,len(comms)))
    g={x:i for i,s in enumerate(comms) for x in s}
    size=collections.Counter()
    for b in blen:
        if b in g: size[g[b]]+=blen[b]
    big={k for k,v in size.items() if v>=0.01*T}
    # merge the strongest observed/expected pair of big groups. `size` is kept current below, which
    # it was not before 19 Oct 2026: it was computed once and never updated, so every merge after
    # the first was decided on stale numbers.
    #
    # A size cap at 2T/NCH was tried on top of that and REVERTED, because it did harm. It balanced
    # Hypericum's groups (biggest 39.8% -> 22.9%) without making them purer (73.7% -> 75.5%), and it
    # did so by splitting chromosomes to hit the quota: chr7 went from 80% in one group to 42% over
    # three, chr8 from two groups to three. A haplotype label only means something within one
    # chromosome, so a chromosome split across three groups gets three unrelated four-way labellings
    # that cannot be matched to each other. Consensus accuracy fell 54.70 -> 51.52. Balance is about
    # size; correctness is about whether a chromosome stays whole, and the cap optimised the wrong one.
    # LF_GRPSOFT: soft overshoot penalty on the merge score (default off, 0 = legacy behaviour).
    # A HARD cap at 2T/NCH was tried 19 Oct 2026 and reverted: it blocks legitimate reassembly, so a
    # chromosome that Louvain split at high resolution can never be put back together (chr7 80% in
    # one group -> 42% over three). The objective is chromosome INTEGRITY, not size balance. This
    # instead keeps every merge legal but down-weights those that overshoot one average chromosome,
    # so completing a chromosome outranks fusing two. EXP = T/NCH is the expected chromosome span.
    SOFT=float(os.environ.get('LF_GRPSOFT','0') or 0)
    EXP=T/NCH
    def mscore(k,cg,tg,S):
        base=cg[k]/(tg[k[0]]*tg[k[1]]/S)
        if SOFT<=0: return base
        res=size[k[0]]+size[k[1]]
        return base*(1.0 if res<=EXP else (EXP/res)**SOFT)
    # LF_GRPGEOM=oe_top1: rank merges by enrichment x contact concentration instead of enrichment
    # alone (concentration = largest contig pair's share of the inter-group contact). A real join
    # concentrates contact on one contig pair; a fusion from centromere clustering spreads it.
    # TESTED AND REJECTED as a default 19 Nov 2026. It recovers exactly the merge's whole cost on
    # Hypericum (81.3 -> 89.3% purity, = the pre-merge ceiling: chr2 reunited, chr3 regains a group)
    # and is a no-op on potato/banana/xjd/sainfoin, but it destroys AlBVR2: 92.4 -> 67.2%, 0 -> 4
    # chimeric groups. AlBVR2 needs 14 merges and the enrichment score already costs it nothing
    # (pre-merge purity 92.4% = post-merge), so there the product only lets concentration license
    # merges with below-random enrichment (oe 0.950, 0.994). The merge has ~8 points of headroom on
    # one dataset of six and is already optimal on the rest. Left off; use only to reproduce this.
    GEOM=os.environ.get('LF_GRPGEOM','')
    while len(big)>NCH:
        cg=collections.Counter(); tg=collections.Counter()
        plist=collections.defaultdict(list)
        for (a,b),v in cc.items():
            if a==b or a not in g or b not in g: continue
            ga,gb=g[a],g[b]; tg[ga]+=v; tg[gb]+=v
            if ga!=gb and ga in big and gb in big:
                k=tuple(sorted((ga,gb))); cg[k]+=v; plist[k].append(v)
        if not cg: break
        S=sum(tg.values())
        def gkey(k):
            sc=mscore(k,cg,tg,S)
            if GEOM!='oe_top1': return sc
            pl=plist[k]; t=sum(pl)
            return sc*(max(pl)/t if t>0 else 0.0)
        ga,gb=max(cg,key=gkey)
        for x in list(g):
            if g[x]==gb: g[x]=ga
        size[ga]+=size[gb]; size[gb]=0       # keep sizes current; before 19 Oct this was never updated
        big.discard(gb)
    # LF_GRPREFINE: after merging, nobody re-checks whether each contig is in its best group with
    # respect to the MERGED groups. Louvain optimised the partition at high resolution over many
    # small communities; the merge then changed the groups under it, so the partition is no longer
    # locally optimal. This moves each contig to the big group it has most normalised Hi-C contact
    # with, iterating to convergence. It imposes nothing external (unlike the reverted size cap) and
    # cannot split a chromosome - it moves single contigs toward their own strongest group.
    REF=int(os.environ.get('LF_GRPREFINE','0') or 0)
    if REF:
        # Modularity gain, NOT raw contact. Raw contact collapses everything into the largest group
        # (it has the most contact by virtue of being largest): measured on sainfoin, 7 groups ->
        # 1 group holding 94% of the backbone in 3 passes. The volume term is what stops that, and
        # it is the same criterion Louvain's own local moves use.
        kdeg=collections.Counter()
        for a,b2,d in G.edges(data=True):
            kdeg[a]+=d['weight']; kdeg[b2]+=d['weight']
        m2=sum(kdeg.values())            # = 2m
        vol=collections.Counter()
        for x,i in g.items(): vol[i]+=kdeg.get(x,0.0)
        for it in range(REF):
            moved=0
            for b in list(blen):
                if b not in g: continue
                gc=g.get(b)
                if gc not in big: continue
                kin=collections.Counter()
                for nb in G.neighbors(b):
                    gb=g.get(nb)
                    if gb in big: kin[gb]+=G[b][nb]['weight']
                kb=kdeg.get(b,0.0)
                bestg=gc; bestv=None
                for cand in big:
                    ve=vol[cand]-(kb if cand==gc else 0.0)
                    gain=kin.get(cand,0.0)-gam*ve*kb/max(m2,1e-12)
                    if bestv is None or gain>bestv: bestv=gain; bestg=cand
                if bestg!=gc:
                    vol[gc]-=kb; vol[bestg]+=kb; g[b]=bestg; moved+=1
            print('  refine pass %d: %d contigs moved'%(it+1,moved))
            if moved==0: break
        size=collections.Counter()
        for b in blen: size[g[b]]+=blen[b]
        big={k for k in big if size[k]>0}
    # LF_GRPATTACH=1: contigs left outside the big groups join the big group they contact most,
    # contact divided by the group's total. Default 0 leaves them as their own small groups.
    if int(os.environ.get('LF_GRPATTACH','0') or 0):
        tg=collections.Counter(); aff=collections.defaultdict(collections.Counter)
        for (a,b),v in cc.items():
            if a==b or a not in g or b not in g: continue
            ga,gb=g[a],g[b]
            if ga in big: tg[ga]+=v
            if gb in big: tg[gb]+=v
            if ga in big and gb not in big: aff[b][ga]+=v
            elif gb in big and ga not in big: aff[a][gb]+=v
        for x,c in aff.items(): g[x]=max(c,key=lambda k:c[k]/tg[k])
        print('LF_GRPATTACH: %d small contigs attached, %.1f Mb'%(len(aff),sum(blen[x] for x in aff)/1e6))
    merged=collections.defaultdict(set)
    for x,i in g.items(): merged[i].add(x)
    comms=list(merged.values())
    print('LF_NCHROM=%d: merged to %d big groups'%(NCH,len(big)))
comms=sorted(comms,key=lambda s:-sum(blen.get(x,0) for x in s))
print('communities',len(comms))
big_span=sum(blen.get(x,0) for x in comms[0])
# LF_GRPWARN: the biggest group's span, in average chromosomes, above which it is flagged as
# probably fusing chromosomes. Calibrated 2026-12-10 against truth on five genomes: the biggest
# group spans 1.15x (sainfoin, 7/7 chromosomes recovered), 1.36x (xjd, 8/8), 1.59x (banana, 11/11),
# 1.66x (potato, 12/12) and 2.56x (hypericum, 6/8). The old 1.5x threshold fired on banana and
# potato, which are both perfect; 2.0x separates all five. n=5, so this is a calibration and not
# a law. A Fiedler-cut conductance detector was tried instead and is WORSE: it ranks potato
# (12/12) at 0.39 of its own dataset median against hypericum (6/8) at 0.47, a false positive.
WARNX=float(os.environ.get('LF_GRPWARN','2.0') or 2.0)
if NCH>0 and big_span>WARNX*T/NCH:
    print('WARNING: biggest group spans %.2fx an average chromosome (%.1f Mb vs %.1f Mb expected) - it probably fuses %d chromosomes.'%(big_span*NCH/T,big_span/1e6,T/NCH/1e6,round(big_span*NCH/T)))
if big_span>0.5*T:
    print('WARNING: one group holds %.1f%% of the backbone - chromosome grouping has collapsed.'%(100*big_span/T))
    print('WARNING: naming will run genome-wide instead of per chromosome, which costs 8-13 points.')
    print('WARNING: set LF_NCHROM to the number of chromosomes and rerun this stage.')
grp={}
for i,s in enumerate(comms):
    for x in s: grp[x]=i
if held:
    nb=collections.Counter()
    att=0
    for b in held:
        agg=collections.Counter()
        for (a2,b2),v in cc.items():
            if a2==b and b2 in grp: agg[grp[b2]]+=v
            elif b2==b and a2 in grp: agg[grp[a2]]+=v
        if agg: grp[b]=agg.most_common(1)[0][0]; att+=1
        else: grp[b]=len(comms)+len(nb); nb[b]=1
    print('LF_GRPFILT: attached %d of %d held-out contigs by strongest contact'%(att,len(held)))
for i,s in enumerate(comms[:25]):
    print('  grp %2d  contigs %4d  span %10.1f Mb'%(i,len(s),sum(blen.get(x,0) for x in s)/1e6))
print('total span %.1f Mb'%(sum(blen.values())/1e6))
pickle.dump(dict(ubb=ubb,blen=blen,grp=grp,ncomm=len(comms)),open(D+'chromgrp.pkl','wb'))
