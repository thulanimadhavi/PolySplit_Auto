#!/usr/bin/env python3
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
    SOFT=float(os.environ.get('LF_GRPSOFT','0') or 0)
    EXP=T/NCH
    def mscore(k,cg,tg,S):
        base=cg[k]/(tg[k[0]]*tg[k[1]]/S)
        if SOFT<=0: return base
        res=size[k[0]]+size[k[1]]
        return base*(1.0 if res<=EXP else (EXP/res)**SOFT)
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
    REF=int(os.environ.get('LF_GRPREFINE','0') or 0)
    if REF:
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
