import sys, os
from collections import Counter
GFA, OUT, ONEX = sys.argv[1], sys.argv[2], float(sys.argv[3])
RULE = sys.argv[4] if len(sys.argv) > 4 else 'unambig'
EXTRA = sys.argv[5] if len(sys.argv) > 5 and sys.argv[5] else None
rd={}; ln={}; links=[]
for l in open(GFA):
    if l[0]=='S':
        g=l.split()
        for t in g[3:]:
            if t.startswith('rd:i:'): rd[g[1]]=int(t[5:])
            elif t.startswith('LN:i:'): ln[g[1]]=int(t[5:])
    elif l[0]=='L':
        p=l.split('\t'); links.append((p[1],p[2],p[3],p[4]))
MINLEN=int(os.environ.get('LF_SC_MINLEN','20000') or 0)
STRICT={u for u in rd if int(round(rd[u]/ONEX))==1}
MODE=os.environ.get('LF_SC_LOW','')
if MODE in ('1','true','yes','2'):
    SC=STRICT|{u for u in rd if rd[u]/ONEX < 1.5 and ln.get(u,0) >= MINLEN}
    JOIN=SC if MODE!='2' else STRICT
    print('LF_SC_LOW=%s minlen=%d: %d unitigs carry a piece (was %d at round()==1); joining over %d'
          %(MODE,MINLEN,len(SC),len(STRICT),len(JOIN)),file=sys.stderr)
else:
    SC=STRICT; JOIN=STRICT
side = lambda u, o, is_from: (u, 'E' if (o == '+') == is_from else 'S')
nsc = Counter(); seen = set()
for a,oa,b,ob in links:
    if a in JOIN and b in JOIN:
        sa, sb = side(a,oa,True), side(b,ob,False)
        key = tuple(sorted([sa, sb]))
        if key in seen: continue          # GFA lists each overlap in both directions
        seen.add(key); nsc[sa] += 1; nsc[sb] += 1
par={u:u for u in SC}
def find(x):
    while par[x]!=x: par[x]=par[par[x]]; x=par[x]
    return x
for a,oa,b,ob in links:
    if a in JOIN and b in JOIN:
        if RULE == 'unambig' and not (nsc[side(a,oa,True)] == 1 and nsc[side(b,ob,False)] == 1): continue
        ra,rb=find(a),find(b)
        if ra!=rb: par[ra]=rb
n_extra = 0
if EXTRA:
    for l in open(EXTRA):
        f = l.split()
        if len(f) >= 2 and f[0] in JOIN and f[1] in JOIN:
            ra, rb = find(f[0]), find(f[1])
            if ra != rb: par[ra] = rb; n_extra += 1
    print(f"joined {n_extra:,} extra links from {EXTRA}")
with open(OUT,'w') as o:
    for u in sorted(SC): o.write(f"{u}\t{find(u)}\t1\n")
print(f"wrote {len(SC):,} single-copy unitigs in {len(set(find(u) for u in SC)):,} labeller-free pieces (join rule: {RULE}) -> {OUT}")
