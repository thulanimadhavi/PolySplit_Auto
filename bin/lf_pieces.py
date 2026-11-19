# Write labeller-free pieces as a seg_pile. Column 3 is a PLACEHOLDER (1): nothing downstream
# may read it as a label (annealer runs --frame none, --mu 0, random init, unsolved dropped).
# usage: write_lf_segpile.py GFA OUT ONEX [all|unambig]
#   all     : union every link whose two ends are single-copy by depth (original rule)
#   unambig : union a single-copy link only if, on the joined side of EACH end, that end has exactly
#             one single-copy neighbour. A second single-copy partner on the same side is a homolog
#             branch point, and joining through it merges homologs: on XJD the 'all' rule's pieces
#             have a purity ceiling of 79.7%, 'unambig' 96.7% (potato 92.6% -> 97.4%).
import sys, os
from collections import Counter
GFA, OUT, ONEX = sys.argv[1], sys.argv[2], float(sys.argv[3])
RULE = sys.argv[4] if len(sys.argv) > 4 else 'unambig'
# optional: extra links to join after the rule (e.g. branch points resolved by reads), unitigA unitigB [...]
EXTRA = sys.argv[5] if len(sys.argv) > 5 and sys.argv[5] else None
rd={}; links=[]
for l in open(GFA):
    if l[0]=='S':
        g=l.split()
        for t in g[3:]:
            if t.startswith('rd:i:'): rd[g[1]]=int(t[5:])
    elif l[0]=='L':
        p=l.split('\t'); links.append((p[1],p[2],p[3],p[4]))
# LF_SC_LOW=1 also treats cn=0 unitigs (depth below 0.5x ONEX) as single-copy. The default rule
# keeps only depth that rounds to exactly 1x, which drops BOTH collapsed unitigs (cn>=2, handled by
# shared_blocks.py) and under-covered ones (cn=0, handled by nothing). On hypericum the cn=0 class is
# 3,234 unitigs / 349,135 gradeable reads = 10.6% of all gradeable reads, dropped here and never
# recovered downstream.
if os.environ.get('LF_SC_LOW','') in ('1','true','yes'):
    SC={u for u in rd if rd[u]/ONEX < 1.5}
    print('LF_SC_LOW: single-copy set widened to depth < 1.5x ONEX: %d unitigs (was %d at round()==1)'
          %(len(SC),len({u for u in rd if int(round(rd[u]/ONEX))==1})),file=sys.stderr)
else:
    SC={u for u in rd if int(round(rd[u]/ONEX))==1}
# the end of a unitig a link leaves from / arrives at
side = lambda u, o, is_from: (u, 'E' if (o == '+') == is_from else 'S')
nsc = Counter(); seen = set()
for a,oa,b,ob in links:
    if a in SC and b in SC:
        sa, sb = side(a,oa,True), side(b,ob,False)
        key = tuple(sorted([sa, sb]))
        if key in seen: continue          # GFA lists each overlap in both directions
        seen.add(key); nsc[sa] += 1; nsc[sb] += 1
par={u:u for u in SC}
def find(x):
    while par[x]!=x: par[x]=par[par[x]]; x=par[x]
    return x
for a,oa,b,ob in links:
    if a in SC and b in SC:
        if RULE == 'unambig' and not (nsc[side(a,oa,True)] == 1 and nsc[side(b,ob,False)] == 1): continue
        ra,rb=find(a),find(b)
        if ra!=rb: par[ra]=rb
n_extra = 0
if EXTRA:
    for l in open(EXTRA):
        f = l.split()
        if len(f) >= 2 and f[0] in SC and f[1] in SC:
            ra, rb = find(f[0]), find(f[1])
            if ra != rb: par[ra] = rb; n_extra += 1
    print(f"joined {n_extra:,} extra links from {EXTRA}")
with open(OUT,'w') as o:
    for u in sorted(SC): o.write(f"{u}\t{find(u)}\t1\n")
print(f"wrote {len(SC):,} single-copy unitigs in {len(set(find(u) for u in SC)):,} labeller-free pieces (join rule: {RULE}) -> {OUT}")
