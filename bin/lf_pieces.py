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
rd={}; ln={}; links=[]
for l in open(GFA):
    if l[0]=='S':
        g=l.split()
        for t in g[3:]:
            if t.startswith('rd:i:'): rd[g[1]]=int(t[5:])
            elif t.startswith('LN:i:'): ln[g[1]]=int(t[5:])
    elif l[0]=='L':
        p=l.split('\t'); links.append((p[1],p[2],p[3],p[4]))
# LF_SC_LOW=1 also treats cn=0 unitigs (depth below 0.5x ONEX) as single-copy. The default rule
# keeps only depth that rounds to exactly 1x, which drops BOTH collapsed unitigs (cn>=2, handled by
# shared_blocks.py) and under-covered ones (cn=0, handled by nothing). On hypericum the cn=0 class is
# 3,234 unitigs / 349,135 gradeable reads = 10.6% of all gradeable reads, dropped here and never
# recovered downstream.
# Mode 2 is the one to use. Mode 1 widens the set used BOTH to pick pieces and to count
# single-copy neighbours for the unambig join rule, and that second effect destroys the joining:
# with the wider set almost every unitig end gains a second qualifying neighbour, the rule refuses
# the join, and unitigs per piece collapses from 1.25-1.42 to 1.01 on every dataset. On banana that
# cost 1.22M placed reads against 0.93M gained and read accuracy fell 71.08 to 67.03. Mode 2 keeps
# the strict cn=1 set for neighbour counting and joining, so existing pieces are untouched, and adds
# the low-depth unitigs as their own single-unitig pieces.
# LF_SC_MINLEN is a length floor on the admitted low-depth unitigs, and it is what makes the
# option affordable. W and R are dense N x N over pieces, so the piece count sets both memory and
# runtime: without a floor xjd goes from 14,774 pieces to 63,773, the two matrices from 1 GB to
# 30 GB, and the locus build had covered 450,000 of 1,172,174 loci in an hour when it was stopped.
# The low-depth unitigs sit in a 10 to 50 kb band, so a 20 kb floor admits 8,141 of xjd's 46,250
# while keeping 93.7 to 100% of the recruited reads they carry on the other four datasets.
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
# the end of a unitig a link leaves from / arrives at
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
