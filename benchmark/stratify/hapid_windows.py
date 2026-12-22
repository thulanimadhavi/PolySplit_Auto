import sys, os, glob, re
from collections import defaultdict
tmp, fai, P, W, outf = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
NPART = P - 1
L = {}
for line in open(fai):
    f = line.split('\t'); L[f[0]] = int(f[1])
de_re = re.compile(r'\tde:f:([0-9.eE+-]+)')
rows = []
for paf in sorted(glob.glob(os.path.join(tmp, '*.paf'))):
    tag = os.path.basename(paf)[:-4]
    if tag not in L: continue
    cov = defaultdict(lambda: defaultdict(float))
    idw = defaultdict(lambda: defaultdict(float))
    for line in open(paf):
        f = line.rstrip('\n').split('\t')
        if len(f) < 12 or f[5] != tag: continue
        m = de_re.search(line)
        if not m: continue
        ident = 1.0 - float(m.group(1))
        q = f[0]; ts, te = int(f[7]), int(f[8])
        for w in range(ts // W, (te - 1) // W + 1):
            a = max(ts, w * W); b = min(te, (w + 1) * W)
            if b > a:
                cov[w][q] += (b - a); idw[w][q] += (b - a) * ident
    for w in range((L[tag] + W - 1) // W):
        wlen = min(W, L[tag] - w * W)
        c = cov.get(w, {})
        per = {q: min(bp, wlen) for q, bp in c.items()}
        tot = sum(per.values())
        align = tot / (wlen * NPART) if wlen and NPART else 0.0
        if tot > 0:
            mean_id = sum(idw[w].values()) / sum(c.values())
            best_q = max(c, key=lambda q: c[q])
            max_id = idw[w][best_q] / c[best_q]
        else:
            mean_id = max_id = ''
        rows.append((tag, w, wlen, round(min(align, 1.0), 4),
                     '' if mean_id == '' else round(mean_id, 6),
                     '' if max_id == '' else round(max_id, 6),
                     len(per), NPART))
with open(outf, 'w') as o:
    o.write('hapseq\twin\twin_len\talignability\tmean_identity\tnearest_identity\tn_partners_aligned\tn_partners\n')
    for r in rows: o.write('\t'.join(str(x) for x in r) + '\n')
print(f'{outf}: {len(rows)} windows')
