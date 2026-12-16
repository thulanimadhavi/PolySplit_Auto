import os, sys, gzip, collections

# fill the reads the Hi-C stages left unassigned, using the pile each read aligns to best.
# the pipeline is MORE accurate than this where it does commit, so its calls are never
# overwritten; only unassigned reads are touched.
RP, MQ, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
K = int(sys.argv[4])
GATE = int(os.environ.get("LF_REMAP_MAPQ", "0"))

best = {}
for l in gzip.open(MQ, "rt") if MQ.endswith(".gz") else open(MQ):
    p = l.rstrip("\n").split("\t")
    if len(p) < 3: continue
    q = int(p[1])
    pile = int(p[2][1:]) if p[2][1:].isdigit() else 0
    if not 1 <= pile <= K: continue
    b = best.get(p[0])
    # a long read can have several primary alignments; keep its highest-MAPQ one
    if b is None or q > b[0]: best[p[0]] = (q, pile)

n = kept = resc = 0
with open(OUT, "w") as o:
    for l in open(RP):
        f = l.rstrip("\n").split("\t")
        n += 1
        p = int(f[1]) if len(f) > 1 and f[1].isdigit() else 0
        if 1 <= p <= K:
            kept += 1
        else:
            b = best.get(f[0])
            if b is not None and b[0] >= GATE:
                f = [f[0], str(b[1])] + f[2:]
                resc += 1
        o.write("\t".join(f) + "\n")
print("[R] reads %d  already assigned %d (%.2f%%)  rescued %d (%.2f%%)  now assigned %.2f%%"
      % (n, kept, 100.0 * kept / n, resc, 100.0 * resc / n, 100.0 * (kept + resc) / n),
      file=sys.stderr)
print("[R] rescued reads are assigned at well below the accuracy of the Hi-C calls, so report "
      "the rescued share and their accuracy next to any figure that uses them", file=sys.stderr)
