import sys
from collections import defaultdict

truth_f, assign_f = sys.argv[1], sys.argv[2]
K = int(sys.argv[3])
C = int(sys.argv[4])
min_frac = float(sys.argv[5]) if len(sys.argv) > 5 else 0.10

truth = {}
chrom_total = defaultdict(int)
with open(truth_f) as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if len(f) < 3:
            continue
        rid, c, h = f[0], f[1], f[2]
        truth[rid] = (c, h)
        chrom_total[c] += 1

counts = defaultdict(lambda: defaultdict(int))
seen = 0
with open(assign_f) as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if len(f) < 2:
            continue
        t = truth.get(f[0])
        if t is None:
            continue
        counts[(f[1], t[0])][t[1]] += 1
        seen += 1

claimed = {}
voters = 0
for (g, c), haps in counts.items():
    n = sum(haps.values())
    if n < min_frac * chrom_total[c]:
        continue
    voters += 1
    hap = max(haps.items(), key=lambda kv: (kv[1], kv[0]))[0]
    claimed.setdefault((c, hap), []).append((g, n, haps[hap] / n))

slots = C * K
dup = sum(1 for v in claimed.values() if len(v) > 1)
print("truth_reads\t%d" % len(truth))
print("graded_assigned\t%d" % seen)
print("groups\t%d" % len(set(g for g, _ in counts)))
print("voters\t%d" % voters)
print("slots\t%d" % slots)
print("distinct\t%d" % len(claimed))
print("bijection\t%.1f%%" % (100.0 * len(claimed) / slots))
print("dup_slots\t%d" % dup)
if len(sys.argv) > 6 and sys.argv[6] == "--detail":
    for (c, h) in sorted(claimed):
        for g, n, pur in claimed[(c, h)]:
            print("DETAIL\t%s\t%s\t%s\t%d\t%.3f" % (c, h, g, n, pur))
