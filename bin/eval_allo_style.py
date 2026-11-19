#!/usr/bin/env python3
"""Report PolySplit-Auto with the SAME metrics as PolySplit-Allo (BIBM 2026): Acc / Prec / Rec / F1.

Allo's definitions (paper Sec. Evaluation), applied unchanged:
  - every read gets a class, or counts as unassigned
  - anonymous groups are matched to the truth by the one-to-one assignment maximising agreement
  - Accuracy = fraction of EVALUATED reads assigned correctly; unassigned count as ERRORS
  - precision(class) = correct / assigned-to-it ; recall(class) = correct / true-of-it
  - unassigned reads lower recall, never precision
  - macro-average over classes, macro-F1 = harmonic mean of macro-P and macro-R

ONE unavoidable difference from Allo, state it in the paper: Allo's subgenomes are globally
coherent (different progenitor species), so it matches groups ONCE. In an autopolyploid the
reference's haplotype numbering is arbitrary PER CHROMOSOME, so matching is done per chromosome
and the four PILES are the four classes (the analogue of Allo's four subgenomes).
usage: eval_allo_style.py TRUTH_PAF ASSIGN_TSV [K]
"""
import sys
from collections import defaultdict, Counter
import numpy as np
from scipy.optimize import linear_sum_assignment

TRU, AS = sys.argv[1], sys.argv[2]
K = int(sys.argv[3]) if len(sys.argv) > 3 else 4

best = {}
for l in open(TRU):
    p = l.split('\t')
    if len(p) < 12: continue
    t = p[5]
    if '_' not in t: continue
    c, h = t.rsplit('_', 1)
    if not h.isdigit() or int(h) > K: continue
    mq = int(p[11]); b = best.get(p[0])
    if b is None or mq > b[2]: best[p[0]] = (c, int(h), mq)
truth = {r: (c, h) for r, (c, h, mq) in best.items() if mq >= 20}
del best
NT = len(truth)

seen = set(); asg = {}
for l in open(AS):
    f = l.rstrip('\n').split('\t')
    if len(f) < 2 or f[0] in seen: continue
    seen.add(f[0]); asg[f[0]] = f[1]

# per chromosome: count (group, true hap), Hungarian-match groups -> haps, best K of N.
# CLASSES are the reference homologs (chromosome, haplotype) - the same set for every method, so a
# 4-pile method and a 48-group method are macro-averaged over identical classes. Reads in groups the
# matching did not select count as unassigned (errors), exactly as in Allo.
# The chromosome is conditioned on, identically for every method: this is what the existing
# per-chromosome matching already does, made explicit. State it in the methods section.
by = defaultdict(Counter); truecnt = defaultdict(Counter)
for r, (c, h) in truth.items():
    truecnt[c][h] += 1
    g = asg.get(r)
    if g is not None: by[c][(g, h)] += 1

total_correct = 0.0; Ps = []; Rs = []
for c, cnt in by.items():
    groups = sorted({g for g, _ in cnt})
    gi = {g: i for i, g in enumerate(groups)}
    M = np.zeros((len(groups), K))
    for (g, h), v in cnt.items(): M[gi[g]][h - 1] += v
    ri, ci = linear_sum_assignment(-M)
    total_correct += M[ri, ci].sum()
    for i, j in zip(ri, ci):
        correct = M[i][j]
        pred = M[i].sum()          # reads from this chromosome in the matched group
        true = truecnt[c][j + 1]
        if pred: Ps.append(100 * correct / pred)
        if true: Rs.append(100 * correct / true)

acc = 100 * total_correct / NT
mp, mr = np.mean(Ps), np.mean(Rs)
f1 = 2 * mp * mr / (mp + mr) if mp + mr else 0
print(f"  evaluated reads (truth MAPQ>=20): {NT:,}   assigned: {sum(1 for r in truth if r in asg):,}")
print(f"  classes (chromosome x haplotype): {len(Rs)}")
print(f"  Acc {acc:.1f}   Prec {mp:.1f}   Rec {mr:.1f}   F1 {f1:.1f}")
