import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

SRC = 'stratify/metrics_v7hyb/hypericum_perchrom.txt'
OUT = sys.argv[1]

rows = {}
for line in open(SRC):
    f = line.rstrip('\n').split('\t')
    if f[0] == 'chrom':
        strata = f[5:]
    elif f[0].startswith('chr'):
        rows[f[0]] = [float(x.split('(')[0]) for x in f[5:]]

labels = [s.replace('<95', 'below 95').replace('-', ' to ').replace('.0', '') for s in strata]
x = range(len(strata))
fig, ax = plt.subplots(figsize=(5.2, 3.3))
for c, col, name in (('chr5', '#1f5f99', 'Chromosome 5'), ('chr2', '#c4572a', 'Chromosome 2')):
    ax.plot(x, rows[c], '-o', color=col, lw=2, ms=5, label=name)
ax.axhline(25, color='0.4', ls=':', lw=1)
ax.text(len(strata) - 1, 27, 'random assignment', ha='right', va='bottom', fontsize=7, color='0.3')
ax.set_xticks(list(x))
ax.set_xticklabels(labels, fontsize=7)
ax.set_ylim(0, 100)
ax.set_xlabel('Identity to the best-covering other haplotype (%)', fontsize=8)
ax.set_ylabel('Read accuracy (%)', fontsize=8)
ax.tick_params(axis='y', labelsize=7)
for s in ('top', 'right'):
    ax.spines[s].set_visible(False)
ax.legend(frameon=False, fontsize=8, loc='center right', bbox_to_anchor=(1.0, 0.45))
fig.tight_layout()
fig.savefig(OUT + '.png', dpi=400)
fig.savefig(OUT + '.pdf')
