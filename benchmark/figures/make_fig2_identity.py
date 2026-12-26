import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

SRC = 'stratify/metrics_v7hyb/%s_cross.txt'
OUT = sys.argv[1]
GEN = [('sainfoin', 'O. viciifolia', '#0072B2', 'o', '-'), ('banana', 'M. acuminata', '#E69F00', 's', '-'),
       ('xjd', 'M. sativa', '#009E73', '^', '-'), ('potato', 'S. tuberosum', '#CC79A7', 'v', '-'),
       ('hypericum', 'H. maculatum', '#555555', 'D', '-')]
BINS = ['below 95', '95 to 96', '96 to 97', '97 to 98', '98 to 99', '99 to 99.5', '99.5 to 100']

def band(ds):
    L = open(SRC % ds).read().split('\n')
    i = next(k for k, l in enumerate(L) if l.split()[:1] == ['95-100'])
    acc = [float(x) for x in L[i].split()[1:8]]
    n = [int(x) for x in L[i + 1].split()[:7]]
    return [a if m >= 5 else None for a, m in zip(acc, n)]

plt.rcParams.update({'font.size': 7, 'axes.linewidth': 0.5, 'pdf.fonttype': 42})
fig, ax = plt.subplots(figsize=(3.27, 2.3))
fig.subplots_adjust(left=0.14, right=0.985, top=0.97, bottom=0.30)
for ds, name, col, mk, ls in GEN:
    y = band(ds)
    xs = [i for i, v in enumerate(y) if v is not None]
    ax.plot(xs, [y[i] for i in xs], color=col, marker=mk, ms=3.2, lw=1.2, ls=ls, markeredgewidth=0, label=name)
    print(name, y)
ax.set_xticks(range(7)); ax.set_xticklabels(BINS, rotation=35, ha='right', fontsize=6.5)
ax.axhline(25, color='0.4', ls=':', lw=0.7)
ax.text(6.25, 26.5, 'random assignment (33.3 for M. acuminata)', ha='right', va='bottom', fontsize=5.5, color='0.3')
ax.set_ylim(0, 100); ax.set_xlim(-0.3, 6.3)
ax.set_xlabel('Identity to the best-covering other haplotype (%)', labelpad=2)
ax.set_ylabel('Read accuracy (%)')
ax.grid(axis='y', color='#e4e4e4', lw=0.4); ax.set_axisbelow(True)
for s in ('top', 'right'): ax.spines[s].set_visible(False)
leg = ax.legend(frameon=False, fontsize=6.2, loc='lower left', bbox_to_anchor=(0.0, -0.02), ncol=3, handlelength=1.5, columnspacing=0.6, handletextpad=0.4, borderaxespad=0.2, prop={'style': 'italic', 'size': 5.9})
fig.savefig(OUT + '.png', dpi=600); fig.savefig(OUT + '.pdf')
