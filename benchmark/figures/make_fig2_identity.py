import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

SRC = 'stratify/metrics_v7hyb/%s_cross.txt'
OUT = sys.argv[1]
GEN = [('sainfoin', 'O. viciifolia', '#0072B2', 'o', '-'), ('banana', 'M. acuminata', '#E69F00', 's', '-'),
       ('xjd', 'M. sativa', '#009E73', '^', '-'), ('potato', 'S. tuberosum', '#CC79A7', 'v', '-'),
       ('hypericum', 'H. maculatum', '#555555', 'D', '--')]
BINS = ['below 95', '95 to 96', '96 to 97', '97 to 98', '98 to 99', '99 to 99.5', '99.5 to 100']

def band(ds):
    L = open(SRC % ds).read().split('\n')
    i = next(k for k, l in enumerate(L) if l.split()[:1] == ['95-100'])
    acc = [float(x) for x in L[i].split()[1:8]]
    n = [int(x) for x in L[i + 1].split()[:7]]
    return [a if m >= 5 else None for a, m in zip(acc, n)]

plt.rcParams.update({'font.family': 'serif', 'font.serif': ['Times New Roman', 'Nimbus Roman', 'DejaVu Serif'],
                     'font.size': 7, 'axes.linewidth': 0.5, 'pdf.fonttype': 42})
fig, ax = plt.subplots(figsize=(3.27, 2.3))
fig.subplots_adjust(left=0.14, right=0.985, top=0.97, bottom=0.30)
for ds, name, col, mk, ls in GEN:
    y = band(ds)
    xs = [i for i, v in enumerate(y) if v is not None]
    ax.plot(xs, [y[i] for i in xs], color=col, marker=mk, ms=3.2, lw=1.2, ls=ls, markeredgewidth=0, label=name)
    print(name, y)
ax.set_xticks(range(7)); ax.set_xticklabels(BINS, rotation=35, ha='right', fontsize=6.5)
ax.set_ylim(20, 100); ax.set_xlim(-0.3, 6.3)
ax.set_xlabel('Identity to the best-covering other haplotype (%)', labelpad=2)
ax.set_ylabel('Read accuracy (%)')
ax.grid(axis='y', color='#e4e4e4', lw=0.4); ax.set_axisbelow(True)
for s in ('top', 'right'): ax.spines[s].set_visible(False)
leg = ax.legend(frameon=False, fontsize=6.2, loc='lower left', ncol=2, handlelength=2.4, columnspacing=1.0, prop={'style': 'italic', 'size': 6.2})
fig.savefig(OUT + '.png', dpi=600); fig.savefig(OUT + '.pdf')
