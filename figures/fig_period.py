import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 9})
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.1))
N = np.logspace(5, 10.5, 200)
for R, ls in ((15, ':'), (29, '-'), (46, '--'), (124, '-.')):
    ax[0].loglog(N, R * N, 'k', ls=ls, lw=1, label=f'R = {R}')
ax[0].axhline(2**31 - 2, color='C3', lw=1.5); ax[0].text(1.3e5, 2.7e9, 'MLCG period\n$2^{31}-2$', color='C3', fontsize=8, va='bottom')
for n, lab in ((128**3, '$128^3$'), (512**3, '$512^3$'), (1e8, '1 cm$\\times$1 cm$\\times$1 mm'), (800**3, '$800^3$')):
    ax[0].plot(n, 29 * n, 'o', ms=4, color='C0')
    if n == 1e8:   # moved to the left, clear of the curves, with a leader line
        ax[0].annotate(lab + ' ($R$ = 29)', (n, 29 * n), textcoords='data', xytext=(1.3e5, 9e10), fontsize=7, ha='left', va='center',
                       arrowprops=dict(arrowstyle='-', lw=0.5, color='0.3', shrinkB=3))
    elif n == 512**3:
        ax[0].annotate(lab, (n, 29 * n), textcoords='offset points', xytext=(14, -16), fontsize=7, ha='left',
                       arrowprops=dict(arrowstyle='-', lw=0.5, color='0.3', shrinkB=2))
    else:
        ax[0].annotate(lab, (n, 29 * n), textcoords='offset points', xytext=(-4, 6), fontsize=7, ha='right')
ax[0].plot(1e8, 124.25e8, 's', ms=4.5, color='C1', zorder=4)
ax[0].annotate('1 cm block, 3 mm wound,\ncase B ($R$ = 124)', (1e8, 124.25e8), xytext=(1.3e5, 9e11), textcoords='data',
               fontsize=7, ha='left', va='top', color='C1', arrowprops=dict(arrowstyle='-', lw=0.5, color='C1', shrinkB=3))
ax[0].set(xlabel='lattice sites per run', ylabel='draws per run', title=''); ax[0].legend(fontsize=6.5, loc='lower right', handlelength=2.2, borderpad=0.3, labelspacing=0.25)
runs = np.logspace(0, 5.5, 200)
for n, lab in ((128 * 128 * 48, '128$\\times$128$\\times$48'), (3e6, '3$\\times10^6$'), (1e8, '$10^8$')):
    ax[1].loglog(runs, 25 * n * runs / (2**31 - 2), lw=1.2, label=f'{lab} sites')
ax[1].axhline(1, color='C3', lw=1.5); ax[1].text(1.5e3, 1.4, 'one MLCG period', color='C3', fontsize=8)
n_cross = (2**31 - 2) / (25 * 3e6)          # 28.6 runs of 3e6 sites at R = 25
ax[1].plot(n_cross, 1, 'o', ms=4.5, color='C1', zorder=4)
ax[1].annotate(f'{n_cross:.1f} runs', (n_cross, 1), textcoords='offset points', xytext=(10, -22), fontsize=7, ha='left', color='C1',
               arrowprops=dict(arrowstyle='-', lw=0.5, color='C1', shrinkB=3))
ax[1].set(xlabel='runs in the ensemble', ylabel='draw demand / MLCG period', title=''); ax[1].legend(fontsize=7, loc='upper left')
ax[0].text(0.5, -0.25, '(a) one run', transform=ax[0].transAxes, ha='center', va='top', fontsize=9)
ax[1].text(0.5, -0.25, '(b) ensembles (R = 25)', transform=ax[1].transAxes, ha='center', va='top', fontsize=9)
fig.tight_layout(); fig.subplots_adjust(bottom=0.25); fig.savefig('fig_period.pdf'); fig.savefig('fig_period.png', dpi=300)
