"""Şekil / figure (EN, TR)."""
import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from tohum import qM_cmb, QM_LYA, QM_LYA_CONS
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
T = {'en': dict(x='seed mass $M$ [$M_\\odot$]', y='localized share of dark matter $q$', cmb='Planck isocurvature', lya='Lyman-$\\alpha$ (2$\\sigma$)',
                lyc='Lyman-$\\alpha$ (conservative)', st='stellar\nremnants', gal='galaxy\nhaloes', cl='groups,\nclusters', ex='excluded'),
     'tr': dict(x='tohum kütlesi $M$ [$M_\\odot$]', y='karanlık maddenin yerel payı $q$', cmb='Planck izokurvatur', lya='Lyman-$\\alpha$ (2$\\sigma$)',
                lyc='Lyman-$\\alpha$ (temkinli)', st='yıldız\nkalıntıları', gal='galaksi\nhaleleri', cl='gruplar,\nkümeler', ex='dışlanmış')}
for lang, t in T.items():
    fig, ax = plt.subplots(figsize=(5.6, 3.6))
    M = np.logspace(-1, 16, 300)
    for v, c, lab, ls in ((qM_cmb(), '#2a6fdb', t['cmb'], '-'), (QM_LYA, '#d9534f', t['lya'], '-'), (QM_LYA_CONS, '#d9534f', t['lyc'], '--')):
        ax.loglog(M, np.minimum(1, v / M), ls, color=c, lw=1.6, label=lab)
    ax.fill_between(M, np.minimum(1, QM_LYA / M), 1, color='#d9534f', alpha=0.12, lw=0)
    for lo, hi, lab in ((0.3, 3, t['st']), (1e11, 1e13, t['gal']), (1e13, 1e15, t['cl'])):
        ax.axvspan(lo, hi, color='0.9', zorder=0); ax.text(np.sqrt(lo * hi), 3e-15, lab, fontsize=6.5, ha='center', color='0.35')
    ax.text(1e8, 1e-3, t['ex'], fontsize=8, color='#a33')
    ax.set_ylim(1e-15, 2); ax.set_xlabel(t['x']); ax.set_ylabel(t['y']); ax.legend(frameon=False, fontsize=7, loc='center left', bbox_to_anchor=(0.0, 0.42))
    fig.tight_layout(); fig.savefig(f'fig1_{lang}.pdf'); plt.close(fig)
