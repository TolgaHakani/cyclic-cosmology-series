"""Şekil / figure (EN, TR)."""
import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from miras import SIG_LZ, kappa_needed
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
T = {'en': dict(F='inherited fraction $F=\\Omega_{\\rm inh}/\\Omega_{\\rm DM}$', s='largest allowed $\\sigma_{\\chi n}$ [cm$^2$]',
                ex='excluded by LZ (2025)', al='allowed', f='thermal fraction $f_{\\rm th}=1-F$', k='required conversion efficiency $\\kappa$'),
     'tr': dict(F='miras kesri $F=\\Omega_{\\rm miras}/\\Omega_{\\rm KM}$', s='izin verilen en büyük $\\sigma_{\\chi n}$ [cm$^2$]',
                ex='LZ (2025) ile dışlanmış', al='izinli', f='ısıl kesir $f_{\\rm ısıl}=1-F$', k='gereken dönüşüm verimi $\\kappa$')}
for lang, t in T.items():
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0))
    F = np.linspace(0, 0.9999, 400); s = SIG_LZ / (1 - F)
    ax[0].semilogy(F, s, color='#d9534f', lw=1.6); ax[0].fill_between(F, s, 1e-43, color='#d9534f', alpha=0.15, lw=0)
    ax[0].text(0.15, 3e-46, t['ex'], fontsize=7.5, color='#a33'); ax[0].text(0.15, 5e-49, t['al'], fontsize=7.5, color='0.3')
    ax[0].set_ylim(1e-49, 1e-43); ax[0].set_xlabel(t['F']); ax[0].set_ylabel(t['s'])
    f = np.linspace(0, 1, 200)
    for rb, c in ((0.9, '#2a6fdb'), (0.1, '#3a9d5d'), (0.01, '#7a5cc4')):
        ax[1].plot(f, kappa_needed(f, 1.0, rb), color=c, lw=1.6, label=f'$r_b={rb}$')
    ax[1].set_xlabel(t['f']); ax[1].set_ylabel(t['k']); ax[1].legend(frameon=False, fontsize=7.5)
    fig.tight_layout(); fig.savefig(f'fig1_{lang}.pdf'); plt.close(fig)
