"""Şekiller / figures (EN, TR)."""
import numpy as np, json, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from birikme import KT0, R_OBS, kappa_needed
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
items = [('X/Y', 1e25, 'X/Y bosons'), ('monopol', 1e25, 'monopole'), ('steril ν (4.8e8 GeV)', 4.8e17, 'heavy sterile ν'),
         ('gluino/skuark', 2e12, 'gluino/squark'), ('WIMP', 1e11, 'WIMP'), ('proton', 9.383e8, 'proton'),
         ('elektron', 5.11e5, 'electron'), ('keV steril ν', 7e3, 'keV sterile ν'), ('nötrino', 0.05, 'neutrino'),
         ('QCD aksiyonu', 1e-5, 'QCD axion'), ('ultra hafif aksiyon', 1e-22, 'ultralight axion')]
T = {'en': dict(x='$\\log_{10} a_{\\rm d}$ (conformal detachment, $m\\,a_{\\rm d}=k_BT_0$)', now='today', rb='non-processed baryonic fraction $r_b$',
                k='conversion efficiency $\\kappa$ needed for $\\rho_{\\rm DM}/\\rho_b=5.36$', ft='fine-tuned ($\\kappa\\to1/r_{\\rm DM}$)', lab=2),
     'tr': dict(x='$\\log_{10} a_{\\rm d}$ (konformal kopuş, $m\\,a_{\\rm d}=k_BT_0$)', now='bugün', rb='işlenmemiş baryonik pay $r_b$',
                k='$\\rho_{\\rm KM}/\\rho_b=5.36$ için gereken dönüşüm verimi $\\kappa$', ft='ince ayarlı ($\\kappa\\to1/r_{\\rm KM}$)', lab=0)}
for lang, t in T.items():
    fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2), gridspec_kw=dict(width_ratios=[1.15, 1]))
    y = np.arange(len(items))[::-1]
    for yi, (tr, m, en) in zip(y, items):
        v = np.log10(KT0 / m); c = '#d9534f' if v < 0 else '#2a6fdb'
        ax[0].barh(yi, v, color=c, height=0.6)
    ax[0].set_yticks(y); ax[0].set_yticklabels([it[t['lab']] for it in items], fontsize=7)
    ax[0].axvline(0, color='k', lw=0.8); ax[0].text(0.5, len(items) - 0.6, t['now'], fontsize=7)
    ax[0].set_xlabel(t['x'], fontsize=7.5)
    rb = np.logspace(-3, 0, 200)
    for rd, c in ((1.0, '#d9534f'), (0.9, '#3a9d5d'), (0.5, '#2a6fdb')):
        ax[1].semilogx(rb, kappa_needed(rd, rb), color=c, lw=1.6, label=f'$r_{{\\rm DM}}={rd}$')
    ax[1].axvspan(1e-3, 0.03, color='0.92', zorder=0); ax[1].text(1.1e-3, 1.9, t['ft'], fontsize=6.5, color='0.35')
    ax[1].set_xlabel(t['rb']); ax[1].set_ylabel(t['k'], fontsize=7.5); ax[1].legend(frameon=False, fontsize=7.5, loc='center right')
    fig.tight_layout(); fig.savefig(f'fig1_{lang}.pdf'); plt.close(fig)
