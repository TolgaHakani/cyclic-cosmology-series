"""Şekil / figure (EN, TR)."""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
import yukseltec as Y
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
O = json.load(open('yukseltec.json'))
T = {'en': dict(x='temperature $T$ [GeV]', y='$G_{\\rm eff}/G$ on the brane', l1='$\\lambda=(1\\,{\\rm TeV})^4$ (table-top bound)', l2='$\\lambda=(%.1f\\,{\\rm MeV})^4$ (BBN bound, Paper 24)',
                bbn='BBN', lim='Paper 24: $<1.054$', x2='$\\rho/\\rho_c$', y2='$H^2/(8\\pi G\\rho/3)$', gr='GR', sp='spacelike extra dimension: amplifies', tm='timelike extra dimension: caps and reverses'),
     'tr': dict(x='sıcaklık $T$ [GeV]', y='branede $G_{\\rm etkin}/G$', l1='$\\lambda=(1\\,{\\rm TeV})^4$ (masa üstü sınırı)', l2='$\\lambda=(%.1f\\,{\\rm MeV})^4$ (BBN sınırı, Makale 24)',
                bbn='BBN', lim='Makale 24: $<1.054$', x2='$\\rho/\\rho_c$', y2='$H^2/(8\\pi G\\rho/3)$', gr='GR', sp='uzaysı ek boyut: güçlendirir', tm='zamansı ek boyut: sınırlar ve döndürür')}
Ts = np.logspace(-4.5, 19.1, 1500)
for lang, t in T.items():
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 3.1))
    lm = O['RS']['lam_min_GeV4']
    a1.loglog(Ts, 1 + Y.rho(Ts) / 2e12, color='#2a6fdb', lw=1.6, label=t['l1'])
    a1.loglog(Ts, 1 + Y.rho(Ts) / (2 * lm), color='#d9534f', lw=1.6, label=t['l2'] % O['RS']['lam_min_MeV'])
    a1.axvspan(1e-4, 1e-2, color='0.9'); a1.text(1.3e-4, 1e3, t['bbn'], fontsize=7.5, color='0.35')
    a1.set_xlabel(t['x']); a1.set_ylabel(t['y']); a1.set_ylim(0.8, 1e80); a1.legend(frameon=False, fontsize=6.5, loc='upper left', bbox_to_anchor=(0.0, 0.92))
    S = O['sym']; x = np.array(S['x'])
    a2.loglog(x, np.ones_like(x), color='k', lw=1.2, label=t['gr'])
    a2.loglog(x, 1 + x, color='#7b4fc9', lw=1.6, label=t['sp'])
    m = x < 1; a2.loglog(x[m], 1 - x[m], color='#5bb3a2', lw=1.6, label=t['tm'])
    a2.set_xlabel(t['x2']); a2.set_ylabel(t['y2']); a2.set_ylim(1e-2, 20); a2.legend(frameon=False, fontsize=6.5, loc='lower left')
    fig.tight_layout(); fig.savefig(f'fig1_{lang}.pdf'); plt.close(fig)
