"""Şekil / figure (EN, TR)."""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
O = json.load(open('isinim.json'))
H_L = 67.5e3 / 3.0856776e22 * np.sqrt(0.69) * 3.15576e7; t_sun = 2.1e67
T = {'en': dict(x='$x=T_{\\rm mirror}/T$', y='$\\Delta N_{\\rm eff}$ (CMB epoch)', pl='Planck', bbn='BBN (Paper 24)', s4='CMB-S4 forecast',
                x2='fractional mass excess of the heaviest black hole', y2='e-fold advantage $\\ln(W_1/W_2)$', m='$M=10^{%d}\\,M_\\odot$'),
     'tr': dict(x='$x=T_{\\rm ayna}/T$', y='$\\Delta N_{\\rm eff}$ (CMB çağı)', pl='Planck', bbn='BBN (Makale 24)', s4='CMB-S4 öngörüsü',
                x2='en ağır kara deliğin kesirli kütle fazlası', y2='e-katlama üstünlüğü $\\ln(W_1/W_2)$', m='$M=10^{%d}\\,M_\\odot$')}
for lang, t in T.items():
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 3.0))
    x = np.linspace(0, 0.6, 300); a1.plot(x, 6.14 * x**4, color='k', lw=1.6)
    for v, c, lab in ((0.33 * 6.14 / 4.14, '#2a6fdb', t['bbn']), (0.28, '#d9534f', t['pl']), (0.06, '#7b4fc9', t['s4'])):
        a1.axhline(v, color=c, ls=':', lw=1.2); a1.text(0.01, v + 0.012, lab, color=c, fontsize=7)
    a1.set_xlabel(t['x']); a1.set_ylabel(t['y']); a1.set_xlim(0, 0.6); a1.set_ylim(0, 0.6)
    eps = np.logspace(-8, -1, 200)
    for k, c in ((6, '#5bb3a2'), (9, '#2a6fdb'), (10, '#d9534f')):
        M = 10.0**k; adv = H_L * t_sun * M**3 * ((1 + eps)**3 - 1)
        a2.loglog(eps, adv, color=c, lw=1.6, label=t['m'] % k)
    a2.set_xlabel(t['x2']); a2.set_ylabel(t['y2']); a2.legend(frameon=False, fontsize=7)
    fig.tight_layout(); fig.savefig(f'fig1_{lang}.pdf'); plt.close(fig)
