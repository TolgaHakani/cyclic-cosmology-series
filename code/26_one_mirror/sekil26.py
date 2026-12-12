"""Şekil / figure (EN, TR)."""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
B = json.load(open('brane.json'))
T = {'en': dict(x='$x=T_{\\rm mirror}/T$', y='$\\Delta N_{\\rm eff}$', b='BBN epoch ($4.14x^4$)', c='CMB epoch ($6.14x^4$)',
                lb='BBN bound (Paper 24)', lc='Planck bound', v=['inherited', 'thermal', 'mirror brane'], al='allowed', ex='excluded if dissipative', cold='allowed if $x\\lesssim0.2$'),
     'tr': dict(x='$x=T_{\\rm ayna}/T$', y='$\\Delta N_{\\rm eff}$', b='BBN çağı ($4.14x^4$)', c='CMB çağı ($6.14x^4$)',
                lb='BBN sınırı (Makale 24)', lc='Planck sınırı', v=['miras', 'ısıl', 'ayna brane'], al='izinli', ex='dissipatifse dışlanır', cold='$x\\lesssim0.2$ ise izinli')}
def tern(fi, ft, fb):                                     # üçgen koordinatları / ternary to cartesian
    return 0.5 * (2 * ft + fb) / (fi + ft + fb), np.sqrt(3) / 2 * fb / (fi + ft + fb)
for lang, t in T.items():
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 3.2), gridspec_kw=dict(width_ratios=[1.1, 1]))
    x = np.linspace(0, 0.7, 300)
    a1.plot(x, 4.14 * x**4, color='#2a6fdb', lw=1.6, label=t['b']); a1.plot(x, 6.14 * x**4, color='#d9534f', lw=1.6, label=t['c'])
    a1.axhline(B['dN_bbn_max'], color='#2a6fdb', ls=':', lw=1); a1.axhline(B['dN_cmb_max'], color='#d9534f', ls=':', lw=1)
    a1.text(0.02, B['dN_bbn_max'] + 0.02, t['lb'], fontsize=7, color='#2a6fdb'); a1.text(0.02, B['dN_cmb_max'] - 0.06, t['lc'], fontsize=7, color='#d9534f')
    a1.set_xlabel(t['x']); a1.set_ylabel(t['y']); a1.set_ylim(0, 0.8); a1.set_xlim(0, 0.7); a1.legend(frameon=False, fontsize=7, loc='upper left', bbox_to_anchor=(0, 0.85))
    a2.set_aspect('equal'); a2.axis('off')
    C = [tern(1, 0, 0), tern(0, 1, 0), tern(0, 0, 1)]
    a2.add_patch(Polygon(C, closed=True, fill=False, lw=1))
    fb = 0.05; a2.add_patch(Polygon([tern(1, 0, 0), tern(0, 1, 0), tern(0, 1 - fb, fb), tern(1 - fb, 0, fb)], closed=True, color='#5bb3a2', alpha=0.5))
    fb2 = 0.3; a2.add_patch(Polygon([tern(1 - 0.05, 0, 0.05), tern(0, 1 - 0.05, 0.05), tern(0, 1 - fb2, fb2), tern(1 - fb2, 0, fb2)], closed=True, color='#5bb3a2', alpha=0.18))
    a2.add_patch(Polygon([tern(1 - fb2, 0, fb2), tern(0, 1 - fb2, fb2), tern(0, 0, 1)], closed=True, color='#d9534f', alpha=0.12))
    for (px, py), lab, dx, dy in zip(C, t['v'], (-0.02, 0.02, 0), (-0.06, -0.06, 0.03)):
        a2.text(px + dx, py + dy, lab, ha='right' if lab == t['v'][0] else ('left' if lab == t['v'][1] else 'center'), fontsize=8)
    a2.text(0.5, 0.012, t['al'] + ' ($f_{\\rm br}<0.05$)', ha='center', fontsize=7)
    a2.text(0.5, 0.17, t['cold'], ha='center', fontsize=7, color='#2f7f6f')
    a2.text(0.5, 0.45, t['ex'], ha='center', fontsize=7, color='#b03a35')
    a2.set_xlim(-0.25, 1.25); a2.set_ylim(-0.12, 0.95)
    fig.tight_layout(); fig.savefig(f'fig1_{lang}.pdf'); plt.close(fig)
