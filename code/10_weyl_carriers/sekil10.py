"""Şekil 10 / Figure 10: A(xi)/A(0) vs xi, iki parametre kümesi / two parameter sets.
Kullanım / usage: python3 sekil10.py  (xi_iz_ft_*.npy aynı klasörde / in the same folder)"""
import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
sets = [('xi_iz_ft_0.1_3.0.npy', r'$\varepsilon=0.1,\ \omega=3$', 'o'),
        ('xi_iz_ft_0.023_1.5.npy', r'$\varepsilon=0.023,\ \omega=1.5$', 's')]
lab = {'en': ('non-minimal coupling $\\xi$', '$A(\\xi)/A(0)$'),
       'tr': ('minimal olmayan bağlaşım $\\xi$', '$A(\\xi)/A(0)$')}
for lang, (xl, yl) in lab.items():
    fig, ax = plt.subplots(figsize=(5.2, 3.6))
    x = np.linspace(0, 1/6, 50); ax.plot(x, 1-6*x, 'k--', lw=1, label=r'$1-6\xi$')
    for f, l, m in sets:
        d = np.load(f); ax.plot(d[:, 0], d[:, 2]/d[0, 2], m, ms=6, label=l)
    ax.axvline(1/6, color='0.6', lw=1, ls=':')
    ax.set_xlabel(xl); ax.set_ylabel(yl); ax.legend(frameon=False, fontsize=8)
    fig.tight_layout(); fig.savefig(f'fig_xi_{lang}.pdf')
