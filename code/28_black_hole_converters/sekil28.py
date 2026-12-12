"""Şekil / figure (EN, TR)."""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.integrate import quad
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
O = json.load(open('donusturucu.json'))
T = {'en': dict(x='$\\ln x_n$ (this aeon)', y='$\\ln x_{n+1}$ (next aeon)', b1='$\\beta=+1$: colder sector makes lighter BHs', b2='$\\beta=-1$: colder sector makes heavier BHs',
                id='$x_{n+1}=x_n$', z='redshift $z$', m='black-hole mass [$M_\\odot$]', s='Eddington growth, seed $%s\\,M_\\odot$ at $z=%d$'),
     'tr': dict(x='$\\ln x_n$ (bu evren)', y='$\\ln x_{n+1}$ (sonraki evren)', b1='$\\beta=+1$: soğuk sektör daha hafif KD yapar', b2='$\\beta=-1$: soğuk sektör daha ağır KD yapar',
                id='$x_{n+1}=x_n$', z='kırmızıya kayma $z$', m='kara delik kütlesi [$M_\\odot$]', s='Eddington büyümesi, $z=%d$\'de $%s\\,M_\\odot$ tohum')}
h, Om, Or = 0.675, 0.31, 9.1e-5; OL = 1 - Om - Or; tH = 977.8 / (100 * h)
age = lambda z: quad(lambda a: 1 / (a * np.sqrt(Om / a**3 + Or / a**4 + OL)), 0, 1 / (1 + z))[0] * tH * 1e3
for lang, t in T.items():
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 3.1))
    K = 3.0; lx = np.linspace(-1.2, 1.2, 400); x = np.exp(lx)
    for beta, c, lab in ((1, '#2a6fdb', t['b1']), (-1, '#d9534f', t['b2'])):
        mu = x**beta; lnR = np.log(mu) + K * (mu**3 - 1)
        a1.plot(lx, np.clip(lnR / 4, -1.5, 1.5), color=c, lw=1.6, label=lab)
    a1.plot(lx, lx, color='0.5', ls=':', lw=1, label=t['id']); a1.axhline(0, color='0.8', lw=0.6); a1.axvline(0, color='0.8', lw=0.6)
    a1.set_xlim(-1.2, 1.2); a1.set_ylim(-1.5, 1.5); a1.set_xlabel(t['x']); a1.set_ylabel(t['y']); a1.legend(frameon=False, fontsize=6.3, loc='upper left')
    zz = np.linspace(30, 8, 200)
    for (M0, zs), c in zip(((100, 30), (1e4, 20), (1e5, 15)), ('#999999', '#5bb3a2', '#7b4fc9')):
        zr = zz[zz <= zs]; M = M0 * np.exp((np.array([age(v) for v in zr]) - age(zs)) / 45.0)
        lab = (t['s'] % (('10^{%d}' % np.log10(M0)), zs)) if lang == 'en' else (t['s'] % (zs, '10^{%d}' % np.log10(M0)))
        a2.semilogy(zr, M, color=c, lw=1.5, label=lab)
    for name, z, Mobs in (('UHZ1', 10.07, 4e7), ('GN-z11', 10.6, 1.6e6)):
        a2.plot(z, Mobs, 'o', color='#d9534f', ms=6); a2.annotate(name, (z, Mobs), xytext=(5, 4), textcoords='offset points', fontsize=7.5)
    a2.invert_xaxis(); a2.set_xlabel(t['z']); a2.set_ylabel(t['m']); a2.set_ylim(10, 1e9); a2.legend(frameon=False, fontsize=6.3, loc='upper left')
    fig.tight_layout(); fig.savefig(f'fig1_{lang}.pdf'); plt.close(fig)
