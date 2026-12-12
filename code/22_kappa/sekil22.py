"""Şekiller / figures (EN, TR)."""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
D = json.load(open('ozet22.json')); G = json.load(open('ikilik.json'))['grid']
AMP, OC = D['amp'], D['Omega_c']; LIM = min(r['Ox95'] for r in D['rows'])
T = {'en': dict(x='$\\Omega_x$ ($w=-2/3$ component)', y='$\\Delta\\chi^2$', g=' + growth', lim='95% limit ($\\Delta\\chi^2=2.71$)',
                x2='$1-\\kappa$ (unconverted fraction)', y2='$\\Omega_x$ in steady state', ex='excluded', p16='$\\kappa=0.86$'),
     'tr': dict(x='$\\Omega_x$ ($w=-2/3$ bileşeni)', y='$\\Delta\\chi^2$', g=' + büyüme', lim='%95 sınırı ($\\Delta\\chi^2=2.71$)',
                x2='$1-\\kappa$ (dönüşmeyen kesir)', y2='kararlı durumda $\\Omega_x$', ex='dışlanan', p16='$\\kappa=0.86$')}
for lang, t in T.items():
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 3.0))
    for r in D['rows']:
        c = '#2a6fdb' if r['ds'] == 'pp' else '#d9534f'; ls = '-' if r['growth'] else '--'
        a1.plot(G, r['dchi2'], color=c, ls=ls, lw=1.6, marker='o', ms=3,
                label=('Pantheon+' if r['ds'] == 'pp' else 'DES-SN5YR') + (t['g'] if r['growth'] else ''))
    a1.axhline(2.71, color='0.4', ls=':', lw=1); a1.text(0.062, 1.7, t['lim'], fontsize=7, color='0.3')
    a1.set_xlim(0, 0.12); a1.set_ylim(0, 12); a1.set_xlabel(t['x']); a1.set_ylabel(t['y']); a1.legend(frameon=False, fontsize=7, loc='upper left', bbox_to_anchor=(0, 0.9))
    u = np.logspace(-5, 0, 300); k = 1 - u; ox = AMP * u * OC / k
    a2.loglog(u, ox, color='k', lw=1.6)
    a2.axhspan(LIM, 1e3, color='#d9534f', alpha=0.12); a2.axhline(LIM, color='#d9534f', lw=1)
    a2.text(2e-5, LIM * 3, t['ex'], color='#d9534f', fontsize=8)
    u16 = 0.14; a2.plot([u16], [AMP * u16 * OC / 0.86], 'o', color='#7b4fc9', ms=5); a2.text(0.03, 10, t['p16'], color='#7b4fc9', fontsize=8)
    a2.set_xlim(1e-5, 1); a2.set_ylim(1e-4, 1e3); a2.set_xlabel(t['x2']); a2.set_ylabel(t['y2'])
    fig.tight_layout(); fig.savefig(f'fig1_{lang}.pdf'); plt.close(fig)
