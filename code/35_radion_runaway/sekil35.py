"""Şekil / figure (EN, TR) — Makale 35."""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 8.5, 'axes.spines.top': False, 'axes.spines.right': False})
D = json.load(open('radyon.json'))
H0yr = 0.675/9.778e9
T = {'en': dict(a='(a) chirped log-periodic $w(z)$', z='redshift $z$', w='$w$',
                b='(b) the period is set by the potential', pr='predicted $\\langle|\\phi\'|\\rangle/2f$', loc='local $\\omega$',
                c='(c) why the radion must run away', kl='brane separation $kL$', v='roll rate $|d\\phi/dN|$', cas='Cassini', llr='lunar laser ranging', mes='MESSENGER',
                h31='H31 freeze', ok='allowed', run='runaway',
                d='(d) a joint prediction', g='$\\dot G/G$ [yr$^{-1}$]', gm='$\\gamma-1$', meas='measured (1$\\sigma$)'),
     'tr': dict(a='(a) cıvıltılı log-periyodik $w(z)$', z='kırmızıya kayma $z$', w='$w$',
                b='(b) periyodu potansiyel belirler', pr='öngörü $\\langle|\\phi\'|\\rangle/2f$', loc='yerel $\\omega$',
                c='(c) radyon neden kaçmalı', kl='brane ayrılığı $kL$', v='yuvarlanma hızı $|d\\phi/dN|$', cas='Cassini', llr='Ay lazer ölçümü', mes='MESSENGER',
                h31='H31 donması', ok='izinli', run='kaçış',
                d='(d) ortak bir öngörü', g='$\\dot G/G$ [yıl$^{-1}$]', gm='$\\gamma-1$', meas='ölçülen (1$\\sigma$)')}
for lang, t in T.items():
    fig, ax = plt.subplots(2, 2, figsize=(7.4, 5.6)); (a1, a2), (a3, a4) = ax
    z = np.array(D['ornek_egri']['z']); w = np.array(D['ornek_egri']['w'])
    a1.plot(z, w, color='#2a6fdb', lw=1.4); a1.axhline(-1, color='0.5', ls='--', lw=0.8)
    a1.set_xlim(0, 6); a1.set_xlabel(t['z']); a1.set_ylabel(t['w']); a1.set_title(t['a'], fontsize=8.5, loc='left')
    for m in D['mekanizma']:
        a2.plot(m['omega_ongoru'], m['omega_yerel'], 'o', ms=3.5, color='#e0a030')
    xx = np.linspace(0, 40, 10); a2.plot(xx, xx, color='0.4', lw=0.8, ls='--')
    a2.set_xlabel(t['pr']); a2.set_ylabel(t['loc']); a2.set_title(t['b'], fontsize=8.5, loc='left')
    kL = np.linspace(0, 9, 400); wv = np.exp(-kL); vmax = 2.2e-13*np.sqrt(6)/(2*wv*H0yr)
    a3.fill_between(kL, 0, np.minimum(np.minimum(vmax, 7.1e-4/wv), 1.5), where=kL > -np.log(0.0061), color='#5bb3a2', alpha=0.25, label=t['ok'])
    a3.plot(kL, vmax, color='#7b4fc9', lw=1.2, label=t['llr']); a3.plot(kL, 7.1e-4/wv, color='#e0a030', lw=1.2, label=t['mes']); a3.axvline(-np.log(0.0061), color='#d9534f', ls='--', lw=1, label=t['cas'])
    a3.axvspan(-np.log(0.469), -np.log(0.180), color='0.6', alpha=0.25); a3.text(0.75, 1.3, t['h31'], fontsize=7)
    a3.annotate('', xy=(6.3, 0.6), xytext=(1.9, 0.6), arrowprops=dict(arrowstyle='->', color='0.3'))
    a3.text(3.0, 0.66, t['run'], fontsize=7, color='0.3')
    a3.set_ylim(0, 1.5); a3.set_xlim(0, 9); a3.set_xlabel(t['kl']); a3.set_ylabel(t['v']); a3.set_title(t['c'], fontsize=8.5, loc='left')
    a3.legend(frameon=False, fontsize=6.5, loc='upper right')
    for v, mk in ((0.1, 's'), (0.25, 'o')):
        ww = np.geomspace(1e-3, 0.0061, 30); gd = -2*ww*v*H0yr/np.sqrt(6); gm = -1/(1.5*(1/ww**2 - 1) + 2)
        a4.plot(gd, gm, '-', color='#2a6fdb' if v == 0.25 else '#5bb3a2', lw=1.3, label=f'$|\\phi\'|={v}$')
    a4.errorbar([7.1e-14], [2.1e-5], xerr=[7.6e-14], yerr=[2.3e-5], fmt='k.', ms=4, lw=0.8, label=t['meas'])
    a4.axvspan(-4e-14, 4e-14, color='#e0a030', alpha=0.15, label=t['mes']); a4.axhline(0, color='0.7', lw=0.6); a4.axvline(0, color='0.7', lw=0.6)
    a4.set_xlabel(t['g']); a4.set_ylabel(t['gm']); a4.set_title(t['d'], fontsize=8.5, loc='left'); a4.legend(frameon=False, fontsize=6.5, loc='lower right')
    a4.ticklabel_format(style='sci', scilimits=(0, 0))
    fig.tight_layout(); fig.savefig(f'fig1_{lang}.pdf'); plt.close(fig)
