"""Şekil / figure (EN, TR)."""
import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
import ilkel as I
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
T = {'en': dict(x='$x=T_{\\rm mirror}/T$', y1='primordial helium fraction', m='mirror sector $Y\'_p$', o='our sector $Y_p$', b='allowed by data ($x<0.46$)',
                y2='mirror overdensity needed for a PBH', nl='non-linear ($\\delta\'=1$)'),
     'tr': dict(x='$x=T_{\\rm ayna}/T$', y1='ilkel helyum kesri', m='ayna sektör $Y\'_p$', o='bizim sektör $Y_p$', b='veriyle izinli ($x<0.46$)',
                y2='ilkel kara delik için gereken ayna aşırı yoğunluğu', nl='doğrusal olmayan ($\\delta\'=1$)')}
x = np.linspace(0.08, 1.0, 200)
Y = np.array([I.Yp(v)[0] for v in x])
for lang, t in T.items():
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 3.0))
    a1.axvspan(0.08, 0.46, color='#5bb3a2', alpha=0.15); a1.text(0.1, 0.27, t['b'], fontsize=7, color='#2f7f6f')
    a1.plot(x, Y, color='#d9534f', lw=1.6, label=t['m']); a1.axhline(I.Yp(1.0)[0], color='#2a6fdb', ls='--', lw=1.2, label=t['o'])
    a1.set_xlabel(t['x']); a1.set_ylabel(t['y1']); a1.set_ylim(0.2, 0.9); a1.legend(frameon=False, fontsize=7)
    a2.axvspan(0.08, 0.46, color='#5bb3a2', alpha=0.15)
    a2.semilogy(x, 0.45 / x**4, color='#7b4fc9', lw=1.6); a2.axhline(1, color='0.4', ls=':', lw=1); a2.text(0.62, 1.4, t['nl'], fontsize=7, color='0.3')
    a2.set_xlabel(t['x']); a2.set_ylabel(t['y2'])
    fig.tight_layout(); fig.savefig(f'fig1_{lang}.pdf'); plt.close(fig)
