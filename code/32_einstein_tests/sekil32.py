"""Şekil / figure (EN, TR) — Makale 32."""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
B = json.load(open('b1_alanlar.json')); K = json.load(open('b1_kutle.json'))
AD = ['minimal kutlesiz (xi=0, m=0)', 'minimal kutleli (xi=0, m=2)', 'Higgs benzeri (xi=10, m=2)',
      'konformal kutleli (xi=1/6, m=2)', 'Dirac fermiyonu (m=2)']
L = {'en': ['minimal, massless', 'minimal, $m=2$', 'Higgs-like, $\\xi=10$', 'conformal, $m=2$', 'Dirac fermion, $m=2$'],
     'tr': ['minimal, kütlesiz', 'minimal, $m=2$', 'Higgs benzeri, $\\xi=10$', 'konformal, $m=2$', 'Dirac fermiyonu, $m=2$']}
T = {'en': dict(q='$q=r/c$', y='mirror / visible energy $N_-/N_+$', an='leading order $((q-2)/(q+2))^2$', cmb='CMB bound',
                m='mass $m$ (units of $c/A$)', cs='conformal scalar', d='Dirac fermion'),
     'tr': dict(q='$q=r/c$', y='ayna / görünür enerji $N_-/N_+$', an='öncü mertebe $((q-2)/(q+2))^2$', cmb='KMA sınırı',
                m='kütle $m$ ($c/A$ biriminde)', cs='konformal skaler', d='Dirac fermiyonu')}
mk = ['o', 's', '^', 'D', 'v']; col = ['#2a6fdb', '#5bb3a2', '#7b4fc9', '#e0a030', '#d9534f']
qq = np.linspace(1.05, 5, 600)
for lang, t in T.items():
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 3.0))
    a1.semilogy(qq, np.maximum(((qq-2)/(qq+2))**2, 1e-5), color='0.3', lw=1.2, label=t['an'])
    for i, ad in enumerate(AD):
        qs = sorted(B, key=float)
        a1.semilogy([float(q)*(1+0.02*(i-2)) for q in qs], [B[q][ad]['enerji'] for q in qs], mk[i], color=col[i], ms=4.5, label=L[lang][i])
    a1.axhline(0.045, color='0.5', ls='--', lw=1); a1.text(4.0, 0.035, t['cmb'], fontsize=7, color='0.4')
    a1.set_ylim(1e-3, 30); a1.set_xlabel(t['q']); a1.set_ylabel(t['y']); a1.legend(frameon=False, fontsize=5.8, loc='upper left', ncol=2)
    for q, ls in (('2.0', '-'), ('2.5', '--')):
        ms = [0.25, 1.0, 4.0, 12.0]
        a2.semilogx(ms, [K[f'{q}_{m}']['konformal skaler'] for m in ms], ls, marker='D', color='#e0a030', ms=4, label=f"{t['cs']}, $q={q}$")
        a2.semilogx(ms, [K[f'{q}_{m}']['Dirac'] for m in ms], ls, marker='v', color='#d9534f', ms=4, label=f"{t['d']}, $q={q}$")
    a2.axhline(0.045, color='0.5', ls='--', lw=1)
    a2.set_ylim(0, 0.22); a2.set_xlabel(t['m']); a2.set_ylabel(t['y']); a2.legend(frameon=False, fontsize=6, loc='upper right')
    fig.tight_layout(); fig.savefig(f'fig1_{lang}.pdf'); plt.close(fig)
