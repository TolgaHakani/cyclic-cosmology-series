"""Şekil / figure (EN, TR) — Makale 38."""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 8.5, 'axes.spines.top': False, 'axes.spines.right': False})
G = {c: json.load(open(f'gz_{c}.json')) for c in ['pp', 'pp_noomc', 'des', 'pp_shoes', 'pp_shoes_noomc']}
O = json.load(open('ozet38.json'))
def arr(c, k):
    g = G[c]; return np.array([r['q'] for r in g]), np.array([r[k] for r in g])
COL = {'pp_noomc': '#2a6fdb', 'pp': '#e0a030', 'des': '#5bb3a2', 'pp_shoes': '#d9534f', 'pp_shoes_noomc': '#7b4fc9'}
T = {'en': dict(q='collision asymmetry $q$', d='$\\Delta\\chi^2$ relative to $\\Lambda$CDM', a='(a) without SH0ES', b='(b) with SH0ES',
                c='(c) where the penalty comes from (no $\\omega_c$ prior)', e='(d) predicted $G$ excess', win='H31 window (light radion)',
                lab={'pp_noomc': 'Pantheon+, no $\\omega_c$ prior (clean)', 'pp': 'Pantheon+, $\\omega_c$ prior', 'des': 'DES-SN5YR, $\\omega_c$ prior',
                     'pp_shoes': 'Pantheon+ + SH0ES, $\\omega_c$ prior', 'pp_shoes_noomc': 'Pantheon+ + SH0ES, no $\\omega_c$ prior'},
                bb='BBN ($Y_p$, D/H)', late='BAO + $\\theta_*$ + SN', g='$G/G_0-1$', gb='nucleosynthesis', gr='recombination', lim='95% bound (clean)'),
     'tr': dict(q='çarpışma asimetrisi $q$', d='$\\Lambda$CDM\'e göre $\\Delta\\chi^2$', a='(a) SH0ES olmadan', b='(b) SH0ES ile',
                c='(c) ceza nereden geliyor ($\\omega_c$ önceliği yok)', e='(d) öngörülen $G$ fazlası', win='H31 penceresi (hafif radyon)',
                lab={'pp_noomc': 'Pantheon+, $\\omega_c$ önceliksiz (temiz)', 'pp': 'Pantheon+, $\\omega_c$ önceliği', 'des': 'DES-SN5YR, $\\omega_c$ önceliği',
                     'pp_shoes': 'Pantheon+ + SH0ES, $\\omega_c$ önceliği', 'pp_shoes_noomc': 'Pantheon+ + SH0ES, $\\omega_c$ önceliksiz'},
                bb='BBN ($Y_p$, D/H)', late='BAO + $\\theta_*$ + SN', g='$G/G_0-1$', gb='nükleosentez', gr='yeniden birleşme', lim='%95 sınırı (temiz)')}
for lang, t in T.items():
    fig, ax = plt.subplots(2, 2, figsize=(7.4, 5.6)); (a1, a2), (a3, a4) = ax
    for a in (a1, a2, a3, a4): a.axvspan(1.44, 1.585, color='0.88', lw=0)
    for a, cs in ((a1, ['pp_noomc', 'pp', 'des']), (a2, ['pp_shoes', 'pp_shoes_noomc'])):
        for c in cs:
            q, x = arr(c, 'chi2'); a.plot(q, x - x[0], 'o-', ms=3, lw=1.4, color=COL[c], label=t['lab'][c])
        a.axhline(0, color='0.4', lw=0.7); a.axhline(4, color='0.4', ls=':', lw=0.8)
        a.set_xlabel(t['q']); a.set_ylabel(t['d']); a.set_xlim(0.98, 2.02); a.legend(frameon=False, fontsize=6.5, loc='upper left')
    a1.set_ylim(-10, 30); a2.set_ylim(-30, 30); a1.set_title(t['a'], fontsize=8.5, loc='left'); a2.set_title(t['b'], fontsize=8.5, loc='left')
    a1.text(1.6, -8.5, t['win'], fontsize=6.5, color='0.35')
    q, x = arr('pp_noomc', 'chi2'); _, b = arr('pp_noomc', 'chi2_bbn')
    a3.plot(q, b - b[0], 'o-', ms=3, color='#2a6fdb', label=t['bb']); a3.plot(q, (x - x[0]) - (b - b[0]), 's--', ms=3, color='#e0a030', label=t['late'])
    a3.axhline(4, color='0.4', ls=':', lw=0.8); a3.set_xlabel(t['q']); a3.set_ylabel('$\\Delta\\chi^2$'); a3.set_title(t['c'], fontsize=8.5, loc='left'); a3.legend(frameon=False, fontsize=6.5)
    q, gb = arr('pp_noomc', 'dG_BBN'); _, gr = arr('pp_noomc', 'dG_rek')
    a4.plot(q, gb, 'o-', ms=3, color='#d9534f', label=t['gb']); a4.plot(q, gr, 's-', ms=3, color='#2a6fdb', label=t['gr'])
    a4.axvline(1.548, color='0.2', ls='--', lw=0.9); a4.text(1.56, 0.12, t['lim'], fontsize=6.5)
    a4.set_xlabel(t['q']); a4.set_ylabel(t['g']); a4.set_title(t['e'], fontsize=8.5, loc='left'); a4.legend(frameon=False, fontsize=6.5, loc='upper left')
    fig.tight_layout(); fig.savefig(f'fig1_{lang}.pdf'); plt.close(fig)
