"""Şekil / figure (EN, TR) — Makale 34."""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 8.5, 'axes.spines.top': False, 'axes.spines.right': False})
D = json.load(open('kalici.json'))
r_f = lambda q: ((q - 2)/(q + 2))**2
U = D['adim3']['dNeff_max']; rmax = D['adim3']['rmax']
T = {'en': dict(n='aeon $n$', r='mirror / visible $r_n$', a='(a) multi-aeon map, mirror hot at start',
                phi='inherited fraction $\\varphi$', rf='fresh ratio $r_f$', b='(b) who dominates',
                pos='positive brane takes over', hys='first winner persists',
                q='$q=r/c$', y='$N_-/N_+$', c='(c) H31 window with current $N_{\\rm eff}$', old='old bound', new='ACT DR6 / SPT-3G',
                d='(d) a tension flip at the last crossover', dn='minimum $\\Delta N_{\\rm eff}$ today', act='current bound'),
     'tr': dict(n='evren $n$', r='ayna / görünür $r_n$', a='(a) çok evrenli harita, ayna sıcak başlar',
                phi='miras kesri $\\varphi$', rf='taze oran $r_f$', b='(b) kim baskın olur',
                pos='pozitif brane devralır', hys='ilk kazanan sürer',
                q='$q=r/c$', y='$N_-/N_+$', c='(c) güncel $N_{\\rm eff}$ ile H31 penceresi', old='eski sınır', new='ACT DR6 / SPT-3G',
                d='(d) son geçişte gerilim dönüşümü', dn='bugün en az $\\Delta N_{\\rm eff}$', act='güncel sınır')}
cols = {'0.0': '#2a6fdb', '0.45': '#5bb3a2', '0.6': '#e0a030', '0.9': '#d9534f'}
for lang, t in T.items():
    fig, ax = plt.subplots(2, 2, figsize=(7.4, 5.6)); (a1, a2), (a3, a4) = ax
    for phi, col in cols.items():
        s = D['yorunge'][phi]; a1.semilogy(range(len(s)), s, 'o-', ms=2.5, color=col, lw=1.2, label=f'$\\varphi={phi}$')
    a1.axhline(1, color='0.5', ls='--', lw=0.8); a1.set_xlabel(t['n']); a1.set_ylabel(t['r']); a1.set_title(t['a'], fontsize=8.5, loc='left')
    a1.legend(frameon=False, fontsize=6.5, ncol=2, loc='center right')
    rf = np.linspace(0, 0.2, 100)
    a2.fill_between(rf, 0, (1 - rf)/2, color='#2a6fdb', alpha=0.15); a2.fill_between(rf, (1 - rf)/2, 1, color='#d9534f', alpha=0.12)
    a2.plot(rf, (1 - rf)/2, color='0.3', lw=1); a2.text(0.02, 0.2, t['pos'], fontsize=7, color='#1d4f9a'); a2.text(0.02, 0.75, t['hys'], fontsize=7, color='#9a2f2a')
    a2.set_xlim(0, 0.2); a2.set_ylim(0, 1); a2.set_xlabel(t['rf']); a2.set_ylabel(t['phi']); a2.set_title(t['b'], fontsize=8.5, loc='left')
    q = np.linspace(1.02, 5, 800)
    a3.semilogy(q, np.maximum(r_f(q), 1e-5), color='0.2', lw=1.3)
    a3.axhline(0.045, color='0.55', ls=':', lw=1, label=t['old']); a3.axhline(rmax, color='#d9534f', ls='--', lw=1, label=t['new'])
    lo, hi = D['adim3']['q_pencere']; a3.axvspan(lo, hi, color='#5bb3a2', alpha=0.15)
    a3.set_ylim(1e-4, 1); a3.set_xlabel(t['q']); a3.set_ylabel(t['y']); a3.set_title(t['c'], fontsize=8.5, loc='left'); a3.legend(frameon=False, fontsize=6.5, loc='lower right')
    p = [x['phi'] for x in D['adim4']['tablo']]; dn = [max(x['dNeff_min'], 1e-4) for x in D['adim4']['tablo']]
    a4.loglog(np.maximum(p, 1e-3), dn, 'o-', color='#7b4fc9', ms=3.5, lw=1.2)
    a4.axhline(U, color='#d9534f', ls='--', lw=1, label=t['act']); a4.axvline(D['adim4']['phi_kritik'], color='0.5', ls=':', lw=1)
    a4.text(D['adim4']['phi_kritik']*1.15, 2e-3, f"$\\varphi_c={D['adim4']['phi_kritik']:.3f}$", fontsize=7)
    a4.set_xlabel(t['phi']); a4.set_ylabel(t['dn']); a4.set_title(t['d'], fontsize=8.5, loc='left'); a4.legend(frameon=False, fontsize=6.5, loc='upper left')
    fig.tight_layout(); fig.savefig(f'fig1_{lang}.pdf'); plt.close(fig)
