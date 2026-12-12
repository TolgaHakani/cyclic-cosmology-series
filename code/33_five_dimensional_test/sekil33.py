"""Şekil / figure (EN, TR) — Makale 33."""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 8.5, 'axes.spines.top': False, 'axes.spines.right': False})
Y = json.load(open('bulk_yorunge.json')); P = json.load(open('bulk.json'))['pencere']; E = json.load(open('bulk_esik.json'))
T = {'en': dict(r='bulk radius $r$ (= brane scale factor)', t='bulk time $t$', p='positive tension (ours)', m='negative tension (mirror)',
                hz='horizon before', col='collision', h='$h=c^2\\ell^2/4$', g='elasticity $g$ (5D)', ge='empty mirror (exact)', gw='CMB window',
                mu='production efficiency $\\mu$', win='CMB-allowed $\\mu$', hm='$h_{\\max}$'),
     'tr': dict(r='bulk yarıçapı $r$ (= brane ölçek çarpanı)', t='bulk zamanı $t$', p='pozitif gerilim (biz)', m='negatif gerilim (ayna)',
                hz='önceki ufuk', col='çarpışma', h='$h=c^2\\ell^2/4$', g='esneklik $g$ (5B)', ge='boş ayna (kesin)', gw='KMA penceresi',
                mu='üretim verimi $\\mu$', win='KMA izinli $\\mu$', hm='$h_{\\max}$')}
for lang, t in T.items():
    fig, (a0, a1, a2) = plt.subplots(1, 3, figsize=(7.8, 2.7))
    for key, col, lab in (('pozitif', '#d9534f', t['p']), ('negatif', '#7b4fc9', t['m'])):
        for ph, ls in (('once', '-'), ('sonra', '-')):
            r, tt = Y[key][ph]; a0.plot(r, tt, ls, color=col, lw=1.6, label=lab if ph == 'once' else None)
    a0.axvline((4*0.05)**0.25, color='0.5', ls=':', lw=1); a0.text((4*0.05)**0.25 + 0.02, -0.65, t['hz'], fontsize=6.5, color='0.4', rotation=90)
    a0.plot([1], [0], 'k*', ms=7); a0.text(1.08, -0.06, t['col'], fontsize=6.5)
    a0.set_xlim(0.6, 2.6); a0.set_ylim(-0.7, 0.5); a0.set_xlabel(t['r']); a0.set_ylabel(t['t']); a0.legend(frameon=False, fontsize=6, loc='lower right')
    hs = np.linspace(1e-4, E['h_max'], 200); f = 1/(4*hs) - 1
    a1.plot(hs, (np.sqrt(f)*np.sinh(3*np.arcsinh(1/np.sqrt(f))) - 1)/2, color='#2a6fdb', lw=1.6, label=t['ge'])
    for p in P:
        if 'g_min' in p: a1.plot([p['h'], p['h']], [p['g_min'], p['g_max']], color='#e0a030', lw=4, alpha=0.7)
    a1.plot([], [], color='#e0a030', lw=4, alpha=0.7, label=t['gw']); a1.axhline(1, color='0.5', ls='--', lw=1)
    a1.set_xlabel(t['h']); a1.set_ylabel(t['g']); a1.set_ylim(0.9, 7); a1.legend(frameon=False, fontsize=6.5)
    for p in P:
        if 'mu_min' in p: a2.plot([p['h'], p['h']], [p['mu_min'], p['mu_max']], color='#5bb3a2', lw=5)
    a2.plot([], [], color='#5bb3a2', lw=5, label=t['win']); a2.axvline(E['h_max'], color='#d9534f', ls='--', lw=1)
    a2.text(E['h_max'] - 0.012, 0.42, t['hm'], fontsize=7, color='#d9534f', ha='right')
    a2.set_xscale('symlog', linthresh=0.01); a2.set_xlim(5e-4, 0.25); a2.set_xlabel(t['h']); a2.set_ylabel(t['mu']); a2.legend(frameon=False, fontsize=6.5, loc='lower left')
    fig.tight_layout(); fig.savefig(f'fig1_{lang}.pdf'); plt.close(fig)
