"""Şekil / figure (EN, TR) — Makale 36."""
import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from iki_g import GN, Yp
plt.rcParams.update({'font.size': 8.5, 'axes.spines.top': False, 'axes.spines.right': False})
T = {'en': dict(w='warp factor $w=e^{-kL}$', a='(a) Newton constant on the mirror brane', ga='$G_{N-}/G_{N+}$',
                l='light radion', s='stabilised radion', b='(b) mirror helium', y="$Y'_p$", ours='ours',
                c='(c) mirror recombination', z="$z'_{\\rm rec}$", d='(d) mirror mass scale', n='$N_*$ / ours', h31='H31', h35='H35'),
     'tr': dict(w='bükülme çarpanı $w=e^{-kL}$', a='(a) ayna branede Newton sabiti', ga='$G_{N-}/G_{N+}$',
                l='hafif radyon', s='kararlı radyon', b='(b) ayna helyumu', y="$Y'_p$", ours='bizimki',
                c='(c) ayna yeniden birleşmesi', z="$z'_{\\rm rek}$", d='(d) ayna kütle ölçeği', n='$N_*$ / bizimki', h31='H31', h35='H35')}
w = np.geomspace(1e-3, 0.95, 400)
cx = {0.2: '#2a6fdb', 0.3: '#5bb3a2', 0.4: '#e0a030'}
for lang, t in T.items():
    fig, ax = plt.subplots(2, 2, figsize=(7.4, 5.6)); (a1, a2), (a3, a4) = ax
    for a in (a1, a2, a3, a4):
        a.axvspan(0.18, 0.47, color='0.6', alpha=0.18); a.axvspan(1e-3, 0.0061, color='#7b4fc9', alpha=0.10); a.set_xscale('log'); a.set_xlabel(t['w'])
    rl = np.array([GN(v, True)[1]/GN(v, True)[0] for v in w]); rs = np.array([GN(v, False)[1]/GN(v, False)[0] for v in w])
    a1.loglog(w, rl, color='#2a6fdb', lw=1.5, label=t['l']); a1.loglog(w, rs, color='#d9534f', lw=1.5, label=t['s'])
    a1.set_ylabel(t['ga']); a1.set_title(t['a'], fontsize=8.5, loc='left'); a1.legend(frameon=False, fontsize=6.5, loc='lower right')
    a1.text(0.2, 1.4, t['h31'], fontsize=7); a1.text(1.2e-3, 1.4, t['h35'], fontsize=7, color='#5a3a9a'); a1.set_ylim(1e-6, 3)
    for x, col in cx.items():
        a2.plot(w, [Yp(x, v)[0] for v in w], color=col, lw=1.4, label=f'$x={x}$'); a2.plot([0.95], [Yp(x, 1)[0]], 'o', color=col, ms=3)
        a3.loglog(w, 1091*w/x - 1, color=col, lw=1.4, label=f'$x={x}$')
    a2.axhline(0.24, color='0.3', ls='--', lw=0.8); a2.text(0.0012, 0.27, t['ours'], fontsize=7)
    a2.set_ylabel(t['y']); a2.set_title(t['b'], fontsize=8.5, loc='left'); a2.legend(frameon=False, fontsize=6.5, loc='upper left')
    a3.axhline(1090, color='0.3', ls='--', lw=0.8); a3.text(0.0012, 1300, t['ours'], fontsize=7)
    a3.set_ylabel(t['z']); a3.set_title(t['c'], fontsize=8.5, loc='left'); a3.legend(frameon=False, fontsize=6.5, loc='lower right')
    a4.loglog(w, rl**-1.5, color='#2a6fdb', lw=1.5, label=t['l']); a4.loglog(w, rs**-1.5, color='#d9534f', lw=1.5, label=t['s'])
    a4.set_ylabel(t['n']); a4.set_title(t['d'], fontsize=8.5, loc='left'); a4.legend(frameon=False, fontsize=6.5, loc='upper right')
    fig.tight_layout(); fig.savefig(f'fig1_{lang}.pdf'); plt.close(fig)
