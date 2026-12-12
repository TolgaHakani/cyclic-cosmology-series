"""Şekil / figure (EN, TR) — Makale 31."""
import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
T = {'en': dict(t='brane conformal time $\\tau$', a='scale factor $a_\\pm/A$', p='positive tension (ours)', m='negative tension (mirror)',
                q='$q=r/c$', n='mirror / visible radiation $N_-/N_+$', cmb='CMB bound', w='residual warp $e^{-kL}$', g='$g$'),
     'tr': dict(t='brane konformal zamanı $\\tau$', a='ölçek çarpanı $a_\\pm/A$', p='pozitif gerilim (biz)', m='negatif gerilim (ayna)',
                q='$q=r/c$', n='ayna / görünür ışınım $N_-/N_+$', cmb='KMA sınırı', w='kalan bükülme $e^{-kL}$', g='$g$')}
cols = {1.0: '#2a6fdb', 0.5: '#5bb3a2', 0.2: '#e0a030'}
q = np.linspace(0.05, 6, 1200)
for lang, t in T.items():
    fig, (a0, a1, a2) = plt.subplots(1, 3, figsize=(7.6, 2.6))
    c, r = 1.0, 2.0; tau = np.linspace(-0.3, 0.3, 300)
    ap = np.where(tau < 0, 1 - c*tau, 1 + (r + c)*tau); am = np.where(tau < 0, 1 + c*tau, 1 + (r - c)*tau)
    a0.plot(tau, ap, color='#d9534f', lw=1.6, label=t['p']); a0.plot(tau, am, color='#7b4fc9', lw=1.6, label=t['m'])
    a0.axvline(0, color='0.6', ls=':', lw=1); a0.set_xlabel(t['t']); a0.set_ylabel(t['a']); a0.legend(frameon=False, fontsize=6.5, loc='upper left')
    for g, col in cols.items():
        N = ((q-(1+g))/(q+(1+g)))**2; ok = (N < 0.045) & (q > g)
        a1.semilogy(q, np.maximum(N, 1e-6), color=col, lw=1.0, alpha=0.5)
        a1.semilogy(np.where(ok, q, np.nan), np.maximum(N, 1e-6), color=col, lw=2.2, label=f"{t['g']}={g}")
        w = np.where(q > g, (q-g)/(q+g), np.nan)
        a2.plot(q, w, color=col, lw=1.0, alpha=0.5); a2.plot(np.where(ok, q, np.nan), w, color=col, lw=2.2, label=f"{t['g']}={g}")
    a1.axhline(0.045, color='0.4', ls='--', lw=1); a1.text(3.6, 0.06, t['cmb'], fontsize=7, color='0.3')
    a1.set_ylim(1e-4, 1.2); a1.set_xlabel(t['q']); a1.set_ylabel(t['n']); a1.legend(frameon=False, fontsize=6.5, loc='lower right')
    a2.set_ylim(0, 1); a2.set_xlabel(t['q']); a2.set_ylabel(t['w']); a2.legend(frameon=False, fontsize=6.5, loc='lower right')
    fig.tight_layout(); fig.savefig(f'fig1_{lang}.pdf'); plt.close(fig)
