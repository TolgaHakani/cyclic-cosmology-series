"""Şekiller / figures (EN, TR)."""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
import yirtilma as Y
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
D = json.load(open('yirtilma.json')); TP = Y.TP
COL = {-1.05: '#2a6fdb', -1.2: '#7b4fc9', -1.5: '#d9534f'}
L = {'en': dict(sys=['Milky Way', 'Solar system', 'Earth', 'hydrogen atom', 'nucleon', 'Planck freezing\n($H=1/t_P$)'],
                x='time before the rip [s]', w='$w$', H='$H\\,t_P$', t='$(t-t_{\\rm rip}^{\\rm GR})/t_P$',
                gr='GR (big rip)', rs='brane, spacelike bulk ($+\\rho^2$)', ss='brane, timelike bulk, $\\rho_c=3\\rho_P/2\\pi$',
                lqc='same form, $\\rho_c=0.41\\rho_P$ (LQC)', pl='Planck frequency $1/t_P$'),
     'tr': dict(sys=['Samanyolu', 'Güneş sistemi', 'Dünya', 'hidrojen atomu', 'nükleon', 'Planck donması\n($H=1/t_P$)'],
                x='yırtılmadan önceki süre [s]', w='$w$', H='$H\\,t_P$', t='$(t-t_{\\rm rip}^{\\rm GR})/t_P$',
                gr='GR (büyük yırtılma)', rs='brane, uzaysı ek boyut ($+\\rho^2$)', ss='brane, zamansı ek boyut, $\\rho_c=3\\rho_P/2\\pi$',
                lqc='aynı biçim, $\\rho_c=0.41\\rho_P$ (DKK)', pl='Planck frekansı $1/t_P$')}
def brane(w, rc, sign=-1, n=3000):
    """Analitik çözüm / analytic solution. sign=-1: x=sin^2(th), t=-(2/kHc)cot th, H=(Hc/2)sin 2th (t>0: ayna/mirror).
    sign=+1: x=sinh^2(th), t=-(2/kHc)coth th, H=(Hc/2)sinh 2th; tekillik t=-2/(kHc)'de / singularity at t=-2/(kHc)."""
    k = 3 * abs(1 + w); Hc = Y.Hc(rc)
    if sign < 0:
        th = np.linspace(1e-3, np.pi / 2, n); ts = -(2 / (k * Hc)) / np.tan(th); H = 0.5 * Hc * np.sin(2 * th)
        return np.concatenate([ts, -ts[::-1]]), np.concatenate([H, -H[::-1]])
    th = np.linspace(1e-3, 6, n); return -(2 / (k * Hc)) / np.tanh(th), 0.5 * Hc * np.sinh(2 * th)
for lang, t in L.items():
    fig, ax = plt.subplots(figsize=(6.2, 3.0))
    names = t['sys']
    for j, r in enumerate(D['rows']):
        w = r['w']; v = list(r['systems'].values()) + [r['freeze_tP'] * TP]
        ax.scatter(v, np.arange(len(v)) + (j - 1) * 0.18, s=22, color=COL[w], label='$w=%.2f$' % w, zorder=3)
    ax.set_xscale('log'); ax.set_yticks(range(len(names))); ax.set_yticklabels(names, fontsize=8); ax.invert_yaxis()
    ax.set_xlabel(t['x']); ax.grid(axis='x', color='0.9', lw=0.6); ax.set_xlim(1e-45, 1e17)
    ax.legend(frameon=False, fontsize=8, loc='lower left')
    fig.tight_layout(); fig.savefig(f'fig1_{lang}.pdf'); plt.close(fig)
    fig, ax = plt.subplots(figsize=(6.2, 3.3)); w = -1.2; k = 3 * abs(1 + w)
    tg = np.linspace(-25, -0.02, 600); ax.plot(tg, 2 / (k * -tg), color='k', lw=1.6, label=t['gr'])
    ts, H = brane(w, Y.RHO_C_FREEZE, +1); m = ts < 0; ax.plot(ts[m], H[m], color='#999999', lw=1.4, ls='--', label=t['rs'])
    ts, H = brane(w, Y.RHO_C_FREEZE, -1); ax.plot(ts, H, color='#2a6fdb', lw=2, label=t['ss'])
    ts, H = brane(w, Y.RHO_C_LQC, -1); ax.plot(ts, H, color='#5bb3a2', lw=1.4, label=t['lqc'])
    ax.axhline(1, color='#d9534f', lw=1, ls=':'); ax.text(-24.5, 1.06, t['pl'], color='#d9534f', fontsize=8)
    ax.axhline(0, color='0.5', lw=0.6)
    ax.set_xlim(-25, 6); ax.set_ylim(-1.3, 2.2); ax.set_xlabel(t['t']); ax.set_ylabel(t['H'])
    ax.legend(frameon=False, fontsize=7.5, loc='lower left')
    fig.tight_layout(); fig.savefig(f'fig2_{lang}.pdf'); plt.close(fig)
