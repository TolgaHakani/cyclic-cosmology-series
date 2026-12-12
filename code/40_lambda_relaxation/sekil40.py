"""Sekil / figure (EN, TR) - Makale 40 / Paper 40."""
import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from erime import roll
plt.rcParams.update({'font.size': 8.5, 'axes.spines.top': False, 'axes.spines.right': False})
l = 1.0
def pair(rp, rm):
    sp, sm = 1 + rp, 1 - rm
    y0 = l*np.arctanh(1/sp); Hl2 = sp**2 - 1
    if sm <= sp: return Hl2, np.nan, np.nan
    d = l*np.arctanh(1/sm); L = y0 - d; w = np.sinh(d/l)/np.sinh(y0/l)
    return Hl2, L, w
T = {'en': dict(a='(a) the mirror vacuum sets the separation, not $\\Lambda$', ax='mirror vacuum energy $-\\rho_-/\\rho_+$',
                L='separation $L/\\ell$', w='warp $w$', H='$(H\\ell)^2/(2\\rho_+/\\sigma)$ on our brane',
                ep='energy parity:\nbranes coincide', nost='no static\npair',
                b='(b) roll while the barriers are melted', bx='hidden-sector temperature $T_h/T_\\gamma$',
                by='minima crossed', thr='half a minimum', an='trace-anomaly\nheating',
                f14='$f=10^{14}$ GeV', f15='$f=10^{15}$ GeV', f16='$f=10^{16}$ GeV'),
     'tr': dict(a='(a) ayna vakumu $\\Lambda$\'yı değil ayrılığı belirler', ax='ayna vakum enerjisi $-\\rho_-/\\rho_+$',
                L='ayrılık $L/\\ell$', w='bükülme $w$', H='bizim branede $(H\\ell)^2/(2\\rho_+/\\sigma)$',
                ep='enerji paritesi:\nbraneler çakışır', nost='statik çift\nyok',
                b='(b) bariyerler eriyikken yuvarlanma', bx='gizli sektör sıcaklığı $T_h/T_\\gamma$',
                by='aşılan minimum sayısı', thr='yarım minimum', an='iz anomalisi\nile ısınma',
                f14='$f=10^{14}$ GeV', f15='$f=10^{15}$ GeV', f16='$f=10^{16}$ GeV')}
rp = 1e-3
xs = np.geomspace(0.3, 300, 500)
res = np.array([pair(rp, -x*rp) for x in xs])
rs = np.geomspace(0.01, 1, 70)
curves = {}
for f in (1e14, 1e15, 1e16):
    curves[f] = (np.array([roll(r, f, 8)[0] for r in rs]), np.array([roll(r, f, 10/3)[0] for r in rs]))
for lang in ('en', 'tr'):
    t = T[lang]; fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.9))
    ax = axs[0]
    ax.plot(xs, res[:, 1], color='#2a6fbb', lw=1.6, label=t['L'])
    ax.plot(xs, res[:, 2], color='#d0752a', lw=1.6, label=t['w'])
    ax.plot(xs, res[:, 0]/(2*rp + rp**2), color='#444444', lw=1.2, ls='--', label=t['H'])
    ax.axvline(1, color='#888888', lw=0.8, ls=':'); ax.axvspan(0.3, 1, color='#eeeeee', zorder=0)
    ax.text(0.55, 1.9, t['nost'], ha='center', fontsize=7, color='#555555')
    ax.annotate(t['ep'], xy=(1.0, 0.0), xytext=(2.2, 1.6), fontsize=7, arrowprops=dict(arrowstyle='->', lw=0.7, color='#555555'), color='#555555')
    ax.set_xscale('log'); ax.set_ylim(0, 4.2); ax.set_xlabel(t['ax']); ax.set_title(t['a'], fontsize=8.5, loc='left')
    ax.legend(frameon=False, fontsize=7, loc='upper left', bbox_to_anchor=(0.02, 0.98))
    ax = axs[1]
    cols = {1e14: '#c0392b', 1e15: '#2a6fbb', 1e16: '#3c8d4f'}
    for f, lab in ((1e14, t['f14']), (1e15, t['f15']), (1e16, t['f16'])):
        hi, lo = curves[f]
        ax.fill_between(rs, np.maximum(lo, 1e-9), np.maximum(hi, 1e-9), color=cols[f], alpha=0.25, lw=0)
        ax.plot(rs, np.maximum(hi, 1e-9), color=cols[f], lw=1.5, label=lab)
    ax.axhline(0.5, color='#444444', lw=0.9, ls='--'); ax.text(0.011, 0.6, t['thr'], fontsize=7, color='#444444')
    ax.axvspan(0.058, 0.060, color='#7d4fa0', alpha=0.6, lw=0); ax.text(0.064, 2e-6, t['an'], fontsize=7, color='#7d4fa0')
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_ylim(1e-7, 1e2); ax.set_xlim(0.01, 1)
    ax.set_xlabel(t['bx']); ax.set_ylabel(t['by']); ax.set_title(t['b'], fontsize=8.5, loc='left')
    ax.legend(frameon=False, fontsize=7, loc='lower right')
    fig.tight_layout(); fig.savefig(f'../fig1_{lang}.pdf'); fig.savefig(f'../fig1_{lang}.png', dpi=150); plt.close(fig)
print('sekil tamam')
