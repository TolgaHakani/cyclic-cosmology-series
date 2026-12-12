"""Şekiller / figures (EN, TR)."""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
A = json.load(open('analiz.json')); C = {'pp': '#2a6fdb', 'des': '#d9534f'}
R = {}
for tag in ('1', '2'):
    for ds, s, o, a in np.load('zincir_%s.npy' % tag, allow_pickle=True): R.setdefault(ds, []).append(o[len(o) // 3:, 3])
T = {'en': dict(w='$w$ (constant)', d='posterior density', ph='phantom: big-rip branch', nph='$w>-1$: no rip',
                tr='time from today to the rip, if phantom [Gyr]', fr='fraction of phantom samples',
                sc='$H\\,t_P$ at which classical expansion ends', 
                lab=['mode freezing ($H=1/t_P$)', 'horizon entropy $S=\\pi$', 'freezing–reaction hypothesis',
                     'LQC, $\\gamma=0.2375$', 'LQC, $\\gamma=0.274$', 'conformal anomaly, SM',
                     'conformal anomaly, SM + 3 $\\nu_R$', 'conformal anomaly, 2$\\times$SM']),
     'tr': dict(w='$w$ (sabit)', d='sonsal yoğunluk', ph='fantom: büyük yırtılma kolu', nph='$w>-1$: yırtılma yok',
                tr='fantomsa bugünden yırtılmaya süre [milyar yıl]', fr='fantom örneklerin kesri',
                sc='klasik genişlemenin bittiği $H\\,t_P$',
                lab=['mod donması ($H=1/t_P$)', 'ufuk entropisi $S=\\pi$', 'donma–tepki hipotezi',
                     'DKK, $\\gamma=0.2375$', 'DKK, $\\gamma=0.274$', 'konformal anomali, SM',
                     'konformal anomali, SM + 3 $\\nu_R$', 'konformal anomali, 2$\\times$SM'])}
keys = ['freeze', 'entropy_pi', 'hypothesis', 'lqc_0.2375', 'lqc_0.274', 'anom_SM', 'anom_SM+3nuR', 'anom_SM_x2']
for lang, t in T.items():
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 3.0))
    bins = np.linspace(-1.09, -0.91, 46)
    a1.axvspan(-1.1, -1, color='#d9534f', alpha=0.08)
    for ds, lab in (('pp', 'Pantheon+'), ('des', 'DES-SN5YR')):
        w = np.concatenate(R[ds]); a1.hist(w, bins, density=True, histtype='step', lw=1.6, color=C[ds],
                                            label=lab)
    a1.axvline(-1, color='k', lw=0.8); a1.set_xlim(-1.09, -0.91); a1.set_xlabel(t['w']); a1.set_ylabel(t['d'])
    a1.text(-1.085, a1.get_ylim()[1] * 0.93, t['ph'], fontsize=7, color='#b03a35')
    a1.legend(frameon=False, fontsize=7, loc='upper right')
    for ds, lab in (('pp', 'Pantheon+'), ('des', 'DES-SN5YR')):
        q = np.load('trip_%s.npy' % ds)[:, 0]; q = q[np.isfinite(q)]
        a2.hist(q, np.logspace(2, 5, 40), weights=np.ones_like(q) / len(q), histtype='step', lw=1.6, color=C[ds], label=lab)
    a2.set_xscale('log'); a2.set_xlabel(t['tr']); a2.set_ylabel(t['fr']); a2.legend(frameon=False, fontsize=7)
    fig.tight_layout(); fig.savefig(f'fig1_{lang}.pdf'); plt.close(fig)
    fig, ax = plt.subplots(figsize=(6.0, 2.9)); S = A['scales']
    cols = ['k', 'k', '#2a6fdb', '#5bb3a2', '#5bb3a2', '#7b4fc9', '#7b4fc9', '#7b4fc9']
    for i, k in enumerate(keys): ax.plot(S[k], i, 'o', color=cols[i], ms=6)
    ax.axvspan(min(S[k] for k in keys), max(S[k] for k in keys), color='0.9', zorder=0)
    ax.set_yticks(range(len(keys))); ax.set_yticklabels(t['lab'], fontsize=8); ax.invert_yaxis()
    ax.set_xlim(0.5, 1.5); ax.set_xlabel(t['sc']); ax.axvline(1, color='#d9534f', ls=':', lw=1)
    fig.tight_layout(); fig.savefig(f'fig2_{lang}.pdf'); plt.close(fig)

# Şekil 3 / Figure 3: kuantum yönler / quantum aspects
from scipy.integrate import quad
Q = json.load(open('kuantum.json'))
TP = 5.391247e-44; x0 = 67.5 / 3.0856776e19 * np.sqrt(0.69) * TP
def logN(lx, k):
    p = 3 * (1 + 2 / k); g = lambda u: np.log(2 / k) + p * (u - np.log(x0)) - np.pi * np.exp(-2 * u)
    m = max(g(u) for u in np.linspace(lx - 6, lx, 300))
    return (m + np.log(quad(lambda u: np.exp(g(u) - m), lx - 8, lx, limit=300)[0])) / np.log(10)
T3 = {'en': dict(x='$H\\,t_P$', y1='$\\log_{10}$ expected premature freezings', y2='frozen tensor power $P_h$', nl='non-linear ($P_h=1$)', one='one bubble'),
      'tr': dict(x='$H\\,t_P$', y1='$\\log_{10}$ beklenen erken donma sayısı', y2='donmuş tensör gücü $P_h$', nl='doğrusal olmayan ($P_h=1$)', one='bir kabarcık')}
WC = {-1.02: '#9ab7ec', -1.05: '#2a6fdb', -1.2: '#7b4fc9', -1.5: '#d9534f'}
xs = np.logspace(-2.2, 0, 60)
curves = {w: [logN(np.log(x), 3 * abs(1 + w)) for x in xs] for w in WC}
for lang, t in T3.items():
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 3.0))
    for w, c in WC.items(): a1.plot(xs, curves[w], color=c, lw=1.6, label='$w=%.2f$' % w)
    a1.axhline(0, color='0.4', ls=':', lw=1)
    a1.set_xscale('log'); a1.set_ylim(-1000, 3000); a1.set_xlabel(t['x']); a1.set_ylabel(t['y1']); a1.legend(frameon=False, fontsize=7)
    xx = np.logspace(-2.2, 0, 200); a2.loglog(xx, 16 / np.pi * xx**2, color='k', lw=1.6)
    a2.axhline(1, color='#d9534f', ls=':', lw=1); a2.text(0.0075, 1.4, t['nl'], fontsize=7, color='#d9534f')
    for r in Q['rows']:
        if r['w'] in WC: a2.plot(r['x_star'], r['Ph_star'], 'o', color=WC[r['w']], ms=5)
    a2.set_xlabel(t['x']); a2.set_ylabel(t['y2'])
    fig.tight_layout(); fig.savefig(f'fig3_{lang}.pdf'); plt.close(fig)
