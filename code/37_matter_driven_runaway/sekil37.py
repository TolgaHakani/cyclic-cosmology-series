"""Şekil / figure (EN, TR) — Makale 37."""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
plt.rcParams.update({'font.size': 8.5, 'axes.spines.top': False, 'axes.spines.right': False})
D = json.load(open('test3.json'))
Om, Or, OL = 0.31, 9.1e-5, 0.69
alpha = lambda p: np.tanh(p/np.sqrt(6))/np.sqrt(3)
def rhs(N, y):
    p, dp = y; rm, rr = 3*Om*np.exp(-3*N), 3*Or*np.exp(-4*N)
    H2 = (rm + rr + 3*OL)/(3 - dp**2/2); eps = (rm + 4/3*rr + H2*dp**2)/(2*H2)
    return [dp, -(3 - eps)*dp - rm/H2*alpha(p)]
z = np.geomspace(1e-2, 1e9, 600)
T = {'en': dict(z='redshift $z$', w='$w=e^{-kL}$', a='(a) matter drives the branes apart', cas='Cassini', mes='MESSENGER ($|\\phi\'|=0.26$)',
                b='(b) gravity was stronger in the past', g='$G(z)/G_0-1$', bbn='BBN 95% bound (Paper 24)',
                c='(c) no room for a dark-energy roll', wd='$w$ today', t='e-folds to $w=0$', de='dark-energy era',
                d='(d) no thin shell', r='Compton length / size'),
     'tr': dict(z='kırmızıya kayma $z$', w='$w=e^{-kL}$', a='(a) madde braneleri ayırır', cas='Cassini', mes='MESSENGER ($|\\phi\'|=0.26$)',
                b='(b) kütle çekimi geçmişte daha güçlüydü', g='$G(z)/G_0-1$', bbn='BBN %95 sınırı (Makale 24)',
                c='(c) karanlık enerji yuvarlanmasına yer yok', wd='bugünkü $w$', t='$w=0$ sınırına e-katlanma', de='karanlık enerji çağı',
                d='(d) ince kabuk oluşmaz', r='Compton boyu / nesne boyu')}
cols = {1.44: '#2a6fdb', 1.56: '#5bb3a2', 2.0: '#e0a030', 2.77: '#d9534f'}
sols = {}
for q in cols:
    wf = (q - 1)/(q + 1); sols[q] = solve_ivp(rhs, [np.log(1e-12), 0], [np.sqrt(6)*np.arctanh(wf), 0.0], rtol=1e-10, atol=1e-13, dense_output=True)
for lang, t in T.items():
    fig, ax = plt.subplots(2, 2, figsize=(7.4, 5.6)); (a1, a2), (a3, a4) = ax
    for q, col in cols.items():
        w = np.tanh(sols[q].sol(-np.log1p(z))[0]/np.sqrt(6))
        a1.loglog(1 + z, w, color=col, lw=1.4, label=f'$q={q}$'); a2.semilogx(1 + z, 1/(1 - w**2) - 1, color=col, lw=1.4, label=f'$q={q}$')
    a1.axhline(0.0061, color='#d9534f', ls='--', lw=0.9); a1.text(3e5, 0.0075, t['cas'], fontsize=7, color='#d9534f')
    a1.axhline(0.0027, color='#7b4fc9', ls=':', lw=0.9); a1.text(3e5, 0.0015, t['mes'], fontsize=7, color='#7b4fc9')
    a1.set_xlabel('$1+$' + t['z']); a1.set_ylabel(t['w']); a1.set_title(t['a'], fontsize=8.5, loc='left'); a1.legend(frameon=False, fontsize=6.5, loc='lower right'); a1.set_ylim(1e-5, 1)
    a2.axhline(0.054, color='0.3', ls='--', lw=0.9); a2.text(3e4, 0.06, t['bbn'], fontsize=7)
    a2.axvline(1101, color='0.6', ls=':', lw=0.8); a2.set_xlabel('$1+$' + t['z']); a2.set_ylabel(t['g']); a2.set_title(t['b'], fontsize=8.5, loc='left'); a2.set_ylim(-0.005, 0.32)
    wv = np.geomspace(1e-3, 0.0061, 100)
    for v, ls in ((0.1, '-'), (0.25, '--')):
        a3.loglog(wv, np.sqrt(6)*np.arctanh(wv)/v, ls, color='#2a6fdb', lw=1.3, label=f'$|\\phi\'|={v}$')
    a3.axhline(1, color='0.4', ls=':', lw=0.9); a3.text(1.1e-3, 1.15, t['de'], fontsize=7)
    a3.set_xlabel(t['wd']); a3.set_ylabel(t['t']); a3.set_title(t['c'], fontsize=8.5, loc='left'); a3.legend(frameon=False, fontsize=6.5, loc='lower right')
    A = json.load(open('test3.json'))['ince_kabuk']
    lab = {'en': ['Sun', 'Earth', 'Solar System', 'Milky Way'], 'tr': ['Güneş', 'Dünya', 'Güneş Sist.', 'Samanyolu']}[lang]
    a4.bar(range(4), [x['oran'] for x in A], color='#e0a030'); a4.set_yscale('log'); a4.axhline(1, color='0.3', lw=0.9)
    a4.set_xticks(range(4)); a4.set_xticklabels(lab, fontsize=7); a4.set_ylabel(t['r']); a4.set_title(t['d'], fontsize=8.5, loc='left')
    fig.tight_layout(); fig.savefig(f'fig1_{lang}.pdf'); plt.close(fig)
