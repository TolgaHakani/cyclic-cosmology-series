"""Konformal diyagram: önceki evren, geçiş yüzeyi, gözlemcinin geçmiş ışık konisi ve ortak nedensel geçmiş.
Conformal diagram: previous aeon, crossover surface, observer's past light cone and common causal past.
Units: comoving Gly = conformal time (c=1). LCDM-like aeons: eta0 = 46.2, eta_inf = 62.9 (Paper 11)."""
import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
ETA0, ETAINF = 46.2, 62.9
plt.rcParams.update({'font.size': 8.5})
T = {'en': dict(prev='previous aeon', ours='our aeon', cross='crossover surface (conformal boundary)', bang='previous big bang',
                obs='observer today', cone='past light cone', common='common causal past of A and B', cells='late-time causal cells',
                x='comoving distance [Gly]', y='conformal time [Gly]'),
     'tr': dict(prev='önceki evren', ours='bizim evren', cross='geçiş yüzeyi (konformal sınır)', bang='önceki Büyük Patlama',
                obs='bugünkü gözlemci', cone='geçmiş ışık konisi', common='A ve B\'nin ortak nedensel geçmişi', cells='geç dönem nedensel hücreleri',
                x='eş-hareketli uzaklık [Gly]', y='konformal zaman [Gly]')}
for lang, t in T.items():
    fig, ax = plt.subplots(figsize=(6.4, 4.6))
    ax.axhspan(-ETAINF, 0, color='#eef2fb', zorder=0); ax.axhline(0, color='k', lw=1.4); ax.axhline(-ETAINF, color='0.4', lw=1, ls='--')
    ax.text(-95, -6, t['prev'], fontsize=8, color='0.3'); ax.text(-95, 4, t['ours'], fontsize=8, color='0.3')
    ax.text(-27, 1.5, t['cross'], fontsize=7); ax.text(52, -ETAINF + 1.5, t['bang'], fontsize=7, color='0.35')
    ax.plot([0], [ETA0], 'ko', ms=4); ax.text(2, ETA0 + 1, t['obs'], fontsize=7.5)
    ax.plot([-ETA0, 0, ETA0], [0, ETA0, 0], color='#d9534f', lw=1.4); ax.text(-30, 26, t['cone'], fontsize=7.5, color='#a33', rotation=45)
    for x, lab in ((-ETA0, 'A'), (ETA0, 'B')):
        ax.plot([x - ETAINF, x, x + ETAINF], [-ETAINF, 0, -ETAINF], color='#2a6fdb', lw=1)
        ax.plot([x], [0], 'o', color='#2a6fdb', ms=4); ax.text(x - 2, 2.5, lab, fontsize=9, color='#2a6fdb')
    xc = np.array([-ETA0 + ETAINF, 0, ETA0 - ETAINF]); yc = np.array([-ETAINF, ETA0 - ETAINF, -ETAINF])
    ax.fill(xc, yc, color='#2a6fdb', alpha=0.25); ax.annotate(t['common'], xy=(5, -50), xytext=(22, -40), fontsize=7, color='#225', arrowprops=dict(arrowstyle='->', color='#225', lw=0.7))
    for xx in np.arange(-90, 91, 10):
        ax.plot([xx - 2, xx, xx + 2], [-4, 0, -4], color='0.5', lw=0.6)
    ax.text(48, -9, t['cells'], fontsize=7, color='0.35')
    ax.set_xlim(-100, 100); ax.set_ylim(-ETAINF - 5, ETA0 + 8); ax.set_xlabel(t['x']); ax.set_ylabel(t['y'])
    for s in ('top', 'right'): ax.spines[s].set_visible(False)
    fig.tight_layout(); fig.savefig(f'fig1_{lang}.pdf'); plt.close(fig)
