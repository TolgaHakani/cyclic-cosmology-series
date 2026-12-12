"""Şekil / figure (EN, TR): Δχ² vs ΛCDM for log-periodic, ghost-free CPL and free CPL."""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
rows = json.load(open('ozet.json')); rc = json.load(open('ozet_cpl.json'))
cases = ['geo', 'geo+growth', 'geo+growth+CCHP', 'geo+growth+SH0ES']
def val(ds, m, cs):
    if m == 'log': return next(r['dchi2'] for r in rows if r['ds'] == ds and r['case'] == cs)
    return next(r['dchi2'] for r in rc if r['ds'] == ds and r['model'] == m and r['case'] == cs)
T = {'en': dict(lab=['expansion', '+ growth', '+ growth\n+ CCHP', '+ growth\n+ SH0ES'], y='$\\Delta\\chi^2$ relative to $\\Lambda$CDM',
                m=['log-periodic (ghost-free)', 'CPL, ghost-free', 'CPL, free (phantom crossing)'], aic='AIC break-even, 3 extra parameters'),
     'tr': dict(lab=['genişleme', '+ büyüme', '+ büyüme\n+ CCHP', '+ büyüme\n+ SH0ES'], y="$\\Lambda$CDM'ye göre $\\Delta\\chi^2$",
                m=['log-periyodik (hayaletsiz)', 'CPL, hayaletsiz', 'CPL, serbest (fantom geçişli)'], aic='AIC başabaş, 3 ek parametre')}
cols = ['#2a6fdb', '#8fb3ee', '#d9534f']
for lang, t in T.items():
    fig, axs = plt.subplots(1, 2, figsize=(7.4, 3.3), sharey=True); x = np.arange(len(cases)); w = 0.27
    for ax, (ds, title) in zip(axs, (('pp', 'Pantheon+'), ('des', 'DES-SN5YR'))):
        for i, m in enumerate(('log', 'cplgf', 'cpl')):
            ax.bar(x + (i - 1) * w, [val(ds, m, cs) for cs in cases], w * 0.9, color=cols[i], label=t['m'][i])
        ax.axhline(-6, color='0.3', ls='--', lw=1); ax.axhline(0, color='k', lw=0.8)
        ax.set_xticks(x); ax.set_xticklabels(t['lab'], fontsize=7.5); ax.set_title(title, fontsize=9)
    axs[0].set_ylabel(t['y']); axs[0].set_ylim(-14.5, 1.5)
    axs[0].legend(frameon=False, fontsize=7, loc='lower left')
    fig.tight_layout(); fig.savefig(f'fig1_{lang}.pdf'); plt.close(fig)
