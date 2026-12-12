"""Şekil / figure (EN, TR)."""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.interpolate import interp1d
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
O = json.load(open('ozet.json'))
T = {'en': dict(x='$\\sum m_{\\nu,{\\rm eff}}$ [eV]', y='$\\chi^2-\\chi^2_{\\min}(\\Lambda{\\rm CDM})$', l='$\\Lambda$CDM', g='log-periodic',
                no='normal ordering', io='inverted', t={'pp': 'Pantheon+', 'des': 'DES-SN5YR'}),
     'tr': dict(x='$\\sum m_{\\nu,{\\rm etkin}}$ [eV]', y='$\\chi^2-\\chi^2_{\\min}(\\Lambda{\\rm CDM})$', l='$\\Lambda$CDM', g='log-periyodik',
                no='normal sıralama', io='ters', t={'pp': 'Pantheon+', 'des': 'DES-SN5YR'})}
for lang, t in T.items():
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0), sharey=True)
    for a, ds in zip(ax, ('pp', 'des')):
        ref = O[f'lcdm_{ds}']['chi2min']
        for m, c, lab in (('lcdm', '#2a6fdb', t['l']), ('log', '#d9534f', t['g'])):
            cv = np.array(O[f'{m}_{ds}']['curve']); f = interp1d(cv[:, 0], cv[:, 1], kind='cubic')
            s = np.linspace(cv[0, 0], cv[-1, 0], 200)
            a.plot(s, f(s) - ref, color=c, lw=1.6, label=lab); a.plot(cv[:, 0], cv[:, 1] - ref, 'o', color=c, ms=3)
        a.axvspan(0.059, 0.35, color='0.93', zorder=0); a.axvline(0.059, color='0.5', lw=0.8, ls='--'); a.axvline(0.10, color='0.5', lw=0.8, ls=':')
        a.text(0.065, 26, t['no'], fontsize=6.5, rotation=90, color='0.35'); a.text(0.105, 26, t['io'], fontsize=6.5, rotation=90, color='0.35')
        a.set_xlim(-0.62, 0.32); a.set_ylim(-11, 32); a.axhline(0, color='0.7', lw=0.6)
        a.set_xlabel(t['x']); a.set_title(t['t'][ds], fontsize=9)
    ax[0].set_ylabel(t['y']); ax[0].legend(frameon=False, fontsize=8, loc='upper center')
    fig.tight_layout(); fig.savefig(f'fig1_{lang}.pdf'); plt.close(fig)
