"""Şekiller / figures for the first-light paper (EN and TR)."""
import numpy as np, json, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from ufuk import horizons, first_light, LCDM
from analiz import TH, withe
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
C = ['#2a6fdb', '#d9534f', '#3a9d5d', '#7a5cc4']
L = {'en': dict(chi='comoving distance $\\chi$ [Gly]', z='first-light redshift $1+z_{\\rm first}$', t='cosmic age at first light [Gyr]',
                lcdm='$\\Lambda$CDM', mod='log-periodic, $\\varepsilon=0.115$', ill='illustrative, $\\varepsilon=0.6,\\ \\omega=1$',
                eps='oscillation amplitude $\\varepsilon$', eh='event horizon today $\\chi_{\\rm EH}$ [Gly]', fit='$\\chi_{\\rm EH}^{\\Lambda}/(1-3\\varepsilon/4)$',
                halt='acceleration pauses ($\\varepsilon>2/3$)', fold='folding bound $4/3$', post='posterior 68%',
                ld='$\\ln\\Delta\\chi$ ($\\Delta\\chi=\\chi_{\\max}-\\chi$, Gly)', rat='$(1+z_{\\rm first})/(1+z_{\\rm first})_{\\rm leading}$',
                num='numerical', fo='first order in $\\varepsilon$', vis='visible today', mx='ultimate limit'),
     'tr': dict(chi='eş-hareketli uzaklık $\\chi$ [milyar ışık yılı]', z='ilk-ışık kırmızıya kayması $1+z_{\\rm ilk}$', t='ilk ışıkta evrenin yaşı [milyar yıl]',
                lcdm='$\\Lambda$CDM', mod='log-periyodik, $\\varepsilon=0.115$', ill='örnek, $\\varepsilon=0.6,\\ \\omega=1$',
                eps='salınım genliği $\\varepsilon$', eh='bugünkü olay ufku $\\chi_{\\rm OU}$ [milyar ışık yılı]', fit='$\\chi_{\\rm OU}^{\\Lambda}/(1-3\\varepsilon/4)$',
                halt='hızlanma duraklar ($\\varepsilon>2/3$)', fold='katlanma sınırı $4/3$', post='sonsal %68',
                ld='$\\ln\\Delta\\chi$ ($\\Delta\\chi=\\chi_{\\max}-\\chi$, milyar ışık yılı)', rat='$(1+z_{\\rm ilk})/(1+z_{\\rm ilk})_{\\rm öncü}$',
                num='sayısal', fo='$\\varepsilon$ cinsinden birinci mertebe', vis='bugün görünen', mx='nihai sınır')}
cases = [(LCDM, 'lcdm'), (TH, 'mod'), (withe(0.6, 1.0, 0.7), 'ill')]
data = []
for th, key in cases:
    H = horizons(th); ch = np.linspace(H['chi_vis'] + 1e-3, H['chi_max'] - 1e-3, 1500)
    z, t = first_light(th, ch); data.append((key, H, ch, z, t))
sc = np.load('scan.npy'); post = json.load(open('posterior.json'))
d6 = np.load('asym_eps0.6_om1.npy')
for lang, l in L.items():
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0))
    for i, (key, H, ch, z, t) in enumerate(data):
        ax[0].semilogy(ch, 1 + z, color=C[i], lw=1.6, label=l[key]); ax[1].semilogy(ch, t, color=C[i], lw=1.6)
        for a_ in ax: a_.axvline(H['chi_max'], color=C[i], lw=0.8, ls=':')
    for a_ in ax: a_.axvline(data[0][1]['chi_vis'], color='0.4', lw=0.8, ls='--'); a_.set_xlabel(l['chi'])
    ax[0].set_ylabel(l['z']); ax[1].set_ylabel(l['t']); ax[0].legend(frameon=False, fontsize=7.5)
    ax[0].text(data[0][1]['chi_vis'] + 0.4, 25, l['vis'], fontsize=7, color='0.35', rotation=90)
    fig.tight_layout(); fig.savefig(f'fig1_{lang}.pdf'); plt.close(fig)
    fig, ax = plt.subplots(figsize=(4.8, 3.2))
    e = np.linspace(0, 1.3, 200); eh0 = sc[0, 1]
    ax.semilogy(sc[:, 0], sc[:, 1], 'o', color=C[0], ms=4, label=l['eh'].split('[')[0].strip())
    ax.semilogy(e, eh0 / (1 - 0.75 * e), '--', color='0.3', lw=1, label=l['fit'])
    ax.axvspan(2/3, 4/3, color='0.92', zorder=0); ax.text(0.7, 300, l['halt'], fontsize=7, color='0.35')
    ax.axvline(4/3, color=C[1], lw=1); ax.text(1.345, 20, l['fold'], fontsize=7, color=C[1], rotation=90)
    p = post['pp']['eps']; ax.axvspan(p[1], p[3], color=C[2], alpha=0.25, zorder=0, label=l['post'])
    ax.set_xlabel(l['eps']); ax.set_ylabel(l['eh']); ax.set_xlim(0, 1.36); ax.legend(frameon=False, fontsize=7.5, loc='upper left')
    fig.tight_layout(); fig.savefig(f'fig2_{lang}.pdf'); plt.close(fig)
    fig, ax = plt.subplots(figsize=(4.8, 3.0)); m = np.isfinite(d6[:, 1])
    ax.plot(np.log(d6[m, 0]), (1 + d6[m, 1]) / (1 + d6[m, 2]), color=C[0], lw=1.6, label=l['num'])
    ax.plot(np.log(d6[m, 0]), (1 + d6[m, 3]) / (1 + d6[m, 2]), '--', color=C[1], lw=1.2, label=l['fo'])
    ax.axhline(1, color='0.6', lw=0.8); ax.set_xlabel(l['ld']); ax.set_ylabel(l['rat']); ax.set_ylim(0.87, 1.21); ax.legend(frameon=False, fontsize=7.5, loc='upper center', ncol=2)
    fig.tight_layout(); fig.savefig(f'fig3_{lang}.pdf'); plt.close(fig)
