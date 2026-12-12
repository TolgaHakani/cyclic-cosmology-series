"""Şekiller / figures (EN, TR)."""
import numpy as np, json, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from alan import reconstruct
from buyume import predict, RSD, S8_KIDS
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
C = ['#2a6fdb', '#d9534f', '#3a9d5d', '#555555']
TH6 = (0.6705, 0.02229, 0.1151, 0.6, 2.0, 0.7)
rec = [reconstruct(TH6, d) for d in (0.0, 0.03)]
L = np.load('lcdm_fit.npy', allow_pickle=True).item()['pp'][0]
zg = np.linspace(0.02, 1.8, 60)
lc = predict(tuple(L) + (0.0, 1.0, 0.0), zg)['fs8']
C_ = np.load('chains.npy', allow_pickle=True)
S = np.vstack([r[2][35000:, :6] for r in C_ if r[0] == 'pp']); S = S[np.random.default_rng(9).choice(len(S), 200, replace=False)]
band = np.array([predict(tuple(s), zg)['fs8'] for s in S]); lo, md, hi = np.percentile(band, [16, 50, 84], axis=0)
R = np.load('postg_pp.npy'); s8L = json.load(open('posterior_g.json'))['pp']['lcdm']['s8']
T = {'en': dict(phi='field $\\phi-\\phi_0$ [$M_{\\rm P}$]', V='$V/(3M_{\\rm P}^2H_0^2)$', d0='$\\delta=0$ (exact model)', d1='$\\delta=0.03$ (smoothed)',
                z='redshift $z$', w='$w$', fs='$f\\sigma_8(z)$', lc='$\\Lambda$CDM (same data)', mod='log-periodic, 68% posterior', dat='SDSS RSD',
                eps='$\\varepsilon$', r='$\\sigma_8/\\sigma_8^{\\Lambda{\\rm CDM}}-1$', fit='$-0.27\\,\\varepsilon$'),
     'tr': dict(phi='alan $\\phi-\\phi_0$ [$M_{\\rm P}$]', V='$V/(3M_{\\rm P}^2H_0^2)$', d0='$\\delta=0$ (tam model)', d1='$\\delta=0.03$ (yumuşatılmış)',
                z='kırmızıya kayma $z$', w='$w$', fs='$f\\sigma_8(z)$', lc='$\\Lambda$CDM (aynı veri)', mod='log-periyodik, %68 sonsal', dat='SDSS RSD',
                eps='$\\varepsilon$', r='$\\sigma_8/\\sigma_8^{\\Lambda{\\rm CDM}}-1$', fit='$-0.27\\,\\varepsilon$')}
for lang, t in T.items():
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9))
    for (x, phi, Vp, w, O), c, lab, ls in zip(rec, C[:2], (t['d0'], t['d1']), ('-', '--')):
        m = (x > -np.log(6)) & (x < 3.0)
        ax[0].semilogy(phi[m], Vp[m], ls, color=c, lw=1.5, label=lab)
        ax[1].plot(np.exp(-x[m]) - 1, w[m], ls, color=c, lw=1.5)
    ax[0].set_xlabel(t['phi']); ax[0].set_ylabel(t['V']); ax[0].legend(frameon=False, fontsize=7.5)
    ax[1].set_xlabel(t['z']); ax[1].set_ylabel(t['w']); ax[1].axhline(-1, color='0.6', lw=0.8); ax[1].invert_xaxis()
    fig.tight_layout(); fig.savefig(f'fig1_{lang}.pdf'); plt.close(fig)
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9))
    ax[0].plot(zg, lc, color=C[3], lw=1.4, label=t['lc'])
    ax[0].fill_between(zg, lo, hi, color=C[1], alpha=0.3, lw=0); ax[0].plot(zg, md, color=C[1], lw=1.4, label=t['mod'])
    ax[0].errorbar(RSD[:, 0], RSD[:, 1], RSD[:, 2], fmt='o', color=C[0], ms=4, capsize=2, label=t['dat'])
    ax[0].set_xlabel(t['z']); ax[0].set_ylabel(t['fs']); ax[0].legend(frameon=False, fontsize=7)
    ax[1].plot(R[:, -1], R[:, 0] / s8L - 1, '.', color=C[0], ms=2, alpha=0.4)
    e = np.linspace(0, R[:, -1].max(), 10); ax[1].plot(e, -0.27 * e, 'k--', lw=1, label=t['fit'])
    ax[1].set_xlabel(t['eps']); ax[1].set_ylabel(t['r']); ax[1].legend(frameon=False, fontsize=7.5)
    fig.tight_layout(); fig.savefig(f'fig2_{lang}.pdf'); plt.close(fig)
