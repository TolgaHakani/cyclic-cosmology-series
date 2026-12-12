"""Şekil / figure (EN, TR)."""
import numpy as np, json, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
r = np.load('scan_h.npy'); P = json.load(open('posterior_g.json')); Hj = json.load(open('hubble.json'))
C = {1.0: '#2a6fdb', 2.0: '#3a9d5d', 3.87: '#d9534f', 8.0: '#7a5cc4'}
q = P['pp']['post']['H0']; qd = P['des']['post']['H0']
pts = [('SH0ES', 73.18, 0.88, '#555555'), ('CCHP (TRGB)', 70.39, 1.94, '#555555'),
       ('$\\Lambda$CDM', Hj['lcdm_H0'][0], Hj['lcdm_H0'][1], '#2a6fdb'),
       ('LP, Pantheon+', q[1], (q[2] - q[0]) / 2, '#d9534f'), ('LP, DES-SN5YR', qd[1], (qd[2] - qd[0]) / 2, '#d9534f')]
T = {'en': dict(e='oscillation amplitude $\\varepsilon$', d='$\\Delta H_0$ at fixed $\\omega_b,\\omega_c,\\theta_*$ [km/s/Mpc]',
                fit='$-15.5\\,\\varepsilon$ (phase average)', h='$H_0$ [km/s/Mpc]', same='late-time data of this series'),
     'tr': dict(e='salınım genliği $\\varepsilon$', d='sabit $\\omega_b,\\omega_c,\\theta_*$\'da $\\Delta H_0$ [km/s/Mpc]',
                fit='$-15.5\\,\\varepsilon$ (faz ortalaması)', h='$H_0$ [km/s/Mpc]', same='bu dizinin geç zaman verisi')}
for lang, t in T.items():
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0), gridspec_kw=dict(width_ratios=[1.1, 1]))
    for om, c in C.items():
        m = r[:, 1] == om; ax[0].plot(r[m, 0] + 0.006 * (list(C).index(om) - 1.5), r[m, 3], 'o', color=c, ms=3, label=f'$\\omega={om:g}$')
    e = np.linspace(0, 0.62, 10); ax[0].plot(e, -15.5 * e, 'k--', lw=1, label=t['fit']); ax[0].axhline(0, color='0.7', lw=0.8)
    ax[0].set_xlabel(t['e']); ax[0].set_ylabel(t['d']); ax[0].legend(frameon=False, fontsize=7, ncol=2)
    for i, (lab, v, s, c) in enumerate(pts):
        ax[1].errorbar(v, -i, xerr=s, fmt='o', color=c, ms=4, capsize=2)
        ax[1].text(v + s + 0.3 if i < 2 else v - s - 0.3, -i + 0.18, lab, fontsize=7.5, ha='left' if i < 2 else 'right')
    ax[1].set_yticks([]); ax[1].spines['left'].set_visible(False); ax[1].set_xlabel(t['h']); ax[1].set_xlim(63.5, 77)
    ax[1].axhspan(-4.5, -1.5, color='0.94', zorder=0); ax[1].text(63.7, -4.4, t['same'], fontsize=6.5, color='0.4')
    fig.tight_layout(); fig.savefig(f'fig1_{lang}.pdf'); plt.close(fig)
