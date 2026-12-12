"""Şekil / figure (EN, TR)."""
import numpy as np, json, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from tensor import omgw, R95, NS, SNS, omega_log, eps_from_ns, fcmb
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
eps = eps_from_ns(NS); wl = omega_log(1.5, eps); A = 8.0e-3; phi = 0.7
T = {'en': dict(r='tensor-to-scalar ratio $r$', nt='tensor tilt $n_t$', inf='single-field inflation, $n_t=-r/8$', sp='spectator channel, $n_t=n_s-1$',
                ex='excluded ($r>0.034$)', lb='LiteBIRD $\\delta r$', f='frequency $f$ [Hz]', y='$\\Omega_{\\rm GW}^{\\rm spect}/\\Omega_{\\rm GW}^{\\rm infl}$ ($r=0.034$)'),
     'tr': dict(r='tensör-skaler oranı $r$', nt='tensör eğimi $n_t$', inf='tek alanlı şişme, $n_t=-r/8$', sp='seyirci kanalı, $n_t=n_s-1$',
                ex='dışlanmış ($r>0.034$)', lb='LiteBIRD $\\delta r$', f='frekans $f$ [Hz]', y='$\\Omega_{\\rm GW}^{\\rm seyirci}/\\Omega_{\\rm GW}^{\\rm şişme}$ ($r=0.034$)')}
for lang, t in T.items():
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0))
    r = np.logspace(-4, -1, 200)
    ax[0].semilogx(r, -r / 8, color='#2a6fdb', lw=1.6, label=t['inf'])
    ax[0].fill_between(r, NS - 1 - SNS, NS - 1 + SNS, color='#d9534f', alpha=0.3, lw=0)
    ax[0].plot(r, np.full_like(r, NS - 1), color='#d9534f', lw=1.6, label=t['sp'])
    ax[0].axvspan(R95, 0.1, color='0.9', zorder=0); ax[0].text(0.036, -0.005, t['ex'], fontsize=6.5, rotation=90, color='0.4')
    ax[0].axvline(1e-3, color='0.5', ls=':', lw=1); ax[0].text(1.1e-3, -0.044, t['lb'], fontsize=7, color='0.4')
    ax[0].set_ylim(-0.046, 0.003); ax[0].set_xlabel(t['r']); ax[0].set_ylabel(t['nt']); ax[0].legend(frameon=False, fontsize=7, loc='center left')
    f = np.logspace(-18, 1, 2000)
    rat = omgw(f, R95, NS - 1) / omgw(f, R95, -R95 / 8) * (1 + A * np.cos(wl * np.log(f / fcmb) + phi))
    ax[1].semilogx(f, rat, color='#d9534f', lw=1.2)
    for x, lab in ((3e-9, 'PTA'), (1e-3, 'LISA'), (0.1, 'DECIGO')): ax[1].axvline(x, color='0.6', lw=0.7, ls='--'); ax[1].text(x * 1.3, 1.0, lab, fontsize=6.5, color='0.4')
    ax[1].set_xlabel(t['f']); ax[1].set_ylabel(t['y'])
    fig.tight_layout(); fig.savefig(f'fig1_{lang}.pdf'); plt.close(fig)
