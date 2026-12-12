"""Şekiller / figures (EN, TR)."""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
O = json.load(open('ozet24.json'))
T = {'en': dict(x='$\\delta=G_{\\rm early}/G_0-1$', y='$\\Delta\\chi^2$ relative to $\\delta=0$', t1='BBN only ($Y_p$ + D/H)', t2='before recombination ($z>300$)',
                l=['Pantheon+, $\\omega_c$ prior', 'DES-SN5YR, $\\omega_c$ prior', 'Pantheon+, no $\\omega_c$ prior', 'Pantheon+ + SH0ES'],
                qx='$\\log_{10}a$', qy='$\\log_{10}Q$, $Q=(H t_P)^2$', ev=['Planck time', 'BBN', 'recombination', 'today', 'de Sitter future']),
     'tr': dict(x='$\\delta=G_{\\rm erken}/G_0-1$', y="$\\delta=0$'a göre $\\Delta\\chi^2$", t1='yalnızca BBN ($Y_p$ + D/H)', t2='yeniden birleşmeden önce ($z>300$)',
                l=['Pantheon+, $\\omega_c$ önceliği', 'DES-SN5YR, $\\omega_c$ önceliği', 'Pantheon+, $\\omega_c$ önceliği yok', 'Pantheon+ + SH0ES'],
                qx='$\\log_{10}a$', qy='$\\log_{10}Q$, $Q=(H t_P)^2$', ev=['Planck zamanı', 'BBN', 'yeniden birleşme', 'bugün', 'de Sitter geleceği'])}
for lang, t in T.items():
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 3.0))
    o = O['pp_bbn']; a1.plot(o['grid'], o['chi2'], 'o-', color='#2a6fdb', ms=3, lw=1.5); a1.axhline(0, color='0.6', lw=0.6)
    a1.axhline(4, color='0.4', ls=':', lw=1); a1.set_title(t['t1'], fontsize=9); a1.set_xlabel(t['x']); a1.set_ylabel(t['y']); a1.set_ylim(-2, 12)
    for k, c, ls, lab in zip(['pp_erken', 'des_erken', 'pp_erken_noomc', 'pp_erken_shoes'], ['#2a6fdb', '#d9534f', '#999999', '#7b4fc9'], ['-', '-', '--', '-'], t['l']):
        o = O[k]; a2.plot(o['grid'], o['chi2'], ls, color=c, marker='o', ms=3, lw=1.5, label=lab)
    a2.axhline(0, color='0.6', lw=0.6); a2.set_title(t['t2'], fontsize=9); a2.set_xlabel(t['x']); a2.set_ylim(-30, 40)
    a2.legend(frameon=False, fontsize=6.5, loc='upper left')
    fig.tight_layout(); fig.savefig(f'fig1_{lang}.pdf'); plt.close(fig)
    fig, ax = plt.subplots(figsize=(6.0, 2.8)); Q = O['Q']
    ax.plot(np.array(Q['lna']) / np.log(10), Q['log10Q'], color='k', lw=1.6)
    ev = [(-31.5, 0), (np.log10(1 / 4e9), None), (np.log10(1 / 1090), None), (0, Q['today']), (3.5, Q['future'])]
    la = np.array(Q['lna']) / np.log(10); lq = np.array(Q['log10Q'])
    for (x, y), lab in zip(ev, t['ev']):
        y = np.interp(x, la, lq) if y is None else y
        ax.plot(x, y, 'o', color='#d9534f', ms=5); ax.annotate(lab, (x, y), xytext=(-4, -12) if lab in ('today', 'bugün') else ((2, -12) if lab in ('de Sitter future', 'de Sitter geleceği') else (4, 6)), textcoords='offset points', fontsize=7.5, ha='right' if lab in ('today', 'bugün') else 'left')
    ax.set_xlabel(t['qx']); ax.set_ylabel(t['qy']); ax.set_xlim(-33, 9.5); ax.set_ylim(-132, 8)
    fig.tight_layout(); fig.savefig(f'fig2_{lang}.pdf'); plt.close(fig)
