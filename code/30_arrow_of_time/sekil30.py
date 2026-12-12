"""Şekil / figure (EN, TR)."""
import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
import zamanok as Z
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
T = {'en': dict(x='temperature $T$ [GeV]', y1='$\\log_{10}|\\ln D|$ (collective decoherence)', th='decoherence threshold $|\\ln D|=1$',
                y2='per horizon cell', np='particles per cell', gh='$\\Gamma/H$ (thermalisation)', bw='Bohm window', e='$\\varepsilon$(1 TeV)'),
     'tr': dict(x='sıcaklık $T$ [GeV]', y1='$\\log_{10}|\\ln D|$ (kolektif dekoherans)', th='dekoherans eşiği $|\\ln D|=1$',
                y2='ufuk hücresi başına', np='hücre başına parçacık', gh='$\\Gamma/H$ (termalleşme)', bw='Bohm penceresi', e='$\\varepsilon$(1 TeV)')}
Ts = np.logspace(np.log10(Z.TP), 3, 400)
cols = ['#2a6fdb', '#5bb3a2', '#e0a030', '#d9534f']
for lang, t in T.items():
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 3.0))
    for c, e1 in zip(cols, (1e-2, 1e-6, 1e-10, 1e-16)):
        v = np.array([Z.ncell(x)*Z.eps(x, e1)**2 for x in Ts])
        a1.semilogx(Ts, np.log10(v), color=c, lw=1.5, label=f"{t['e']}$=10^{{{int(np.log10(e1))}}}$")
    a1.axhline(0, color='0.4', ls=':', lw=1); a1.text(3e12, 3, t['th'], fontsize=7, color='0.3')
    a1.set_xlabel(t['x']); a1.set_ylabel(t['y1']); a1.invert_xaxis(); a1.legend(frameon=False, fontsize=6.5, loc='upper right')
    T2 = np.logspace(np.log10(Z.TP), 13, 300)
    npc = np.array([106.75*1.2020569/np.pi**2*(x/Z.H(x))**3 for x in T2])
    gh = np.array([Z.alpha_s(x)**2*x/Z.H(x) for x in T2])
    a2.axvspan(Z.out['termallesme']['T'], Z.TP, color='#7b4fc9', alpha=0.10)
    a2.text(3e17, 3e9, t['bw'], fontsize=7, color='#5a3a9a')
    a2.loglog(T2, npc, color='#2a6fdb', lw=1.5, label=t['np']); a2.loglog(T2, gh, color='#d9534f', lw=1.5, label=t['gh'])
    a2.axhline(1, color='0.4', ls=':', lw=1)
    a2.set_xlabel(t['x']); a2.set_ylabel(t['y2']); a2.invert_xaxis(); a2.legend(frameon=False, fontsize=7, loc='lower left')
    fig.tight_layout(); fig.savefig(f'fig1_{lang}.pdf'); plt.close(fig)
