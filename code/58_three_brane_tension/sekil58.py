# -*- coding: utf-8 -*-
"""sekil58.py — Makale 58, Şekil 1 (TR/EN). Girdi yok; üsler kaynak58.py ve olcek58.py'deki formüllerden."""
# Methods:
# 1. Panel a: exponents (n, m) of V ∝ −s^(−n) t^(−m) in the four-dimensional Einstein frame for string-frame energy densities M_s^4 g^a v^b, n = (a+4)/2, m = −(3a+b)/2, and for the tension of a p-brane at disk order in the type I frame; the curve is the critical line n^2 + m^2/3 = 3.
# 2. Panel b: along the scaling solution of the edge family (n = 1.5168, m = 1.4503), change per k e-fold backwards of ln(H/M11), ln(H/m_CY), ln g_s^2 and ln(L/l11), plotted as log10 relative to the values at the exit of the CMB modes; L = 10 l11 at the exit (Paper 52).
import os, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "."
P = [((1, 3), "flux", "akı", (6, 0)), ((1, 1), "curvature", "eğrilik", (6, -3)), ((1, 2), "NS5 / p = 5", "NS5 / p = 5", (6, -3)), ((2, 2), "Scherk–Schwarz", "Scherk–Schwarz", (6, -3)), ((2, 0), r"$M_s^4$", r"$M_s^4$", (6, -3)),
     ((0, 3), "p = 9", "p = 9", (7, 7)), ((0.5, 2.5), "p = 7", "p = 7", (-8, -9))]
L = {"en": dict(ta="The edge potential sits on the critical line", tb="Backwards, every scale ratio improves", xa=r"exponent $n$ of the Calabi–Yau volume $s$", ya=r"exponent $m$ of $t$", crit=r"critical line $\epsilon=3$", tgt="edge potential\n= three-brane tension\n(disk order, p = 3)",
                xb=r"$k$ e-folds before the exit of the CMB modes", yb=r"$\log_{10}$ (value / value at the exit)", l=[r"$H/M_{11}$", r"$H/m_{\rm CY}$", r"string coupling $g_s^2$", r"interval $L/\ell_{11}$"], one=r"$L=\ell_{11}$", i=0),
     "tr": dict(ta="Kenar potansiyeli kritik çizginin üstündedir", tb="Geriye doğru bütün ölçek oranları iyileşir", xa=r"Calabi–Yau hacmi $s$'nin üssü $n$", ya=r"$t$'nin üssü $m$", crit=r"kritik çizgi $\epsilon=3$", tgt="kenar potansiyeli\n= üç-zar gerilimi\n(disk mertebesi, p = 3)",
                xb=r"SKA kiplerinin çıkışından önceki $k$-e-kat", yb=r"$\log_{10}$ (değer / çıkıştaki değer)", l=[r"$H/M_{11}$", r"$H/m_{\rm CY}$", r"sicim bağlaşımı $g_s^2$", r"aralık $L/\ell_{11}$"], one=r"$L=\ell_{11}$", i=1)}
plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 8.5, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 7, "legend.frameon": False,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left", "savefig.dpi": 300})
n_, m_ = 1.5168, 1.4503; eps = n_*n_ + m_*m_/3; ds = 2*n_/(eps - 1); dt = (2*m_/3)/(eps - 1); dH = -eps/(eps - 1); dL = dt - ds/3; dM = -0.5*(2*ds/3 + dt)
for lang, t in L.items():
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.1), gridspec_kw=dict(wspace=0.36))
    a = ax[0]; th = np.linspace(0, np.pi/2, 200); a.plot(np.sqrt(3)*np.cos(th), 3*np.sin(th), color="0.55", lw=1.0, ls="--", label=t["crit"]); a.legend(loc="lower left", handlelength=2.2)
    for (x, y), en, tr, off in P:
        a.plot([x], [y], "o", ms=4.5, color="#8fa9c4", mec="#1f4e79", mew=0.6); a.annotate((en, tr)[t["i"]], (x, y), xytext=off, textcoords="offset points", fontsize=7, color="0.25", va="center")
    a.plot([1.5], [1.5], "*", ms=12, color="#c0504d", mec="white", mew=0.5, zorder=5); a.annotate(t["tgt"], (1.5, 1.5), xytext=(10, 2), textcoords="offset points", fontsize=7, color="#c0504d", va="center")
    a.set_xlim(-0.15, 2.75); a.set_ylim(-0.25, 3.35); a.set_xlabel(t["xa"]); a.set_ylabel(t["ya"]); a.set_title(t["ta"])
    b = ax[1]; N = np.linspace(0, 300, 301); cols = ["#1f4e79", "#4f9d69", "#c0504d", "#9a6a00"]
    for d, lab, c in zip((dH - dM, dH - dM + ds/6, 3*dL, dL), t["l"], cols):
        y = d*N/np.log(10) + (1.0 if c == "#9a6a00" else 0.0); b.plot(N, y, color=c, lw=1.4)
    b.axhline(0, color="0.4", lw=0.6, ls=":"); N1 = np.log(10)/(-dL); b.plot([N1], [0], "o", ms=4, color="#9a6a00"); b.annotate(t["one"], (N1, 0), xytext=(-4, -13), textcoords="offset points", fontsize=7, color="#9a6a00", ha="right")
    b.text(150, (dH - dM)*150/np.log(10) - 9, t["l"][0], color=cols[0], fontsize=7.5, ha="right"); b.text(215, (dH - dM + ds/6)*215/np.log(10) + 6, t["l"][1], color=cols[1], fontsize=7.5, ha="left")
    b.text(300, 3*dL*300/np.log(10) - 7.5, t["l"][2], color=cols[2], fontsize=7.5, ha="right"); b.text(120, 4.5, t["l"][3] + (" (10 at the exit)" if lang == "en" else " (çıkışta 10)"), color=cols[3], fontsize=7.5, ha="left")
    b.set_xlim(0, 305); b.set_ylim(-105, 12); b.set_xlabel(t["xb"]); b.set_ylabel(t["yb"]); b.set_title(t["tb"])
    for axx, let in ((a, "a"), (b, "b")): axx.text(-0.2, 1.05, let, transform=axx.transAxes, fontweight="bold", fontsize=10)
    fig.savefig(os.path.join(here, f"fig1_{lang}.png"), bbox_inches="tight"); plt.close(fig)
print(N1)
