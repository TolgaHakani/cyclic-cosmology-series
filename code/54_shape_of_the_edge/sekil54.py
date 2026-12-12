# -*- coding: utf-8 -*-
"""sekil54.py — Makale 54, Şekil 1 (TR/EN). Girdi: hacim54t_tablo.csv (aynı klasör)."""
# Methods:
# 1. Panel a: the plane of exponents (n, m) of V = -s^{-n} t^{-m}. Ellipse: epsilon = n^2 + m^2/3 = 3 (no-scale line; outside it a monomial superpotential gives V > 0). Line: n_s = 0.9682 from n_s - 1 = 2(eps - 2n)/(eps - 1). Curve: V = -C e^{K/2} g_+^2 L^gamma, n = 3/2 + gamma/3, m = 3/2 - gamma.
# 2. Panel b: the 94 corners of the Paper 53 scan that pass the five tests without any drift criterion (hacim54t_tablo.csv). x: proxy exp(1.5 |kappa| N_d) of Paper 53 v2; y: largest change of the Calabi-Yau volume measure s = Re f_+ at the collision among the axion phases with f_NL inside Planck 2 sigma, relative to the beta = 0 trajectory.
import os, csv, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "."
R = [x for x in csv.DictReader(open(os.path.join(here, "hacim54t_tablo.csv"), encoding="utf-8")) if x["base"] == "True"]
px = np.array([float(x["drift"]) for x in R]); py = np.array([float(x["vmaxP"]) for x in R])
eps = lambda n, m: n*n + m*m/3; tilt = lambda n, m: 2*(eps(n, m) - 2*n)/(eps(n, m) - 1)
ms = np.linspace(1.0, 1.75, 400); d_ = 0.0318; disc = 16 - 4*(2 + d_)*((2 + d_)*ms**2/3 - d_)
with np.errstate(invalid="ignore"): ns_line = (4 + np.sqrt(disc))/(2*(2 + d_))     # n_s - 1 = -d_ kökü (büyük kök)
ph = np.linspace(0, np.pi/2, 400); en, em = np.sqrt(3)*np.cos(ph), 3*np.sin(ph)
g = np.linspace(0, 0.3, 100); gn, gm = 1.5 + g/3, 1.5 - g; gs = 0.04935
L = {"en": dict(ta="The edge is the no-scale line", tb="The proxy does not track the drift", xa="n  (exponent of s)", ya="m  (exponent of t)", el="ε = 3 (no-scale)", ns=r"$n_s$ = 0.9682", lg=r"$-C\,e^{K/2}g_+^2L^{\gamma}$",
                sc="scale invariant, 30°", ed="γ = 0.049, θ = 28.91°", pos="monomial W: V > 0", neg="V < 0", xb=r"proxy  $e^{1.5|\kappa|N_d}$  (Paper 53 v2)", yb="volume change, Planck phases", lim="limit 2"),
     "tr": dict(ta="Kenar, ölçeksiz çizgidir", tb="Vekil, kaymayı izlemez", xa="n  (s üssü)", ya="m  (t üssü)", el="ε = 3 (ölçeksiz)", ns=r"$n_s$ = 0,9682", lg=r"$-C\,e^{K/2}g_+^2L^{\gamma}$",
                sc="ölçek değişmez, 30°", ed="γ = 0,049, θ = 28,91°", pos="tek terimli W: V > 0", neg="V < 0", xb=r"vekil  $e^{1{,}5|\kappa|N_d}$  (Makale 53 s2)", yb="hacim değişimi, Planck evreleri", lim="sınır 2")}
plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 8.5, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 7, "legend.frameon": False,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left", "savefig.dpi": 300})
for lang, t in L.items():
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.1), gridspec_kw=dict(wspace=0.42))
    a = ax[0]
    a.fill_between(en, em, 1.8, where=em < 1.8, color="#e69f00", alpha=0.10, lw=0); a.fill_betweenx([1.0, 1.8], 1.7321, 1.72, color="none")
    a.plot(en, em, color="#7f7f7f", lw=1.4, label=t["el"]); a.plot(ns_line, ms, color="#c0504d", lw=1.4, ls="--", label=t["ns"]); a.plot(gn, gm, color="#1f4e79", lw=1.8, label=t["lg"])
    a.plot([1.5], [1.5], "o", color="#1f4e79", ms=5); a.plot([1.5 + gs/3], [1.5 - gs], "s", color="#c0504d", ms=5)
    a.annotate(t["sc"], (1.5, 1.5), xytext=(1.335, 1.385), fontsize=7, va="center", arrowprops=dict(arrowstyle="-", lw=0.6, color="#555555"))
    a.annotate(t["ed"], (1.5 + gs/3, 1.5 - gs), xytext=(1.548, 1.545), fontsize=7, va="center", arrowprops=dict(arrowstyle="-", lw=0.6, color="#555555"))
    a.text(1.555, 1.71, t["pos"], fontsize=7, color="#9a6a00"); a.text(1.335, 1.08, t["neg"], fontsize=7, color="#555555")
    a.set_xlim(1.32, 1.72); a.set_ylim(1.02, 1.78); a.set_xlabel(t["xa"]); a.set_ylabel(t["ya"]); a.set_title(t["ta"]); a.legend(loc="lower left", bbox_to_anchor=(0.0, 0.08))
    b = ax[1]
    b.scatter(px, py, s=16, color="#1f4e79", alpha=0.75, lw=0); b.axhline(2, color="#7f7f7f", lw=0.8, ls=":"); b.axvline(2, color="#7f7f7f", lw=0.8, ls=":"); b.plot([1, 2.9], [1, 2.9], color="#7f7f7f", lw=0.8)
    b.text(2.03, 1.02, t["lim"], fontsize=7, color="#555555", rotation=90, va="bottom")
    b.set_xlim(0.95, 2.95); b.set_ylim(0.95, 2.95); b.set_xlabel(t["xb"]); b.set_ylabel(t["yb"]); b.set_title(t["tb"]); b.set_aspect("equal")
    for axx, let in ((a, "a"), (b, "b")): axx.text(-0.2, 1.04, let, transform=axx.transAxes, fontweight="bold", fontsize=10)
    fig.savefig(os.path.join(here, f"fig1_{lang}.png"), bbox_inches="tight"); plt.close(fig)
print(len(R), px.min(), px.max(), py.min(), py.max(), int((px > 2).sum()), int((py > 2).sum()), int(((px > 2) & (py <= 2)).sum()))
