# -*- coding: utf-8 -*-
"""sekil57.py — Makale 57, Şekil 1 (TR/EN). Girdi (aynı klasör): gercek57_tablo.csv, faz57_tablo.csv."""
# Methods:
# 1. Panel a: creation saddle for V = -exp(-c phi), epsilon = 3.00108, |V| = 1 at the pole (gercek57.py). Dashed: real part of the Euclidean action read on the fixed line tau = tau_c + i t. Solid: the weight w = Re[exp(-i c Im phi) S_E] at the nearby complex point where the rescaled fields are real. Full saddle for s <= 16, reduced one-variable flow started at s = 15 beyond.
# 2. Panel b: along the scaling solution before the wall (faz57.py), log10 of 2 R dV/V^2 in Planck units, where dV is the amplitude of the phase-dependent cross term of the two gaugino condensates, V the background potential, R = 157.7, H at the wall 2.6e-4; three corners of the grid of Papers 53-56.
import os, csv, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "."
G = [x for x in csv.DictReader(open(os.path.join(here, "gercek57_tablo.csv"), encoding="utf-8")) if abs(float(x["eps"]) - 3.00108) < 1e-9 and float(x["s"]) <= 150 and not (x["yontem"] == "akis" and float(x["s"]) <= 16)]
G.sort(key=lambda x: float(x["s"])); s = np.array([float(x["s"]) for x in G]); SR = np.array([float(x["ReS_dogru"]) for x in G]); w = np.array([float(x["w"]) for x in G])
Fz = list(csv.DictReader(open(os.path.join(here, "faz57_tablo.csv"), encoding="utf-8")))
L = {"en": dict(ta="Read at real data, the weight is constant", tb="The phase term dies long before creation", xa=r"$s=-\ln(-t)$", ya=r"real part of the action $\times\,|V_{\rm pole}|$", l1="weight at real boundary data", l2="read on the fixed complex line",
                xb=r"$k$ e-folds before the wall", yb=r"$\log_{10}\,(2R\,\delta V/V^2)$", one="phase matters above this line", cr="creation: at least 100 e-folds earlier", names={"tipik": "typical corner", "m52": r"$A_w=3$, $\beta=0.03$", "kucuk": r"$A_w=2$, $\beta=0.01$"}, dec="."),
     "tr": dict(ta="Gerçek veride okunan ağırlık sabittir", tb="Evre terimi yaratılıştan çok önce söner", xa=r"$s=-\ln(-t)$", ya=r"eylemin gerçek kısmı $\times\,|V_{\rm kutup}|$", l1="gerçek sınır verisinde ağırlık", l2="sabit karmaşık doğruda okunan",
                xb=r"duvardan önceki $k$-e-kat", yb=r"$\log_{10}\,(2R\,\delta V/V^2)$", one="bu çizginin üstünde evre önemli", cr="yaratılış: en az 100 e-kat daha geride", names={"tipik": "tipik köşe", "m52": r"$A_w=3$, $\beta=0{,}03$", "kucuk": r"$A_w=2$, $\beta=0{,}01$"}, dec=",")}
plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 8.5, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 7, "legend.frameon": False,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left", "savefig.dpi": 300})
for lang, t in L.items():
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0), gridspec_kw=dict(wspace=0.38))
    a = ax[0]; a.plot(s, SR, color="#c0504d", lw=1.2, ls="--", marker="o", ms=2.5, label=t["l2"]); a.plot(s, w, color="#1f4e79", lw=1.5, marker="o", ms=2.5, label=t["l1"])
    a.set_xscale("log"); a.set_xlim(3.6, 170); a.set_xticks([4, 10, 30, 100]); a.set_xticklabels(["4", "10", "30", "100"]); a.set_ylim(-335, -120); a.set_xlabel(t["xa"]); a.set_ylabel(t["ya"]); a.set_title(t["ta"])
    a.text(150, w[-1] + 7, f"{w[-1]:.1f}".replace(".", t["dec"]).replace("-", "−"), color="#1f4e79", fontsize=7.5, ha="right"); a.text(150, SR[-1] - 13, f"{SR[-1]:.1f}".replace(".", t["dec"]).replace("-", "−"), color="#c0504d", fontsize=7.5, ha="right")
    a.legend(loc="center right", bbox_to_anchor=(1.0, 0.56))
    b = ax[1]; col = {"tipik": "#1f4e79", "m52": "#c0504d", "kucuk": "#4f9d69"}
    for k in ("tipik", "m52", "kucuk"):
        r = [(2*float(x["dn"]), float(x["log10_2R_dV_over_V2"])) for x in Fz if x["kose"] == k and float(x["dn"]) <= 2.0]; b.plot(*zip(*r), color=col[k], lw=1.4, marker="o", ms=2.5, label=t["names"][k])
    b.axhline(0, color="0.35", lw=0.7, ls=":"); b.text(0.05, -9, t["one"], fontsize=7, color="0.3", va="top"); b.text(4.0, -232, t["cr"] + " →", fontsize=7, color="0.3", ha="right")
    b.set_xlim(-0.1, 4.15); b.set_ylim(-245, 30); b.set_xlabel(t["xb"]); b.set_ylabel(t["yb"]); b.set_title(t["tb"]); b.legend(loc="lower left", bbox_to_anchor=(0.0, 0.12))
    for axx, let in ((a, "a"), (b, "b")): axx.text(-0.2, 1.05, let, transform=axx.transAxes, fontweight="bold", fontsize=10)
    fig.savefig(os.path.join(here, f"fig1_{lang}.png"), bbox_inches="tight"); plt.close(fig)
print(len(s), w[-1], SR[-1])
