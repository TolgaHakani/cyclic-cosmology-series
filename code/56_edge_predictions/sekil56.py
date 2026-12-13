# -*- coding: utf-8 -*-
"""sekil56.py — Makale 56, Şekil 1 (TR/EN). Girdi (aynı klasör): ince56_tablo.csv, tum56_tablo.csv."""
# Methods:
# 1. Panel a: N(alpha0) of the corner A_w = 3, beta = 0.03, r = 1, rho = 1/6 at 720 axion phases (ince56.py); f_NL = (5/6) N''/N'^2 from 5-point finite differences, and from the first two Fourier harmonics as in Papers 51-55. Values beyond +-30 are clipped.
# 2. Panel b: all (corner, phase) points of the 300-corner grid with 48 phases each that pass the five tests with their own amplitude and the direct drift criterion (tum56.py); histogram of their local f_NL, each point with equal weight; median marked.
import os, csv, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "."
I = list(csv.DictReader(open(os.path.join(here, "ince56_tablo.csv"), encoding="utf-8"))); al = np.array([float(x["alpha"]) for x in I]); N = np.array([float(x["N_m52"]) for x in I]); h = al[1] - al[0]
R = lambda s: np.roll(N, -s); N1 = (-R(2) + 8*R(1) - 8*R(-1) + R(-2))/(12*h); N2 = (-R(2) + 16*R(1) - 30*N + 16*R(-1) - R(-2))/(12*h*h); f = (5/6)*N2/N1**2
c = np.fft.rfft(N)/len(N); n1, n2 = 2*c[1].real, 2*c[2].real
with np.errstate(divide="ignore"): f2 = (5/6)*(-n1*np.cos(al) - 4*n2*np.cos(2*al))/(-n1*np.sin(al) - 2*n2*np.sin(2*al))**2
T = [x for x in csv.DictReader(open(os.path.join(here, "tum56_tablo.csv"), encoding="utf-8")) if x["direct"] == "True"]; F = np.array([float(x["f"]) for x in T])
L = {"en": dict(ta="Two harmonics get the sign wrong", tb="Predicted local non-Gaussianity", xa=r"axion phase $\alpha_0/\pi$", ya=r"$f_{\rm NL}$", l1="local derivative", l2="two harmonics (Papers 51–55)", pl="Planck 2σ",
                xb=r"$f_{\rm NL}$", yb="share of passing (corner, phase) points", med="median", dec="."),
     "tr": dict(ta="İki harmonik işareti yanlış verir", tb="Öngörülen yerel Gauss-dışılık", xa=r"aksiyon evresi $\alpha_0/\pi$", ya=r"$f_{\rm NL}$", l1="yerel türev", l2="iki harmonik (Makale 51–55)", pl="Planck 2σ",
                xb=r"$f_{\rm NL}$", yb="geçen (köşe, evre) noktalarının payı", med="ortanca", dec=",")}
plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 8.5, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 7, "legend.frameon": False,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left", "savefig.dpi": 300})
for lang, t in L.items():
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0), gridspec_kw=dict(wspace=0.36))
    a = ax[0]; a.axhspan(-11.1, 9.3, color="#e69f00", alpha=0.12, lw=0); a.plot(al/np.pi, np.clip(f, -30, 30), color="#1f4e79", lw=1.5, label=t["l1"]); a.plot(al/np.pi, np.clip(f2, -30, 30), color="#c0504d", lw=1.2, ls="--", label=t["l2"])
    a.plot([0.5], [f[len(al)//4]], "o", ms=4, color="#1f4e79"); a.plot([0.5], [f2[len(al)//4]], "o", ms=4, color="#c0504d", mfc="white")
    a.text(1.97, 9.9, t["pl"], fontsize=7, color="#9a6a00", ha="right", va="bottom"); a.set_xlim(0, 2); a.set_ylim(-30, 41); a.set_yticks([-30, -20, -10, 0, 10, 20, 30]); a.set_xlabel(t["xa"]); a.set_ylabel(t["ya"]); a.set_title(t["ta"]); a.legend(loc="upper center", ncol=2, columnspacing=1.2, handlelength=1.6)
    b = ax[1]; w = np.full(len(F), 1/len(F)); b.hist(F, bins=np.arange(-11.5, 10.0, 1.0), weights=w, color="#8fa9c4", lw=0); md = np.median(F); b.axvline(md, color="#1f4e79", lw=1.3)
    b.text(md + 0.4, b.get_ylim()[1]*0.96, f"{t['med']} {md:+.1f}".replace(".", t["dec"]), fontsize=7.5, color="#1f4e79", va="top"); b.axvline(0, color="0.4", lw=0.6, ls=":")
    b.set_xlim(-12, 10.5); b.set_xlabel(t["xb"]); b.set_ylabel(t["yb"]); b.set_title(t["tb"])
    for axx, let in ((a, "a"), (b, "b")): axx.text(-0.17, 1.05, let, transform=axx.transAxes, fontweight="bold", fontsize=10)
    fig.savefig(os.path.join(here, f"fig1_{lang}.png"), bbox_inches="tight"); plt.close(fig)
print(len(F), float(np.median(F)), f[len(al)//4], f2[len(al)//4])
