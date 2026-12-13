# -*- coding: utf-8 -*-
"""sekil55.py — Makale 55, Şekil 1 (TR/EN). Girdi (aynı klasör): eyer55_tablo.csv, hacim54t_tablo.csv, ns55_tablo_0.9649_0.9728.csv, onevre55_tablo_100_300.csv, onevre55_tablo_170_1000.csv."""
# Methods:
# 1. Panel a: creation saddle of V = -e^{-c phi} with epsilon = 3.00108 (eyer55.py): full complex saddle to s = 9, then the reduced flow dX/ds = W(X)(X^2/2 - 3)(X - c). Plotted: local tilt minus its scaling value, and Im X/Re X, against the k e-folds elapsed since creation.
# 2. Panel b: number of corners (of the same 150-corner grid) passing the five tests of Papers 52-53 and the direct drift criterion of Paper 54, for three values of n_s on the scaling solution and for four finite pre-phases at n_s = 0.9682.
import os, csv, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "."
rd = lambda f: list(csv.DictReader(open(os.path.join(here, f), encoding="utf-8")))
E = rd("eyer55_tablo.csv"); Nk = np.array([float(x["Nk"]) for x in E]); dns = np.array([float(x["dns"]) for x in E]); im = np.array([abs(float(x["ImX"]))/2.45 for x in E])
B = [x for x in rd("hacim54t_tablo.csv") if x["theta"] == "28.9" and float(x["r"]) <= 1.0]; N1 = rd("ns55_tablo_0.9649_0.9728.csv"); O = rd("onevre55_tablo_100_300.csv") + rd("onevre55_tablo_170_1000.csv")
cnt = lambda rows: sum(x["ok_direct"] == "True" for x in rows)
bars = [("0.9649", cnt([x for x in N1 if x["ns"] == "0.9649"]), "#8fa9c4"), ("0.9682", cnt(B), "#1f4e79"), ("0.9728", cnt([x for x in N1 if x["ns"] == "0.9728"]), "#8fa9c4"),
        ] + [(str(N), cnt([x for x in O if float(x["Npre"]) == N]), "#c0504d") for N in (1000, 300, 170, 100)]
L = {"en": dict(ta="The saddle approaches scaling slowly", tb="The five tests survive", xa="k e-folds since creation", ya=r"$n_s$ − scaling value", yi="Im X / Re X", one=r"$1/N_k$", band="allowed for θ ≥ 28.7°",
                yb="passing corners (of 150)", g1=r"scaling solution: $n_s$", g2=r"$n_s$ = 0.9682: $N_{\rm pre}$", dec="."),
     "tr": dict(ta="Eyer ölçekleme çözümüne yavaş ulaşır", tb="Beş sınama ayakta kalır", xa="yaratılıştan beri k-e-kat", ya=r"$n_s$ − ölçekleme değeri", yi="Im X / Re X", one=r"$1/N_k$", band="θ ≥ 28,7° için izinli",
                yb="geçen köşe (150'de)", g1=r"ölçekleme çözümü: $n_s$", g2=r"$n_s$ = 0,9682: $N_{\rm ön}$", dec=",")}
plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 8.5, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 7, "legend.frameon": False,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left", "savefig.dpi": 300})
for lang, t in L.items():
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0), gridspec_kw=dict(wspace=0.42))
    a = ax[0]; a.axhspan(1e-5, 0.0105, color="#e69f00", alpha=0.10, lw=0)
    a.loglog(Nk, dns, color="#1f4e79", lw=1.8, label=t["ya"]); a.loglog(Nk, 1/Nk, color="#7f7f7f", lw=0.9, ls="--", label=t["one"]); a.loglog(Nk, im, color="#c0504d", lw=1.4, ls="-.", label=t["yi"])
    a.text(1900, 1.5e-5, t["band"], fontsize=7, color="#9a6a00", va="bottom", ha="right"); a.set_xlim(9, 2200); a.set_ylim(1e-7, 0.3); a.set_xlabel(t["xa"]); a.set_title(t["ta"]); a.legend(loc="lower left")
    b = ax[1]; xs = [0, 1.7, 3.4, 5.6, 6.8, 8.0, 9.2]
    for x, (lab, v, col) in zip(xs, bars):
        b.bar(x, v, width=1.0, color=col, lw=0); b.text(x, v + 1.5, str(v), ha="center", fontsize=7.5)
    b.set_xticks(xs); b.set_xticklabels([l.replace(".", t["dec"]) for l, _, _ in bars]); b.set_ylim(0, 115); b.set_ylabel(t["yb"]); b.set_title(t["tb"])
    b.tick_params(axis="x", labelsize=7); b.text(1.7, -0.13, t["g1"], transform=b.get_xaxis_transform(), ha="center", va="top", fontsize=7); b.text(7.4, -0.13, t["g2"], transform=b.get_xaxis_transform(), ha="center", va="top", fontsize=7)
    for axx, let in ((a, "a"), (b, "b")): axx.text(-0.19, 1.05, let, transform=axx.transAxes, fontweight="bold", fontsize=10)
    fig.savefig(os.path.join(here, f"fig1_{lang}.png"), bbox_inches="tight"); plt.close(fig)
print([(l, v) for l, v, _ in bars])
