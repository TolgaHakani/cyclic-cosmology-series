# -*- coding: utf-8 -*-
"""sekil59.py — Makale 59, Şekil 1 (TR/EN). Girdi yok; değerler boyut59.py, boyut59b.py ve isaret59.py'deki formüllerden."""
# Methods:
# 1. Panel a: epsilon = c^2/2 in four dimensions for a source that is a point in the internal space, from c^2 = (2d - chi(d-2))^2/(4(d-2)) + (D-d)(chi/2)^2 with d = 4, as a function of the total dimension D, at disk (chi = 1), sphere (chi = 2) and torus (chi = 0) order; the horizontal line is the critical value epsilon = 3.
# 2. Panel b: exponents (n, m) of V ∝ s^(-n) t^(-m) for the sources examined in the paper, with the sign of the energy found in the literature; the curve is the critical line n^2 + m^2/3 = 3; the short segment through (3/2, 3/2) is its tangent, the direction of a change of the power of the coupling at zero volume power.
import os, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "."
BLUE, RED, GREY = "#1f4e79", "#c0504d", "0.45"
L = {"en": dict(ta="Disk order: critical only at D = 10", xa=r"total number of dimensions $D$", ya=r"$\epsilon$ of a point-like source, $d=4$", crit=r"critical value $\epsilon=3$",
                lab=["disk", "sphere", "torus"], tb="The exponents exist with positive sign only", xb=r"exponent $n$ of $s$", yb=r"exponent $m$ of $t$", critb=r"critical line $\epsilon=3$",
                pos="energy positive", neg="negative sign found", both="either sign", tgt="edge potential:\nneeded $-$, found $+$", tan="tilt: power of\nthe coupling",
                pts=["O + anti-O planes", "fixed plane", "fixed point", r"anti-M5, order $\epsilon_S^2$", "M-theory, point-like"]),
     "tr": dict(ta="Disk mertebesi: yalnız D = 10'da kritik", xa=r"toplam boyut sayısı $D$", ya=r"noktasal kaynağın $\epsilon$ değeri, $d=4$", crit=r"kritik değer $\epsilon=3$",
                lab=["disk", "küre", "simit"], tb="Üsler yalnız artı işaretle var", xb=r"$s$'nin üssü $n$", yb=r"$t$'nin üssü $m$", critb=r"kritik çizgi $\epsilon=3$",
                pos="enerji artı", neg="eksi işaret bulundu", both="iki işaret de", tgt="kenar potansiyeli:\ngereken $-$, bulunan $+$", tan="eğim: bağlaşımın\nkuvveti",
                pts=["O + karşı-O düzlemleri", "sabit düzlem", "sabit nokta", r"karşı-M5, $\epsilon_S^2$ mertebesi", "M-kuramı, noktasal"])}
plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 8.5, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 7, "legend.frameon": False,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left", "savefig.dpi": 300})
def eps4(D, chi): return 0.5*((8 - 2*chi)**2/8.0 + (D - 4)*(chi/2.0)**2)
for lang, t in L.items():
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.1), gridspec_kw=dict(wspace=0.36))
    a = ax[0]; D = np.linspace(5, 15, 101)
    a.axhline(3, color=GREY, lw=0.9, ls="--"); a.text(14.9, 2.93, t["crit"], fontsize=7, color=GREY, va="top", ha="right")
    for chi, col, lab, (xl, dy) in zip((1, 2, 0), (RED, BLUE, "#4f9d69"), t["lab"], ((13.2, 0.10), (8.3, 0.42), (13.2, 0.08))):
        a.plot(D, eps4(D, chi), color=col, lw=1.5); a.text(xl, eps4(xl, chi) + dy, lab, color=col, fontsize=7.5, ha="right" if chi == 2 else "left", va="bottom")
    a.plot([10], [3], "*", ms=12, color=RED, mec="white", mew=0.5, zorder=5); a.annotate("D = 10", (10, 3), xytext=(-34, -14), textcoords="offset points", fontsize=7.5, color=RED)
    a.plot([9, 11, 12], [eps4(x, 1) for x in (9, 11, 12)], "o", ms=3.5, color=RED)
    a.set_xlim(5, 15); a.set_ylim(1.6, 5.4); a.set_xlabel(t["xa"]); a.set_ylabel(t["ya"]); a.set_title(t["ta"])
    b = ax[1]; th = np.linspace(0, np.pi/2, 200); b.plot(np.sqrt(3)*np.cos(th), 3*np.sin(th), color=GREY, lw=1.0, ls="--")
    b.text(1.80, 0.22, t["critb"], fontsize=7, color=GREY, va="center", ha="left")
    neg = [((0, 3), t["pts"][0], (-3, 10)), ((1, 2), t["pts"][1], (-7, -3)), ((1, 3), t["pts"][2], (7, 1))]
    for (x, y), lab, off in neg:
        b.plot([x], [y], "s", ms=5, color=RED, mec="white", mew=0.5); b.annotate(lab, (x, y), xytext=off, textcoords="offset points", fontsize=7, color=RED, va="center", ha="right" if off[0] < -5 else "left")
    b.plot([2], [1], "D", ms=4.5, color="#9a6a00", mec="white", mew=0.5); b.annotate(t["pts"][3], (2, 1), xytext=(7, 0), textcoords="offset points", fontsize=7, color="#9a6a00", va="center")
    for (x, y) in ((4/3, 2), (5/3, 1)): b.plot([x], [y], "o", ms=4.2, color="#8fa9c4", mec=BLUE, mew=0.6)
    b.annotate(t["pts"][4], (5/3, 1), xytext=(-7, -11), textcoords="offset points", fontsize=7, color=BLUE, va="center", ha="right")
    d = 0.22; b.plot([1.5 - 0.5*d, 1.5 + 0.5*d], [1.5 + 1.5*d, 1.5 - 1.5*d], color="0.15", lw=1.8, solid_capstyle="round", zorder=4)
    b.annotate(t["tan"], (1.5 - 0.1*d, 1.5 + 0.3*d), xytext=(-9, -9), textcoords="offset points", fontsize=7, color="0.15", va="center", ha="right")
    b.plot([1.5], [1.5], "*", ms=12, color=BLUE, mec="white", mew=0.5, zorder=5); b.annotate(t["tgt"], (1.5, 1.5), xytext=(11, 7), textcoords="offset points", fontsize=7, color=BLUE, va="center")
    b.plot([], [], "s", ms=5, color=RED, label=t["neg"]); b.plot([], [], "o", ms=4.2, color="#8fa9c4", mec=BLUE, label=t["pos"]); b.plot([], [], "D", ms=4.5, color="#9a6a00", label=t["both"])
    b.legend(loc=(0.60, 0.76), handletextpad=0.3, borderaxespad=0.2)
    b.set_xlim(-0.15, 3.0); b.set_ylim(-0.25, 3.6); b.set_xlabel(t["xb"]); b.set_ylabel(t["yb"]); b.set_title(t["tb"])
    for axx, let in ((a, "a"), (b, "b")): axx.text(-0.2, 1.05, let, transform=axx.transAxes, fontweight="bold", fontsize=10)
    fig.savefig(os.path.join(here, f"fig1_{lang}.png"), bbox_inches="tight"); plt.close(fig)
print([round(eps4(x, 1), 4) for x in (9, 10, 11, 12, 26)], eps4(10, 2), eps4(10, 0))
