# -*- coding: utf-8 -*-
"""sekil53.py — Makale 53, Şekil 1 (TR/EN). Girdi: karma53.py (aynı klasör), sinama53k_tablo.csv."""
# Methods:
# 1. Background: edge attractor of Paper 52 (theta = 28.9 deg), wall reached with A_w = 3 (karma53.setup).
# 2. Panel a: each term of the supergravity potential for W = A1 exp(-c1 f_-) + A2 exp(-c2 f_+) (rho = c2/c1 = 0.2), and the term of a constant W0, on the unperturbed attractor, divided by the background energy density, normalised to the wall value.
# 3. Panel b: the 25 corners of the scan with rho = 0.2, r = 1, theta = 28.9 deg; a corner passes if it meets all five tests of Paper 52 and the conversion check; otherwise the first failing criterion is shown.
# 4. Version 2: the Calabi-Yau drift is exp(1.5 |kappa| N_d) (it was exp(|kappa| N_d) in version 1).
import os, runpy, numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "."
K = runpy.run_path(os.path.join(here, "karma53.py"), run_name="lib")
S2, S6, fG = K["S2"], K["S6"], K["fG"]
Vbg, n, m, P0, Pw, rw = K["setup"](28.9, 3.0)
c = n*np.array([1/S2, 1.5*2/S6]) + m*np.array([1/S2, -0.5*2/S6]); eps = 0.5*(c @ c); rho_ = 0.2
dn = np.linspace(0, 3.0, 400); P = Pw + c[0]*dn; u = np.maximum(c[1]*dn, 1e-6); w = 2*u/S6
xm = np.exp(P/S2)*np.sinh(w)**1.5; xp = np.exp(P/S2)*np.cosh(w)**1.5
g11, g22, g12 = fG(P, u, rho_); g0 = fG(Pw, 1e-6, rho_)
bgr = np.exp(-2*S2*(P - Pw))*np.exp(2*eps*dn)
own = bgr*np.exp(-2*xm)*g11/g0[0]; hid = bgr*np.exp(-2*rho_*(xp - 3.0))*g22/g0[1]; crs = bgr*np.exp(-xm - rho_*(xp - 3.0))*g12/g0[2]; w0 = bgr
df = pd.read_csv(os.path.join(here, "sinama53k_tablo.csv")); s = df[(df.theta == 28.9) & (abs(df.rho - 0.2) < 1e-6) & (df.r == 1.0)]
def cat(x): return "ok" if x.ok else ("en" if (x.Huv > 0.1 or x.need >= 4e16) else ("fn" if not (-11.1 < x.fnl < 9.3) else "dr"))
L = {"en": dict(ta="Only a constant W₀ persists", tb="Passing region (ρ = 0.2, r = 1)", xa="e-folds before the wall", ya="term / background density (wall = 1)",
                own="our brane", hid="mirror brane", crs="cross term", w0="constant W₀", xb="A_w", yb="conversion strength β", ok="passes all tests", en="fails energy budget or 4D validity", fn="f_NL outside Planck 2σ", dr="Calabi–Yau drift above 2"),
     "tr": dict(ta="Yalnız sabit W₀ kalıcıdır", tb="Geçen bölge (ρ = 0,2, r = 1)", xa="duvardan önceki e-kat", ya="terim / arka plan yoğunluğu (duvar = 1)",
                own="bizim bran", hid="ayna bran", crs="çapraz terim", w0="sabit W₀", xb="A_w", yb="dönüşüm gücü β", ok="bütün sınamaları geçer", en="enerji bütçesi ya da 4B geçerlilikte kalır", fn="f_NL Planck 2σ dışında", dr="Calabi–Yau kayması 2'nin üstünde")}
plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 8.5, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 7, "legend.frameon": False,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left", "savefig.dpi": 300})
cols = ["#1f4e79", "#c0504d", "#7f7f7f", "#e69f00"]
for lang, t in L.items():
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0), gridspec_kw=dict(wspace=0.5))
    a = ax[0]
    for y, lab, col, ls in [(w0, t["w0"], cols[3], "-"), (hid, t["hid"], cols[1], "-"), (crs, t["crs"], cols[2], "--"), (own, t["own"], cols[0], "-")]:
        a.semilogy(dn, np.maximum(y, 1e-30), color=col, ls=ls, lw=1.6, label=lab)
    a.set_ylim(1e-12, 1e3); a.set_xlim(-0.05, 3.05); a.set_xlabel(t["xa"]); a.set_ylabel(t["ya"]); a.set_title(t["ta"]); a.legend(loc="center right", handlelength=1.4, bbox_to_anchor=(1.0, 0.4))
    b = ax[1]; cc = s.apply(cat, axis=1)
    for key, mk, kw in [("ok", "o", dict(color="#1f4e79")), ("en", "x", dict(color="#7f7f7f")), ("fn", "s", dict(facecolors="none", edgecolors="#c0504d")), ("dr", "^", dict(facecolors="none", edgecolors="#e69f00"))]:
        q = s[cc == key]; b.scatter(q.Aw, q.beta, marker=mk, s=42, label=t[key], **kw)
    b.set_xlabel(t["xb"]); b.set_ylabel(t["yb"]); b.set_title(t["tb"]); b.set_xlim(1.1, 4.4); b.set_ylim(0.0065, 0.0335); b.set_xticks([1.5, 2, 2.5, 3, 4]); b.set_yticks([0.01, 0.015, 0.02, 0.025, 0.03])
    b.legend(loc="upper center", bbox_to_anchor=(0.5, -0.24), ncol=1)
    for axx, let in ((a, "a"), (b, "b")): axx.text(-0.2, 1.04, let, transform=axx.transAxes, fontweight="bold", fontsize=10)
    fig.savefig(os.path.join(here, f"fig1_{lang}.png"), bbox_inches="tight"); plt.close(fig)
