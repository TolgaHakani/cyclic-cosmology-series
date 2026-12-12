# -*- coding: utf-8 -*-
"""
sekil52.py — Makale 52 şekli (TR ve EN). Kullanım: python sekil52.py CIKTI_KLASORU (bu klasörden çalıştırın)
Kenar ailesinde (β = 0,03, A_w = 3, L_kip = 10ℓ₁₁) çekici açısına göre (a) çarpışmadaki Hubble ölçeği H_UV, (b) duvarda 4B betimlemenin
gerektirdiği M₁₁ = H_duvar·l_duvar. Bağıntılar sinama52.py ile aynı; dönüşüm verimi n₁, 27° ile 28,9° arasında doğrusal ara değer.
"""
import sys, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import brentq
outdir = sys.argv[1] if len(sys.argv) > 1 else "."
os.makedirs(outdir, exist_ok=True)
if "apply_figure_style" in globals():
    apply_figure_style(sizes=(9, 8, 7))
else:
    plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 7, "xtick.labelsize": 7,
                         "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
                         "savefig.dpi": 400, "savefig.bbox": "tight", "axes.titlelocation": "left"})
C_MAIN, C_REF, C_PT = "#1f4e79", "#b03a2e", "#d08c2e"
NS = 0.9682; Pz = 2.1e-9; T0 = 2.348e-13; H0 = 1.437e-42; MP = 2.435e18; gst = 106.75; gs0 = 3.91; Aw = 3.0; Lr = 10.0
def ns_of(eps, th): p = (1 - 2*np.sqrt(eps)*np.cos(th))/(eps - 1); return 4 - abs(2*p - 1)
def Ntop(T): return np.log(T0*T*np.sqrt(np.pi**2*gst/90)/(MP*H0)) + np.log((gs0/gst)**(1/3))
def T_of_H(H): return (90*(H*MP)**2*MP**2/(np.pi**2*gst))**0.25
def corner(thd):
    th = np.radians(thd); eps = brentq(lambda e: ns_of(e, th) - NS, 3 + 1e-9, 4.5)
    n = np.sqrt(eps)*np.cos(th); m = np.sqrt(3)*n*np.tan(th); q = (eps - 2*n)/(eps - 1); gL = (2/3)*(n - m)/(eps - 1)
    n1 = 0.05564 + (0.06153 - 0.05564)*(thd - 27.0)/1.9
    def parts(lnT):
        T = np.exp(lnT); Nt = Ntop(T); dN = (Nt - np.log(Lr))/(1 + gL); Nd = Nt - dN
        Hd = np.sqrt(Pz)*2*np.pi/(n1*Aw*np.sqrt(2)*(eps - 1)*np.exp(-q*dN)); return dN, Nd, Hd, Hd*np.exp(1.5*Nd)
    lnT = brentq(lambda x: x - np.log(T_of_H(parts(x)[3])), np.log(1e3), np.log(1e40))
    dN, Nd, Hd, Huv = parts(lnT); return Huv, Hd*MP*Lr*np.exp(gL*dN)
TH = np.linspace(27.0, 28.93, 120); R = np.array([corner(t) for t in TH]); C = np.array([corner(t) for t in (28.7, 28.9)])
T = {"tr": dict(ta="Enerji bütçesi θ ≈ 30°'yi seçer", xa=r"çekici açısı $\theta$ (derece)", ya=r"$H_{\rm UV}/M_{\rm Pl}$",
                la=r"sınır $H_{\rm UV}=0{,}1\,M_{\rm Pl}$", lp="geçen iki köşe",
                tb="Duvarda 4B geçerlilik için M₁₁ ~ M_GUT yeter", yb=r"gereken $M_{11}$ (GeV)", lb=r"$M_{11}\approx4\times10^{16}$ GeV"),
     "en": dict(ta="The energy budget selects θ near 30°", xa=r"attractor angle $\theta$ (degrees)", ya=r"$H_{\rm UV}/M_{\rm Pl}$",
                la=r"bound $H_{\rm UV}=0.1\,M_{\rm Pl}$", lp="the two passing corners",
                tb="4D validity at the wall needs only M₁₁ ~ M_GUT", yb=r"required $M_{11}$ (GeV)", lb=r"$M_{11}\approx4\times10^{16}$ GeV")}
for lang, t in T.items():
    # Methods: fig1_tr.png, fig1_en.png
    # 1. Tilted attractors with n_s = 0.9682; conversion efficiency n₁ interpolated between θ = 27° and 28.9° (donusum51, A_w = 3, β = 0.03).
    # 2. Amplitude P_ζ = 2.1e-9 fixes H at the wall; e-fold budget with instant reheating solved self-consistently (L_exit = 10 ℓ₁₁).
    # 3. Left: H at the collision, H_wall e^{1.5 N_d}. Right: M₁₁ needed for H·L < 1 at the wall.
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8))
    ax[0].plot(TH, R[:, 0], color=C_MAIN, lw=1.6); ax[0].axhline(0.1, color=C_REF, ls="--", lw=0.9, label=t["la"])
    ax[0].plot([28.7, 28.9], C[:, 0], "o", color=C_PT, ms=5, label=t["lp"])
    ax[0].set_yscale("log"); ax[0].set_xlabel(t["xa"]); ax[0].set_ylabel(t["ya"]); ax[0].set_title(t["ta"], fontsize=8); ax[0].legend(loc="upper right")
    ax[1].plot(TH, R[:, 1], color=C_MAIN, lw=1.6); ax[1].axhline(4e16, color=C_REF, ls="--", lw=0.9, label=t["lb"])
    ax[1].plot([28.7, 28.9], C[:, 1], "o", color=C_PT, ms=5, label=t["lp"])
    ax[1].set_yscale("log"); ax[1].set_xlabel(t["xa"]); ax[1].set_ylabel(t["yb"]); ax[1].set_title(t["tb"], fontsize=8); ax[1].legend(loc="upper right")
    for a_ in ax: a_.set_xticks(np.arange(27.0, 29.01, 0.5))
    for a_, L in zip(ax, "ab"): a_.text(-0.16, 1.04, L, transform=a_.transAxes, fontweight="bold", fontsize=10)
    if lang == "tr":
        for a_ in ax: a_.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, p: f"{v:g}".replace(".", ",")))
    fig.tight_layout(); fig.savefig(os.path.join(outdir, f"fig1_{lang}.png")); plt.close(fig)
print("şekil:", outdir)
