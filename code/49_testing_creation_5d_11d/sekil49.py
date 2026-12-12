# -*- coding: utf-8 -*-
"""
sekil49.py — Makale 49 şekilleri (TR ve EN).  Kullanım: python sekil49.py CIKTI_KLASORU
Şekil 1: Casimir enerjisinin üç beş boyutlu modelinde 4B potansiyelin, ayna brana yerleşik modele oranı (n = 2), duvara yaklaşırken.
Şekil 2: Çarpışmanın 11B kaldırmasında Kretschmann katsayısı C = T⁴ R_abcd R^abcd, çarpışma üssü κ'nın fonksiyonu; senaryolar işaretli.
Sayılar casimir49.py ile aynı formüllerden hesaplanır.
"""
import sys, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

outdir = sys.argv[1] if len(sys.argv) > 1 else "."
os.makedirs(outdir, exist_ok=True)
if "apply_figure_style" in globals():
    apply_figure_style()
else:
    plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 7, "xtick.labelsize": 7,
                         "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
                         "savefig.dpi": 400, "savefig.bbox": "tight", "axes.titlelocation": "left"})
C1, C2, C3, GR = "#1f4e79", "#b03a2e", "#2e7d4f", "#6b6b6b"
S6 = np.sqrt(6.0); S2 = np.sqrt(2.0)

# ---- Şekil 1 verisi (P = 0; oranlar P'den bağımsız)
def ratios(u, n=2.0):
    w = 2*u/S6
    xp = np.cosh(w)**1.5; xm = np.sinh(w)**1.5
    Vp = -xp**(-n); Vm = -xm**(-n)
    k = 5/3 - n
    I = xp**k*np.expm1(-k*1.5*np.log1p(2/np.expm1(2*w)))/(-k)
    Vb = -np.cosh(w)**-0.5*I/S2
    nb = 3/(4*S2)                         # zayıf bükülme limitinde Vb/Vp
    return (Vb/nb)/Vp, Vm/Vp
uu = np.geomspace(0.045, 6.0, 400)          # ξ ≤ 0,996: M− eğrisi eksen içinde kalır
xi = 1 - np.tanh(2*uu/S6)**1.5
rb, rm = ratios(uu)

# ---- Şekil 2 verisi
def C_of(kap):
    sig = -kap; ns = np.sqrt(3)/2*sig; nT = np.sqrt(1 - ns*ns); tau = 2/3*nT
    q = (2*sig/3 + tau)/2
    px = (1/3 - q)/(1 - q); pc = (sig/6)/(1 - q); py = (tau - sig/3)/(1 - q)
    ps = np.array([px]*3 + [pc]*6 + [py])
    return 4*np.sum(ps**2*(ps - 1)**2) + 4*sum(ps[i]**2*ps[j]**2 for i in range(10) for j in range(i + 1, 10))
kk = np.linspace(-0.6, 0.6, 241); CC = np.array([C_of(k) for k in kk])
pts = [(0.0, C1, "o"), (0.0215, C3, "s"), (0.4918, C2, "D"), (-0.49, GR, "^")]

T = {"tr": dict(t1="Casimir modeli duvar yakınında ayrışır", x1=r"bükülme $\xi = 1 - V_-/V_+$", y1=r"$V/V_{\rm M+}$",
                lb="Mb: bulk", lm="M−: bizim bran", t2="Yalnız κ = 0 çarpışması eğriliksizdir", x2=r"çarpışma üssü $\kappa$",
                y2=r"$C = T^4 R_{abcd}R^{abcd}$", labs=["LMT (30°)", "yön eğimi", "yaratılış (sabit eğim)", "aksiyon yansıması"]),
     "en": dict(t1="Casimir models differ only near the wall", x1=r"warping $\xi = 1 - V_-/V_+$", y1=r"$V/V_{\rm M+}$",
                lb="Mb: bulk", lm="M−: our brane", t2="Only the κ = 0 collision is curvature-free", x2=r"collision exponent $\kappa$",
                y2=r"$C = T^4 R_{abcd}R^{abcd}$", labs=["LMT (30°)", "direction tilt", "creation (constant tilt)", "axion reflection"])}
checks = {}
for lang, L in T.items():
    fig, ax = plt.subplots(figsize=(3.5, 2.6))
    ax.plot(xi, rb, color=C1, lw=1.3, label=L["lb"])
    ax.plot(xi, rm, color=C2, lw=1.3, ls="--", label=L["lm"])
    ax.axhline(1.0, color=GR, lw=0.8, ls=":")
    ax.set_yscale("log"); ax.set_xlim(0, 1.0); ax.set_ylim(0.8, 3e4)
    ax.set_xlabel(L["x1"]); ax.set_ylabel(L["y1"]); ax.set_title(L["t1"])
    ax.legend(loc="upper left")
    f1 = os.path.join(outdir, f"fig1_{lang}.png"); fig.savefig(f1)
    if "render_check" in globals(): checks[f1] = render_check(fig, final_width_in=3.5, min_pt=7)
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(3.5, 2.6))
    ax.plot(kk, CC, color=GR, lw=1.2, zorder=1)
    for (k, c, m), lab in zip(pts, L["labs"]):
        ax.plot([k], [C_of(k)], m, ms=5.5, color=c, label=lab, zorder=3)
    ax.set_xlim(-0.65, 0.65); ax.set_ylim(-0.15, 4.2)
    ax.set_xlabel(L["x2"]); ax.set_ylabel(L["y2"]); ax.set_title(L["t2"])
    ax.legend(loc="upper center", ncol=1)
    f2 = os.path.join(outdir, f"fig2_{lang}.png"); fig.savefig(f2)
    if "render_check" in globals(): checks[f2] = render_check(fig, final_width_in=3.5, min_pt=7)
    plt.close(fig)
for k_, v_ in checks.items(): print(os.path.basename(k_), v_)
print("C(0) =", C_of(0.0), " C(0.0215) =", round(C_of(0.0215), 4), " C(0.4918) =", round(C_of(0.4918), 4), " C(-0.49) =", round(C_of(-0.49), 4))
print("ξ = 0.99: Mb/M+ =", round(float(np.interp(0.99, xi[::-1], rb[::-1])), 2), " M−/M+ =", round(float(np.interp(0.99, xi[::-1], rm[::-1])), 1))
