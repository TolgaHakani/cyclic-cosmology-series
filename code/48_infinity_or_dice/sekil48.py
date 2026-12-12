# -*- coding: utf-8 -*-
"""
sekil48.py — Makale 48 şekilleri (TR ve EN).  Kullanım: python sekil48.py CIKTI_KLASORU
Şekil 1: sınırsızlık eyerinde ayarlı güney kutbu değeri c·φI ile kapalı biçim −πε/(ε−1).
         Noktalar: bağımsız sayısal ayar (yarat48_ekp_cikti.txt) ve Battarra–Lehners 2014'ün bildirdiği iki değer.
Şekil 2: kritik yarıçap duvarının öngördüğü kayma α_s (kritik48b_cikti.txt) ve Planck 2018 kayma aralığı (planck48_sonuc.json).
"""
import sys, os, json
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
C_MAIN, C_REF, C_BAND = "#1f4e79", "#b03a2e", "#c9d6e2"

# ---- veriler
eps_num = np.array([4.0, 5.0, 6.0, 8.0, 10.0]); phiI_num = np.array([-1.48094, -1.2418, -1.0883, -0.8976, -0.7805])
cphi_num = np.sqrt(2*eps_num)*phiI_num
eps_bl = np.array([4.0, 4.5]); cphi_bl = np.sqrt(2*eps_bl)*np.array([-1.481, -1.346])
kw = np.array([2, 3, 4, 6, 10, 20]); alpha = np.array([-0.01576, -0.01140, -0.00896, -0.00627, -0.00388, -0.00192])
here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "."
try:
    S = json.load(open(os.path.join(here, "planck48_sonuc.json")))["summary"]["RUN"]; a_best, a_lo, a_hi = S[0], S[1], S[2]
except Exception:
    a_best, a_lo, a_hi = -0.0047, -0.0115, 0.0018

T = {"tr": dict(t1="Ayarlı güney kutbu değeri kapalı biçime oturur", y1=r"$c\,\phi^I_{\rm SP}$", l_num="sayısal ayar (bu çalışma)",
                l_bl="Battarra–Lehners 2014", l_cf=r"$-\pi\epsilon/(\epsilon-1)$",
                t2="Kritik yarıçap duvarı küçük, negatif bir kayma öngörür", x2=r"duvarın üssü $k_w$", y2=r"kayma $\alpha_s$",
                l_pl="Planck 2018 (1σ)", l_zero="kuvvet yasası duvarı", l_pred="öngörü"),
     "en": dict(t1="The tuned South-Pole value follows a closed form", y1=r"$c\,\phi^I_{\rm SP}$", l_num="numerical tuning (this work)",
                l_bl="Battarra–Lehners 2014", l_cf=r"$-\pi\epsilon/(\epsilon-1)$",
                t2="A critical-radius wall predicts a small negative running", x2=r"wall exponent $k_w$", y2=r"running $\alpha_s$",
                l_pl="Planck 2018 (1σ)", l_zero="power-law wall", l_pred="prediction")}
checks = {}
for lang, L in T.items():
    # Şekil 1
    fig, ax = plt.subplots(figsize=(3.5, 2.6))
    e = np.linspace(3.3, 10.6, 300)
    ax.plot(e, -np.pi*e/(e - 1), color=C_MAIN, lw=1.2, zorder=1)
    ax.plot(eps_num, cphi_num, "o", ms=4.5, color=C_MAIN, label=L["l_num"], zorder=3)
    ax.plot(eps_bl, cphi_bl, "s", ms=6.5, mfc="none", mec=C_REF, mew=1.0, label=L["l_bl"], zorder=2)
    ax.text(6.3, -3.86, L["l_cf"], color=C_MAIN, fontsize=8, ha="left", va="top")
    ax.set_xlabel(r"$\epsilon = c^2/2$"); ax.set_ylabel(L["y1"]); ax.set_title(L["t1"])
    ax.set_xlim(3.0, 10.9); ax.set_ylim(-4.65, -3.35)
    ax.legend(loc="lower right")
    f1 = os.path.join(outdir, f"fig1_{lang}.png"); fig.savefig(f1)
    if "render_check" in globals(): checks[f1] = render_check(fig, final_width_in=3.5, min_pt=7)
    plt.close(fig)
    # Şekil 2
    fig, ax = plt.subplots(figsize=(3.5, 2.6))
    ax.axhspan(a_lo, a_hi, color=C_BAND, lw=0, zorder=0)
    ax.axhline(0.0, color=C_REF, lw=1.0, ls="--", zorder=1)
    ax.plot(kw, alpha, "o-", ms=4.5, lw=1.0, color=C_MAIN, zorder=3)
    ax.set_xscale("log"); ax.set_xticks(kw); ax.set_xticklabels([str(k) for k in kw]); ax.minorticks_off()
    ax.set_xlim(1.6, 26); ax.set_ylim(-0.0185, 0.0045)
    ax.text(24, a_hi - 0.0004, L["l_pl"], fontsize=7, ha="right", va="top", color="#3b5b78")
    ax.text(1.75, 0.0006, L["l_zero"], fontsize=7, ha="left", va="bottom", color=C_REF)
    ax.text(2.25, -0.0158, L["l_pred"], fontsize=7, ha="left", va="center", color=C_MAIN)
    ax.set_xlabel(L["x2"]); ax.set_ylabel(L["y2"]); ax.set_title(L["t2"])
    f2 = os.path.join(outdir, f"fig2_{lang}.png"); fig.savefig(f2)
    if "render_check" in globals(): checks[f2] = render_check(fig, final_width_in=3.5, min_pt=7)
    plt.close(fig)
for k_, v_ in checks.items(): print(os.path.basename(k_), v_)
