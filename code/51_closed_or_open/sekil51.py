# -*- coding: utf-8 -*-
"""
sekil51.py — Makale 51 şekilleri (TR ve EN).  Kullanım: python sekil51.py CIKTI_KLASORU   (bu klasörden çalıştırın)
Şekil 1: (a) eğrilik–mavi kalıntı ortak olabilirliği (Planck 2018 profili + DESI), kapalı dal ve açık dal (Varsayım K);
         (b) mavi kalıntı genliği b ile N_b, Planck %95 sınırı.         Veri: mavi48_profil.json (Makale 48 v2), ortak51 bağıntıları.
Şekil 2: (a) n_s = 0,9682 ailesinde çarpışma üssü κ ile çekici açısı (bag51_cikti.txt) ve alt sınır (2/3)(1 − n_s);
         (b) s'den bağımsız −D t^{−m} teriminin düzgün çarpışma için gerektirdiği aralık hiyerarşisi (mekanizma51_cikti.txt).
"""
import sys, os, re, json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.interpolate import CubicSpline

outdir = sys.argv[1] if len(sys.argv) > 1 else "."
os.makedirs(outdir, exist_ok=True)
if "apply_figure_style" in globals():
    apply_figure_style(sizes=(9, 8, 7))
else:
    plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 7, "xtick.labelsize": 7,
                         "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
                         "savefig.dpi": 400, "savefig.bbox": "tight", "axes.titlelocation": "left"})
C_CL, C_OP, C_REF, C_GREY = "#1f4e79", "#b03a2e", "#555555", "#bbbbbb"
here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "."
def P(name): return os.path.join(here, name)

# ---- Şekil 1 verisi (ortak51 ile aynı bağıntılar)
prof = json.load(open(P("mavi48_profil.json")))
bs = np.array(sorted(float(k) for k in prof)); dc = np.array([prof[k][0] for k in sorted(prof, key=float)])
cs = CubicSpline(bs, dc)
mu, sg, C0 = 2.1e-3, 1.1e-3, 5.851
N = np.linspace(8.2, 22, 4000)
br = {}
for lab, A, sgn in [("closed", 0.02072, -1), ("open", 0.02459, +1)]:
    b = A*np.exp(-(N - 10.38)/3); OK = sgn*np.exp(-2*(N - C0))
    chP = np.where(b <= bs[-1], cs(np.minimum(b, bs[-1])), np.nan)
    br[lab] = (b, OK, chP + ((OK - mu)/sg)**2 - (mu/sg)**2)

# ---- Şekil 2 verisi (çıktı dosyalarından)
fam = []
for line in open(P("bag51_cikti.txt"), encoding="utf-8"):
    m_ = re.match(r"\s+([\d.]+)°\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)°\s+(\d+)\s+([+-][\d.]+)", line)
    if m_: fam.append((float(m_.group(1)), float(m_.group(7))))
fam = np.array(fam)
hier = {}
sec = open(P("mekanizma51_cikti.txt"), encoding="utf-8").read().split("(2)")[1].split("(3)")[0]
for line in sec.splitlines():
    m_ = re.match(r"\s+(\d+)\s+([-\d.]+)\s+\(\s*[\d.]+\)\s+([-\d.]+)\s+\(\s*[\d.]+\)\s+([-\d.]+)", line)
    if m_: hier[int(m_.group(1))] = [float(m_.group(i)) for i in (2, 3, 4)]
dNk = np.array([12.2, 24.4, 42.7])        # u₀ = 10, 20, 35 → ΔN_k ≈ 1,22 u₀ (zamanlama51 ile aynı)
KMIN = (2/3)*(1 - 0.9682)

T = {"tr": dict(t1a="Açık dal DESI eğriliğine daha iyi uyar", x1a=r"$|\Omega_K|$", y1a=r"$\Delta\chi^2$ (düz $\Lambda$CDM'e göre)",
                l_cl=r"kapalı dal ($\Omega_K<0$)", l_op=r"açık dal, Varsayım K ($\Omega_K>0$)",
                t1b="Mavi kalıntı yaratılışı erkene iter", x1b=r"$N_b$ (yaratılıştan pivota e-kat)", y1b=r"kalıntı genliği $b$",
                l_pl="Planck 2018 %95 sınırı",
                t2a="Kırmızı eğim κ'yı alttan sınırlar", x2a=r"çekici açısı $\theta$ (derece)", y2a=r"çarpışma üssü $\kappa$",
                l_fam=r"$n_s=0{,}9682$ ailesi", l_min=r"$\frac{2}{3}(1-n_s)$", l_p48="Makale 48 okuması",
                t2b="Yalnız dik terimler zamanında toparlanır", x2b=r"kip çıkışından duvara $\Delta N_k$",
                y2b=r"gereken $\ln(L_{\rm kip}/L)$"),
     "en": dict(t1a="The open branch fits DESI curvature better", x1a=r"$|\Omega_K|$",
                y1a=r"$\Delta\chi^2$ (relative to flat $\Lambda$CDM)", l_cl=r"closed branch ($\Omega_K<0$)", l_op=r"open branch, Assumption K ($\Omega_K>0$)",
                t1b="The blue remnant pushes creation earlier", x1b=r"$N_b$ (e-folds from creation to the pivot)",
                y1b=r"remnant amplitude $b$", l_pl="Planck 2018 95% bound",
                t2a="The red tilt bounds κ from below", x2a=r"attractor angle $\theta$ (degrees)",
                y2a=r"collision exponent $\kappa$", l_fam=r"$n_s=0.9682$ family", l_min=r"$\frac{2}{3}(1-n_s)$", l_p48="Paper 48 reading",
                t2b="Only steep terms recover in time", x2b=r"$\Delta N_k$ from mode exit to the wall",
                y2b=r"required $\ln(L_{\rm exit}/L)$")}

for lang, t in T.items():
    dec = "," if lang == "tr" else "."
    # ---------------- Şekil 1
    # Methods: fig1_tr.png, fig1_en.png
    # 1. Planck 2018 profile Δχ²(b) of the blue-remnant amplitude b (Paper 48 v2, mavi48_profil.json), splined.
    # 2. b(N_b) = A e^{−(N_b−10.38)/3} with A = 0.02072 (closed branch) and 0.02459 (open branch, Assumption K; acikdal51).
    # 3. |Ω_K| = e^{−2(N_b − 5.851)}; DESI DR2 IV + CMB, 10³Ω_K = 2.1 ± 1.1, added as a Gaussian χ².
    # 4. Total χ² minus flat ΛCDM (b = 0, Ω_K = 0); approximate, since the Planck profile assumes flatness.
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8))
    for lab, col, ll in [("closed", C_CL, t["l_cl"]), ("open", C_OP, t["l_op"])]:
        b, OK, d = br[lab]; ok = np.isfinite(d)
        ax[0].plot(np.abs(OK[ok]), d[ok], color=col, lw=1.6, label=ll)
        ax[1].plot(N, b, color=col, lw=1.6, label=ll)
    ax[0].axhline(0, color=C_GREY, lw=0.8, ls=":")
    ax[0].set_xscale("log"); ax[0].set_xlim(1e-9, 1e-2); ax[0].set_ylim(-2.5, 8)
    ax[0].set_xlabel(t["x1a"]); ax[0].set_ylabel(t["y1a"]); ax[0].set_title(t["t1a"], fontsize=8)
    ax[0].legend(loc="upper left")
    ax[1].axhline(0.039, color=C_REF, lw=0.9, ls="--"); ax[1].text(18.5, 0.0405, t["l_pl"], color=C_REF, fontsize=7, ha="center", va="bottom")
    ax[1].set_xlim(8.2, 22); ax[1].set_ylim(0, 0.055)
    ax[1].set_xlabel(t["x1b"]); ax[1].set_ylabel(t["y1b"]); ax[1].set_title(t["t1b"], fontsize=8)
    for a_, L in zip(ax, "ab"): a_.text(-0.16, 1.04, L, transform=a_.transAxes, fontweight="bold", fontsize=10)
    if lang == "tr":
        ax[0].yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, p: f"{v:g}".replace(".", ",")))
        ax[1].xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, p: f"{v:g}".replace(".", ",")))
        ax[1].yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, p: f"{v:g}".replace(".", ",")))
    fig.tight_layout(); fig.savefig(os.path.join(outdir, f"fig1_{lang}.png")); plt.close(fig)

    # ---------------- Şekil 2
    # Methods: fig2_tr.png, fig2_en.png
    # 1. Tilted attractors V = −s^{−n} t^{−m} with n_s = 0.9682 (axion tilt formula); each run from the attractor to the wall and past it (bag51).
    # 2. κ read after the last wall contact in the collision limit; dashed line (2/3)(1 − n_s).
    # 3. Right: s-independent term −D t^{−m} at ratio f₀ = 1e-3 to the one-loop term at mode exit; required ln(L_exit/L) where |κ| < 0.02 (mekanizma51).
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8))
    ax[0].plot(fam[:, 0], fam[:, 1], "o-", color=C_CL, ms=3.5, lw=1.4, label=t["l_fam"])
    ax[0].plot([0], [fam[0, 1]], "s", color=C_REF, ms=5, label=t["l_p48"])
    ax[0].axhline(KMIN, color=C_REF, lw=0.9, ls="--", label=t["l_min"])
    ax[0].set_yscale("log"); ax[0].set_xlim(-1, 31); ax[0].set_ylim(0.015, 0.7)
    ax[0].set_yticks([0.02, 0.05, 0.1, 0.2, 0.5]); ax[0].yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax[0].yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, p: (f"{v:g}".replace(".", ",") if lang == "tr" else f"{v:g}")))
    ax[0].set_xlabel(t["x2a"]); ax[0].set_ylabel(t["y2a"]); ax[0].set_title(t["t2a"], fontsize=8); ax[0].legend(loc="upper right")
    cols = {6: C_REF, 9: "#d08c2e", 12: C_CL, 18: "#4a8c5c"}
    for m_, col in cols.items():
        ax[1].plot(dNk, hier[m_], "o-", color=col, ms=3.5, lw=1.4)
        ax[1].text(dNk[-1] + 1.0, hier[m_][-1], f"m = {m_}", color=col, fontsize=7, va="center")
    ax[1].axhline(0, color=C_GREY, lw=0.8, ls=":")
    ax[1].set_xlim(8, 52); ax[1].set_xlabel(t["x2b"]); ax[1].set_ylabel(t["y2b"]); ax[1].set_title(t["t2b"], fontsize=8)
    for a_, L in zip(ax, "ab"): a_.text(-0.16, 1.04, L, transform=a_.transAxes, fontweight="bold", fontsize=10)
    if lang == "tr":
        ax[0].xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, p: f"{v:g}"))
        for a_ in [ax[1]]:
            a_.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, p: f"{v:g}".replace(".", ",")))
            a_.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, p: f"{v:g}".replace(".", ",")))
    fig.tight_layout(); fig.savefig(os.path.join(outdir, f"fig2_{lang}.png")); plt.close(fig)
print("şekiller:", outdir)
