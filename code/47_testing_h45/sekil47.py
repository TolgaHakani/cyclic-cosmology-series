# -*- coding: utf-8 -*-
"""Makale 47 / Paper 47 — Sekiller 1-3 (EN, TR).
Sekil 1: (a) dilaton aksiyonu icin n_s(c), yorunge acisi theta = 0, 20, 28 derece; Planck/ACT/SPT bandi
         (b) tam heterotik Kahler'de b'nin suruklenmesinden gelen |alpha_s|, guclu-baglasim parametresi xi'ye karsi
Sekil 2: (a) Soltan butcesi: nufus ortalamali ayna terimi <f> icin en gec kapanma kirmizi kaymasi
         (b) ayna kompakt cisimlerinin gorunen kutleleri w'ye karsi
Sekil 3: yeniden tutusmalarin kutlecekim dalgasi taragi, iki ornek, esiklerle
Veri: tayf47b_veri.npz, soltan47_veri.npz (betikler once calistirilmali). Kullanim: python sekil47.py CIKTI_KLASORU
"""
import sys, os
import numpy as np
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import importlib.util
_spec = importlib.util.spec_from_file_location("tarak47f", os.path.join(os.path.dirname(os.path.abspath(__file__)), "tarak47.py"))

HERE = os.path.dirname(os.path.abspath(__file__))
NS, SNS = 0.9682, 0.0032
B = 2*np.sqrt(2)
C_RED, C_BLUE, C_GREY, C_GOLD = "#b03a2e", "#1f5fa8", "0.45", "#b07d12"

def ns_an(b, c):
    p = 2/c**2; n = (p - b/c)/(1 - p); return 4 - abs(2*n - 1)

T = {"en": dict(
        a1="$n_s$ for the dilaton axion", xc="steepness $c$ of the ekpyrotic potential", yns="$n_s$",
        th="$\\theta={}^\\circ$", band="CMB 1$\\sigma$", ekp="$c=\\sqrt{6}$",
        note="brane moduli ($b=0.82$) and $T$ ($b=1.63$):\n$n_s\\geq2.8$ for every $c>\\sqrt{6}$",
        b1="Running from the exact heterotic K\\\"ahler", xxi="strong-coupling parameter $\\xi$", yal="$|\\alpha_s|$ from the drift of $b$",
        p1="Planck 1$\\sigma$", p2="Planck 2$\\sigma$", wit="today\n(Witten)",
        a2="Sołtan budget", xf="population-averaged mirror term $\\langle f\\rangle$", yz="latest switch-off redshift",
        cl="local $\\rho_{\\rm BH}$ $5.5\\times10^5$", lm="Liepold & Ma $1.8\\times10^6$", ex="excluded",
        uhz="UHZ1-like", qso="QSO1-like",
        b2="Apparent masses of mirror compact objects", xw="warp factor $w$", ym="mass in our units [$M_\\odot$]",
        nsb="mirror neutron stars", bhb="mirror black holes", mch="$M_{\\rm Ch}\\,w^2$",
        nmin="lightest cold NS", pns="proto-NS stability", lvk="LVK O4a search",
        c3="A comb of rekindling gravitational waves", xfr="frequency [Hz]", yom="$h^2\\Omega_{\\rm GW}$",
        k1="$X=3$", k2="$X=10^3$", lisa="LISA", pta="NANOGrav", neff="$\\Delta N_{\\rm eff}$ bound"),
     "tr": dict(
        a1="Dilaton aksiyonu için $n_s$", xc="ekpirotik potansiyelin dikliği $c$", yns="$n_s$",
        th="$\\theta={}^\\circ$", band="KMA 1$\\sigma$", ekp="$c=\\sqrt{6}$",
        note="bran modülleri ($b=0{,}82$) ve $T$ ($b=1{,}63$):\nher $c>\\sqrt{6}$ için $n_s\\geq2{,}8$",
        b1="Tam heterotik Kähler'den akış", xxi="güçlü bağlaşım parametresi $\\xi$", yal="$b$ sürüklenmesinden $|\\alpha_s|$",
        p1="Planck 1$\\sigma$", p2="Planck 2$\\sigma$", wit="bugün\n(Witten)",
        a2="Sołtan bütçesi", xf="nüfus ortalamalı ayna terimi $\\langle f\\rangle$", yz="en geç kapanma kırmızıya kayması",
        cl="yerel $\\rho_{\\rm KD}$ $5{,}5\\times10^5$", lm="Liepold ve Ma $1{,}8\\times10^6$", ex="dışlanır",
        uhz="UHZ1 benzeri", qso="QSO1 benzeri",
        b2="Ayna kompakt cisimlerinin görünen kütleleri", xw="bükülme çarpanı $w$", ym="bizim birimlerimizde kütle [$M_\\odot$]",
        nsb="ayna nötron yıldızları", bhb="ayna kara delikleri", mch="$M_{\\rm Ch}\\,w^2$",
        nmin="en hafif soğuk NY", pns="proto-NY kararlılığı", lvk="LVK O4a araması",
        c3="Yeniden tutuşmaların kütleçekim dalgası tarağı", xfr="frekans [Hz]", yom="$h^2\\Omega_{\\rm GW}$",
        k1="$X=3$", k2="$X=10^3$", lisa="LISA", pta="NANOGrav", neff="$\\Delta N_{\\rm eff}$ sınırı")}

def fmt(lang, x, nd=2):
    s = f"{x:.{nd}f}"; return s.replace(".", "{,}") if lang == "tr" else s

def fig1(lang, outdir):
    L = T[lang]
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.0), gridspec_kw=dict(wspace=0.34))
    cs = np.linspace(2.40, 3.0, 600)
    a.axhspan(NS - SNS, NS + SNS, color="0.85", lw=0, label=L["band"])
    for th, col in ((0, C_BLUE), (20, C_GOLD), (28, C_RED)):
        be = B*np.cos(np.radians(th))
        y = np.array([ns_an(be, c) for c in cs]); y[cs < np.sqrt(6)] = np.nan
        a.plot(cs, y, color=col, lw=1.4, label=L["th"].replace("{}", str(th)))
    a.axvline(np.sqrt(6), color=C_GREY, ls=":", lw=1.0)
    a.text(np.sqrt(6) + 0.01, 0.885, L["ekp"], fontsize=7, color=C_GREY)
    a.set_xlim(2.40, 3.0); a.set_ylim(0.88, 1.08)
    a.set_xlabel(L["xc"]); a.set_ylabel(L["yns"]); a.set_title(L["a1"], loc="left", fontsize=9)
    a.legend(fontsize=6.5, loc="lower right", frameon=False)
    d = np.load(os.path.join(HERE, "tayf47b_veri.npz"))
    xi, al = d["xi"], np.abs(d["alpha"])
    m = (xi > 2e-3) & (al > 1e-5)
    b.loglog(xi[m], al[m], color=C_BLUE, lw=1.5)
    b.axhline(0.0067, color=C_GREY, ls="--", lw=0.9); b.axhline(0.018, color=C_GREY, ls=":", lw=0.9)
    b.text(2.2e-3, 0.0067*1.15, L["p1"], fontsize=6.5, color=C_GREY)
    b.text(2.2e-3, 0.018*1.15, L["p2"], fontsize=6.5, color=C_GREY)
    b.axvspan(0.5, 0.95, color="#f2dcd6", lw=0)
    b.text(0.52, 2e-4, L["wit"], fontsize=6.5, color=C_RED)
    b.set_xlim(2e-3, 0.95); b.set_ylim(1e-5, 3)
    b.set_xlabel(L["xxi"]); b.set_ylabel(L["yal"]); b.set_title(L["b1"], loc="left", fontsize=9)
    a.text(-0.16, 1.04, "a", transform=a.transAxes, fontweight="bold"); b.text(-0.18, 1.04, "b", transform=b.transAxes, fontweight="bold")
    fn = os.path.join(outdir, f"fig1_{lang}.png"); fig.savefig(fn, dpi=300, bbox_inches="tight"); return fig, fn

def fig2(lang, outdir):
    L = T[lang]
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.0), gridspec_kw=dict(wspace=0.34))
    d = np.load(os.path.join(HERE, "soltan47_veri.npz"))
    f0 = d["f0"]
    a.semilogx(f0, d["z_klasik"], color=C_BLUE, lw=1.5, marker="o", ms=2.5, label=L["cl"])
    a.semilogx(f0, d["z_lm"], color=C_GOLD, lw=1.5, marker="o", ms=2.5, label=L["lm"])
    a.fill_between(f0, 0, d["z_klasik"], color="0.9", lw=0)
    a.text(1.15, 2.5, L["ex"], fontsize=7, color=C_GREY)
    a.plot([1.0], [10.3], marker="*", color=C_RED, ms=7, ls="none"); a.text(0.12, 9.6, L["uhz"], fontsize=6.5, color=C_RED)
    a.plot([0.05], [7.04], marker="D", color=C_RED, ms=4, ls="none"); a.text(0.0165, 8.0, L["qso"], fontsize=6.5, color=C_RED)
    a.set_xlim(3e-3, 3); a.set_ylim(0, 13)
    a.set_xlabel(L["xf"]); a.set_ylabel(L["yz"]); a.set_title(L["a2"], loc="left", fontsize=9)
    a.legend(fontsize=6.3, loc="upper left", frameon=False)
    w = np.linspace(0.15, 0.40, 200)
    b.fill_between(w, 1.17*w**2, 2.3*w**2, color=C_BLUE, alpha=0.35, lw=0, label=L["nsb"])
    b.fill_between(w, 2.5*w**2, 40*w**2, color=C_GREY, alpha=0.25, lw=0, label=L["bhb"])
    b.plot(w, 1.458*w**2, color=C_BLUE, lw=1.0, ls="--", label=L["mch"])
    b.axhspan(0.2, 1.0, color=C_GOLD, alpha=0.12, lw=0)
    b.text(0.318, 0.42, L["lvk"], fontsize=6.5, color=C_GOLD)
    b.axhline(0.09, color=C_RED, ls=":", lw=1.0); b.text(0.33, 0.075, L["nmin"], fontsize=6.3, color=C_RED)
    b.axhline(0.85, color=C_RED, ls="--", lw=0.9); b.text(0.30, 1.03, L["pns"], fontsize=6.3, color=C_RED)
    b.axvspan(0.21, 0.347, color="0.5", alpha=0.07, lw=0)
    b.set_yscale("log"); b.set_xlim(0.15, 0.40); b.set_ylim(0.02, 10)
    b.set_xlabel(L["xw"]); b.set_ylabel(L["ym"]); b.set_title(L["b2"], loc="left", fontsize=9)
    b.legend(fontsize=6.3, loc="upper left", frameon=False)
    a.text(-0.16, 1.04, "a", transform=a.transAxes, fontweight="bold"); b.text(-0.2, 1.04, "b", transform=b.transAxes, fontweight="bold")
    fn = os.path.join(outdir, f"fig2_{lang}.png"); fig.savefig(fn, dpi=300, bbox_inches="tight"); return fig, fn

def fig3(lang, outdir):
    L = T[lang]
    tk = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(tk)
    fig, ax = plt.subplots(figsize=(5.2, 3.2))
    f = np.logspace(-10, 1, 1200)
    S = lambda x: 2*x**3/(1 + x**4)
    for X, col, lab in ((3.0, C_BLUE, L["k1"]), (1e3, C_RED, L["k2"])):
        pk = tk.comb(0.2, [1e6, X, X], 1e4)
        tot = sum(O*S(f/fp) for _, fp, O in pk)
        ax.loglog(f, tot, color=col, lw=1.4, label=lab)
        for _, fp, O in pk:
            ax.plot([fp], [O], marker="o", ms=3, color=col)
    ax.plot([1e-4, 1e-1], [1e-12, 1e-12], color=C_GREY, lw=2.0); ax.text(2e-4, 2e-12, L["lisa"], fontsize=7, color=C_GREY)
    ax.plot([1/3.15576e7], [3.62e-9], marker="s", ms=4, color=C_GOLD, ls="none"); ax.text(4e-8, 4e-9, L["pta"], fontsize=7, color=C_GOLD)
    ax.axhline(6.0e-7, color=C_GREY, ls=":", lw=1.0); ax.text(1.5e-10, 8e-7, L["neff"], fontsize=7, color=C_GREY)
    ax.set_xlim(1e-10, 10); ax.set_ylim(1e-17, 1e-5)
    ax.set_xlabel(L["xfr"]); ax.set_ylabel(L["yom"]); ax.set_title(L["c3"], loc="left", fontsize=9)
    ax.legend(fontsize=7, loc="upper right", frameon=False, bbox_to_anchor=(1.0, 0.86))
    fn = os.path.join(outdir, f"fig3_{lang}.png"); fig.savefig(fn, dpi=300, bbox_inches="tight"); return fig, fn

if __name__ == "__main__":
    outdir = sys.argv[1] if len(sys.argv) > 1 else "."
    for lang in ("en", "tr"):
        for fn in (fig1, fig2, fig3):
            fig, _ = fn(lang, outdir); plt.close(fig)
