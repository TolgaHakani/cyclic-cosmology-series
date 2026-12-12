# -*- coding: utf-8 -*-
"""sekil50.py — Makale 50 şekilleri (TR ve EN). Veriler betik çıktılarından okunur:
enflasyon50_cikti.txt (kök bulma), eylem50_cikti.txt (Re S_E). Ekpirotik dal: Makale 48'in bağımsız ayarı (yarat48_ekp_cikti.txt)."""
import re, numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import os
K = (os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "/home/claude/m50/kod") + "/"
def roots():
    rows = []
    for ln in open(K + "enflasyon50_cikti.txt", encoding="utf-8"):
        m = re.match(r"\s+(0\.\d+)\s+(\d\.\d+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([+-][\d.e+-]+)", ln)
        if m and "(1)" not in ln:
            eps, c, r18 = float(m.group(1)), float(m.group(2)), float(m.group(5))
            rows.append((eps, c, r18))
        if ln.startswith("(2)"): break
    return np.array(rows)
def ekp48():
    out = []
    for ln in open(K + "yarat48_ekp_cikti.txt", encoding="utf-8"):
        m = re.match(r"\s+ε =\s+([\d.]+): φI\* = ([+-]?[\d.]+);", ln)
        if m: out.append((float(m.group(1)), float(m.group(2))))
    return np.array(out)
def action():
    rows = []
    for ln in open(K + "eylem50_cikti.txt", encoding="utf-8"):
        m = re.match(r"\s+(0\.\d+)\s+A\s+([+-][\d.]+)\s+([+-][\d.]+)\s+([+-][\d.]+)\s+([+-][\d.]+)\s+([+-][\d.]+|\+nan)", ln)
        if m:
            rows.append((float(m.group(1)), float(m.group(4)), float(m.group(6)) if "nan" not in m.group(6) else np.nan))
    return np.array(rows)

def draw(lang, apply_figure_style, panel_letter, render_check):
    T = {"tr": dict(eps="ε", y1=r"$c\,\phi^I_{\rm SP}/\pi$", ttl1="Enflasyon: $V=+e^{-c\\phi}$, $\\epsilon<1$",
                    ttl2="Ekpiroz: $V=-e^{-c\\phi}$, $\\epsilon>3$", form="kapalı biçim $\\epsilon/(1-\\epsilon)$",
                    sr="yavaş yuvarlanma $\\epsilon$", this="bu çalışma (kök bulma)", p48="Makale 48 (bağımsız ayar)",
                    bl="Battarra–Lehners 2014", leh="Lehners 2015", ghmm="Garay ve ark. 1991 (tam)",
                    y2=r"Re $S_E$  ($|V_{\rm SP}|=1$)", y3=r"$R=\mathrm{Re}\,S_E/(4\pi^2\cos\frac{\pi\epsilon}{1-\epsilon})$",
                    ds="de Sitter $-12\\pi^2$", form2="kapalı biçim $-\\epsilon/(\\epsilon-1)$"),
         "en": dict(eps="ε", y1=r"$c\,\phi^I_{\rm SP}/\pi$", ttl1="Inflation: $V=+e^{-c\\phi}$, $\\epsilon<1$",
                    ttl2="Ekpyrosis: $V=-e^{-c\\phi}$, $\\epsilon>3$", form="closed form $\\epsilon/(1-\\epsilon)$",
                    sr="slow roll $\\epsilon$", this="this work (root finding)", p48="Paper 48 (independent tuning)",
                    bl="Battarra–Lehners 2014", leh="Lehners 2015", ghmm="Garay et al. 1991 (exact)",
                    y2=r"Re $S_E$  ($|V_{\rm SP}|=1$)", y3=r"$R=\mathrm{Re}\,S_E/(4\pi^2\cos\frac{\pi\epsilon}{1-\epsilon})$",
                    ds="de Sitter $-12\\pi^2$", form2="closed form $-\\epsilon/(\\epsilon-1)$")}[lang]
    apply_figure_style(sizes=(9, 8, 7))
    R = roots(); E = ekp48(); A = action()
    # ---- Şekil 1
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0), gridspec_kw=dict(width_ratios=[1.25, 1]))
    e = np.linspace(0.0, 0.83, 400)
    ax[0].plot(e, e/(1 - e), color="0.2", lw=1.2, label=T["form"], zorder=1)
    ax[0].plot(e, e, color="0.6", lw=1.0, ls="--", label=T["sr"], zorder=1)
    ax[0].plot(R[:, 0], R[:, 1]*R[:, 2]/np.pi, "o", ms=4, mfc="#1f5fa8", mec="white", mew=0.6, label=T["this"], zorder=3)
    ax[0].plot([1/18], [(1/3)*0.5544/np.pi], "s", ms=5, mfc="none", mec="#c0392b", mew=1.1, label=T["leh"], zorder=4)
    ax[0].plot([1/3], [0.5], "D", ms=5, mfc="none", mec="#2e7d32", mew=1.1, label=T["ghmm"], zorder=4)
    ax[0].axvline(0.5, color="0.85", lw=0.8, zorder=0)
    ax[0].set_xlabel(r"$\epsilon=c^2/2$"); ax[0].set_ylabel(T["y1"]); ax[0].set_title(T["ttl1"])
    ax[0].set_xlim(0, 0.84); ax[0].set_ylim(0, 4.3)
    ax[0].legend(loc="upper left", fontsize=7)
    e2 = np.linspace(3.0, 11, 300)
    ax[1].plot(e2, -e2/(e2 - 1), color="0.2", lw=1.2, label=T["form2"])
    c48 = np.sqrt(2*E[:, 0])
    ax[1].plot(E[:, 0], c48*E[:, 1]/np.pi, "o", ms=4, mfc="#1f5fa8", mec="white", mew=0.6, label=T["p48"])
    ax[1].plot([4.0, 4.5], [np.sqrt(8)*(-1.481)/np.pi, 3*(-1.346)/np.pi], "s", ms=5, mfc="none", mec="#c0392b", mew=1.1, label=T["bl"])
    ax[1].set_xlabel(r"$\epsilon=c^2/2$"); ax[1].set_title(T["ttl2"])
    ax[1].set_xlim(3, 11); ax[1].set_ylim(-1.55, -1.05)
    ax[1].legend(loc="lower right", fontsize=7)
    panel_letter(ax[0], "a"); panel_letter(ax[1], "b")
    fig.tight_layout()
    import os; os.makedirs("p50", exist_ok=True); f1 = f"p50/fig1_{lang}.png"; fig.savefig(f1)
    chk1 = render_check(fig, bbox_inches="tight", final_width_in=7.2, min_pt=7)
    plt.close(fig)
    # ---- Şekil 2
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9))
    m = np.isfinite(A[:, 1])
    ax[0].axhline(0, color="0.8", lw=0.8)
    ax[0].plot(A[:, 0], A[:, 1], "o-", color="#1f5fa8", ms=4, lw=1.0, mec="white", mew=0.6)
    ax[0].plot([0], [-12*np.pi**2], "*", ms=8, color="0.3")
    ax[0].annotate(T["ds"], (0, -12*np.pi**2), xytext=(0.035, -128), fontsize=7, color="0.3")
    ax[0].set_ylim(-133, 72)
    ax[0].axvline(1/3, color="#2e7d32", lw=0.8, ls=":")
    ax[0].set_xlabel(r"$\epsilon$"); ax[0].set_ylabel(T["y2"]); ax[0].set_xlim(-0.01, 0.47)
    mm = np.isfinite(A[:, 2])
    ax[1].plot(A[mm, 0], A[mm, 2], "o-", color="#1f5fa8", ms=4, lw=1.0, mec="white", mew=0.6)
    ax[1].plot([0], [-3], "*", ms=8, color="0.3")
    ax[1].axvline(1/3, color="#2e7d32", lw=0.8, ls=":")
    ax[1].set_xlabel(r"$\epsilon$"); ax[1].set_ylabel(T["y3"]); ax[1].set_xlim(-0.01, 0.47)
    panel_letter(ax[0], "a"); panel_letter(ax[1], "b")
    fig.tight_layout()
    f2 = f"p50/fig2_{lang}.png"; fig.savefig(f2)
    chk2 = render_check(fig, bbox_inches="tight", final_width_in=7.2, min_pt=7)
    plt.close(fig)
    return f1, f2, chk1, chk2
