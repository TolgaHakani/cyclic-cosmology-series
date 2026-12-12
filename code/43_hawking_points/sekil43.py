"""Paper 43 - Figure 1 (EN, TR).
(a) Significance of the brightest Hawking point against total noise (CMB plus
    the sea of overlapping points, sea at 10-20% of the CMB rms), for point
    weights growing as M^p; look-elsewhere thresholds dashed.
(b) Largest share of late Hawking radiation in the next aeon allowed by
    Delta N_eff (democratic emission, N pairs), against the share implied by the
    Meissner-Penrose normalisation in identical-aeon gluing, eps/(1+eps) with
    eps = 0.58-1.34 (Hawking energy / CMB), i.e. 0.37-0.57.
Numbers from hawking_nokta.py and ortak_kd.py (hard-coded below).
Usage: python sekil43.py OUTDIR
"""
import sys
import numpy as np
import matplotlib.pyplot as plt
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from ortak_kd import fmax

# brightest/sea ratio from hawking_nokta.py (truncated sea)
P = [1, 2, 3, 4]
RATIO = {"light": [1.1, 7.9, 20.9, 36.1], "acoustic": [2.8, 18.4, 45.6, 75.2]}
THR = {"light": 4.29, "acoustic": 4.59}

T = {"en": dict(xa="weight exponent $p$ (point energy $\\propto M^p$)", ya="brightest point (σ, total noise)",
                ta="A single bright point needs $p\\gtrsim3$", lc="light-cone radius", ac="acoustic radius",
                xb="pairs $N$", yb="share of Hawking radiation in next aeon",
                tb="The crossover cannot run on it", now="$\\Delta N_{\\rm eff}<0.28$", s4="CMB-S4",
                mp="Meissner–Penrose normalisation"),
     "tr": dict(xa="ağırlık üssü $p$ (nokta enerjisi $\\propto M^p$)", ya="en parlak nokta (σ, toplam gürültü)",
                ta="Tek parlak nokta $p\\gtrsim3$ ister", lc="ışık konisi yarıçapı", ac="akustik yarıçap",
                xb="çift sayısı $N$", yb="sonraki aeonda Hawking ışıması payı",
                tb="Geçiş onunla yürüyemez", now="$\\Delta N_{\\rm eff}<0{,}28$", s4="CMB-S4",
                mp="Meissner–Penrose normalizasyonu")}


def draw(lang, outdir, style=None):
    L = T[lang]
    if style:
        style()
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw=dict(wspace=0.4))
    for key, col, lab in [("light", "#1f5fa8", L["lc"]), ("acoustic", "#7a3f00", L["ac"])]:
        r = np.array(RATIO[key])
        lo, hi = r*0.1/np.sqrt(1.01), r*0.2/np.sqrt(1.04)
        a.fill_between(P, lo, hi, color=col, alpha=0.25, lw=0)
        a.plot(P, (lo+hi)/2, "o-", color=col, ms=4, lw=1.2, label=lab)
        a.axhline(THR[key], color=col, ls="--", lw=0.9)
    a.set_yscale("log"); a.set_xticks(P); a.set_ylim(0.08, 20)
    a.set_yticks([0.1, 1, 10]); a.set_yticklabels(["0.1" if lang == "en" else "0,1", "1", "10"])
    a.set_xlabel(L["xa"]); a.set_ylabel(L["ya"]); a.set_title(L["ta"], loc="left")
    a.legend(fontsize=7, loc="upper left")
    Ns = np.array([1, 2, 3, 5, 10])
    b.axhspan(0.37, 0.57, color="0.85", lw=0)
    b.text(1.2, 0.43, L["mp"], fontsize=7, color="0.25")
    b.plot(Ns, [fmax(n, 0.28) for n in Ns], "o-", color="#c46a00", ms=4, lw=1.2, label=L["now"])
    b.plot(Ns, [fmax(n, 0.06) for n in Ns], "s--", color="#7a3f00", ms=4, lw=1.2, label=L["s4"])
    b.set_yscale("log"); b.set_ylim(5e-3, 1.0); b.set_xticks(Ns)
    b.set_yticks([0.01, 0.1, 1]); b.set_yticklabels(["0.01" if lang == "en" else "0,01", "0.1" if lang == "en" else "0,1", "1"])
    b.set_xlabel(L["xb"]); b.set_ylabel(L["yb"]); b.set_title(L["tb"], loc="left")
    b.legend(fontsize=7, loc="center right")
    for ax, l in [(a, "a"), (b, "b")]:
        ax.text(-0.31, 1.06, l, transform=ax.transAxes, fontweight="bold", fontsize=10)
    out = f"{outdir}/fig1_{lang}.png"
    fig.savefig(out, dpi=400, bbox_inches="tight")
    return fig, out


if __name__ == "__main__":
    for lang in ("en", "tr"):
        f, o = draw(lang, sys.argv[1] if len(sys.argv) > 1 else ".")
        plt.close(f); print("saved", o)
