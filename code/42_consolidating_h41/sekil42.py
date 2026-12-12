"""Paper 42 - Figure 1 (EN, TR).
(a) clock ratio of an untuned neighbour (t2 = 1/2) against our tension deficit,
    with the ratios at which its vacuum energy equals the observed Lambda;
(b) largest PBH energy fraction at evaporation allowed by Delta N_eff, against
    the number of pairs sharing the black holes.
Usage: python sekil42.py OUTDIR
"""
import sys
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import brentq

T = {"en": dict(xa="our tension deficit $1-t_1^2$", ya="clock ratio of an untuned neighbour $\\omega$",
                ta="A slow neighbour needs tuning", xb="pairs sharing the black holes $N$",
                yb="max. primordial black hole fraction", tb="Democratic evaporation",
                now="$\\Delta N_{\\rm eff}<0.28$ (Planck+BAO)", s4="$\\Delta N_{\\rm eff}<0.06$ (CMB-S4)"),
     "tr": dict(xa="gerilim açığımız $1-t_1^2$", ya="ayarsız bir komşunun saat oranı $\\omega$",
                ta="Yavaş komşu, ayarlı gerilimimizi ister", xb="kara delikleri paylaşan çift sayısı $N$",
                yb="en büyük ilkel kara delik payı", tb="Demokratik buharlaşma",
                now="$\\Delta N_{\\rm eff}<0{,}28$ (Planck+BAO)", s4="$\\Delta N_{\\rm eff}<0{,}06$ (CMB-S4)")}


def fmax(N, lim):
    f = lambda F: 6.25 * F * (1 - 1/(2*N)) / (1 - F + F/(2*N)) - lim
    return brentq(f, 1e-8, 0.999)


def draw(lang, outdir, style=None):
    L = T[lang]
    if style:
        style()
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw=dict(wspace=0.42))
    dfc = np.logspace(-64, 0, 400)
    a.loglog(dfc, np.sqrt(dfc / 0.75), color="0.15", lw=1.4)
    for name, M in [("QCD", 2e8), ("TeV", 1e12), ("GUT", 1e25), ("Planck", 1.22e28)]:
        w = 2.25e-3 / M
        x = w**2 * 0.75
        a.plot([x], [w], "o", color="#1f5fa8", ms=5, zorder=3)
        a.annotate(name, (x, w), (x * 30, w / 8), fontsize=7, color="#1f5fa8")
    a.set_xlabel(L["xa"]); a.set_ylabel(L["ya"]); a.set_title(L["ta"], loc="left")
    a.set_xticks([1e-60, 1e-40, 1e-20, 1]); a.set_yticks([1e-30, 1e-20, 1e-10, 1])
    a.margins(0.04)
    Ns = np.array([1, 2, 3, 5, 10])
    b.plot(Ns, [fmax(n, 0.28) for n in Ns], "o-", color="#c46a00", lw=1.2, ms=5, label=L["now"])
    b.plot(Ns, [fmax(n, 0.06) for n in Ns], "s--", color="#7a3f00", lw=1.2, ms=4, label=L["s4"])
    b.set_xlabel(L["xb"]); b.set_ylabel(L["yb"]); b.set_title(L["tb"], loc="left")
    b.set_ylim(0, 0.1); b.set_xticks(Ns)
    b.legend(fontsize=7, loc="upper right")
    for ax, l in [(a, "a"), (b, "b")]:
        ax.text(-0.27, 1.06, l, transform=ax.transAxes, fontweight="bold", fontsize=10)
    out = f"{outdir}/fig1_{lang}.png"
    fig.savefig(out, dpi=400, bbox_inches="tight")
    return fig, out


if __name__ == "__main__":
    for lang in ("en", "tr"):
        f, o = draw(lang, sys.argv[1] if len(sys.argv) > 1 else ".")
        plt.close(f); print("saved", o)
