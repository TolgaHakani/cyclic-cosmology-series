"""Paper 41 - Figure 1 (EN and TR).
(a) warp b(z) between two pairs: clock rates differ by the gravitational
    redshift along z; (b) where a neighbouring pair is allowed.
Usage: python sekil41.py OUTDIR   (helpers of the figure-style skill optional)
"""
import sys
import numpy as np
import matplotlib.pyplot as plt

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from testler import d1_max, omega_max_neff  # noqa: E402

TXT = {
 "en": dict(z="position along the pair dimension $z$ ($1/\\kappa$)", b="warp factor $b(z)$ (clock rate)",
            ta="Clocks differ by the warp", ours="our pair", other="neighbour",
            xo="clock-rate ratio $\\omega$ (neighbour / ours)", yd="our distance from warp minimum $d_1$ ($1/\\kappa$)",
            tb="Where a neighbouring pair can sit", ew="Eöt-Wash: fifth force\n($\\alpha=\\omega^3\\geq1$)",
            n1="$N_{\\rm eff}$, hot ($x=1$)", n2="$N_{\\rm eff}$, $x=0.5$", inv="slower neighbours:\n$\\alpha=\\omega^3\\ll1$"),
 "tr": dict(z="çift boyutu boyunca konum $z$ ($1/\\kappa$)", b="eğrilme çarpanı $b(z)$ (saat hızı)",
            ta="İki çiftin saatleri eğrilme kadar farklı", ours="bizim çift", other="komşu",
            xo="saat hızı oranı $\\omega$ (komşu / biz)", yd="eğrilme minimumuna uzaklığımız $d_1$ ($1/\\kappa$)",
            tb="Komşu bir çift nerede olabilir", ew="Eöt-Wash: beşinci kuvvet\n($\\alpha=\\omega^3\\geq1$)",
            n1="$N_{\\rm eff}$, sıcak ($x=1$)", n2="$N_{\\rm eff}$, $x=0{,}5$", inv="yavaş komşular:\n$\\alpha=\\omega^3\\ll1$"),
}


def draw(lang, outdir, style=None):
    T = TXT[lang]
    if style:
        style()
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw=dict(wspace=0.38))
    d1, d2 = 3.0, 1.8
    z = np.linspace(-d1, d2, 400)
    bz = np.cosh(z) / np.cosh(d1)
    a.plot(z, bz, color="0.15", lw=1.4)
    a.plot([-d1], [1.0], "o", color="#1f5fa8", ms=7, zorder=3)
    a.plot([d2], [np.cosh(d2) / np.cosh(d1)], "o", color="#c46a00", ms=7, zorder=3)
    om = np.cosh(d2) / np.cosh(d1)
    a.annotate(T["ours"] + "\n$b=1$", (-d1, 1.0), (-d1 + 0.35, 0.78), fontsize=8, color="#1f5fa8")
    oms = f"{om:.2f}" if lang == "en" else f"{om:.2f}".replace(".", "{,}")
    a.annotate(T["other"] + f"\n$b=\\omega={oms}$", (d2, om), (d2 - 1.9, om + 0.22), fontsize=8, color="#c46a00")
    a.set_xlabel(T["z"]); a.set_ylabel(T["b"]); a.set_title(T["ta"], loc="left")
    a.set_ylim(0, 1.12); a.margins(x=0.04)

    om = np.logspace(-3, 3, 300)
    kap = 1e19 * 1e9
    dmax = d1_max(kap, om)
    b.fill_between(om[om >= 1], dmax[om >= 1], 40, color="0.80", lw=0)
    b.plot(om[om >= 1], dmax[om >= 1], color="0.35", lw=1)
    b.text(12, 33.5, T["ew"], fontsize=7, color="0.25")
    for x, lab, ls in [(1.0, T["n1"], "-"), (0.5, T["n2"], "--")]:
        w = omega_max_neff(x)
        b.axvspan(w, 1e3, color="#c46a00", alpha=0.10 if x == 1 else 0.0, lw=0)
        b.axvline(w, color="#c46a00", lw=1.1, ls=ls)
        b.text(w * 0.82, 3 + (6 if x == 0.5 else 0), lab, fontsize=7, color="#8a4a00", ha="right")
    b.text(1.6e-3, 17, T["inv"], fontsize=7, color="#1f5fa8")
    b.set_xscale("log"); b.set_xlim(1e-3, 1e3); b.set_ylim(0, 40)
    b.set_xticks([1e-3, 1e-2, 1e-1, 1, 10, 100, 1e3])
    b.set_xticklabels(["$10^{-3}$", "$10^{-2}$", "$0.1$" if lang == "en" else "$0{,}1$", "1", "10", "$10^{2}$", "$10^{3}$"])
    b.set_xlabel(T["xo"]); b.set_ylabel(T["yd"]); b.set_title(T["tb"], loc="left")
    for ax, l in [(a, "a"), (b, "b")]:
        ax.text(-0.27, 1.06, l, transform=ax.transAxes, fontweight="bold", fontsize=10)
    out = f"{outdir}/fig1_{lang}.png"
    fig.savefig(out, dpi=400, bbox_inches="tight")
    return fig, out


if __name__ == "__main__":
    for lang in ("en", "tr"):
        f, o = draw(lang, sys.argv[1] if len(sys.argv) > 1 else ".")
        plt.close(f)
        print("saved", o)
