"""Paper 44 - Figure 1 (EN, TR).
(a) Growth factor k needed for four early black holes (k = 1: Eddington growth
    in our sector, efficiency 0.1), for light and heavy seeds, against the
    largest help the mirror can give in the 2026 H31 window (k <= 1.088).
(b) Duty cycle needed when the hole accretes with growth parameter
    G_on = (1 - eps) mdot during its active phases, D = <G>/G_on.
Numbers from gizli_buyume.py / super_eddington.py (recomputed here).
Usage: python sekil44.py OUTDIR
"""
import sys
import numpy as np
import matplotlib.pyplot as plt
sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from super_eddington import G_req, OBJ

T = {"en": dict(ta="Our sector must do the work", ya="growth factor $k$ needed",
                light="100 $M_\\odot$ seed, $z=25$", heavy="$10^5\\,M_\\odot$ seed, $z=20$",
                mir="largest mirror help", edd="Eddington, our sector",
                tb="Mildly super-Eddington phases suffice", xb="growth rate when active, $G_{\\rm on}=(1-\\epsilon)\\dot m$",
                yb="duty cycle needed", jet="jet-regulated", imp="impossible",
                u1="UHZ1, light seed", j1="J0313, light seed", u2="UHZ1, heavy seed"),
     "tr": dict(ta="İşi bizim sektörümüz yapmalı", ya="gereken büyüme çarpanı $k$",
                light="100 $M_\\odot$ tohum, $z=25$", heavy="$10^5\\,M_\\odot$ tohum, $z=20$",
                mir="aynanın en büyük katkısı", edd="Eddington, bizim sektör",
                tb="Hafif süper-Eddington evreler yeter", xb="etkin evrede büyüme hızı, $G_{\\rm on}=(1-\\epsilon)\\dot m$",
                yb="gereken görev döngüsü", jet="jet denetimli", imp="imkânsız",
                u1="UHZ1, hafif tohum", j1="J0313, hafif tohum", u2="UHZ1, ağır tohum")}
NAMES = ["UHZ1", "GN-z11", "QSO1", "J0313"]


def fmt(v, lang):
    s = f"{v:g}"
    return s.replace(".", ",") if lang == "tr" else s


def draw(lang, outdir, style=None):
    L = T[lang]
    if style:
        style()
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.0), gridspec_kw=dict(wspace=0.38))
    x = np.arange(len(OBJ))
    kl = [G_req(z, M, 100, 25)/9 for _, z, M in OBJ]
    kh = [G_req(z, M, 1e5, 20)/9 for _, z, M in OBJ]
    a.axhspan(1.0, 1.088, color="0.82", lw=0)
    a.axhline(1.0, color="0.3", lw=0.8)
    a.text(3.45, 1.12, L["mir"], fontsize=7, color="0.3", ha="right")
    a.plot(x-0.08, kl, "o", color="#1f5fa8", ms=5, label=L["light"])
    a.plot(x+0.08, kh, "s", color="#c46a00", ms=5, label=L["heavy"])
    a.set_xticks(x); a.set_xticklabels(NAMES)
    a.set_ylim(0.3, 2.3); a.set_xlim(-0.5, 3.5)
    a.set_yticks([0.5, 1, 1.5, 2]); a.set_yticklabels([fmt(v, lang) for v in (0.5, 1, 1.5, 2)])
    a.set_ylabel(L["ya"]); a.set_title(L["ta"], loc="left")
    a.legend(fontsize=7, loc="upper right")
    Gon = np.logspace(np.log10(0.8), np.log10(3000), 300)
    for g, col, ls, lab in [(G_req(10.3, 4e7, 100, 25), "#1f5fa8", "-", L["u1"]),
                            (G_req(7.64, 1.6e9, 100, 25), "#7a3f00", "--", L["j1"]),
                            (G_req(10.3, 4e7, 1e5, 20), "#c46a00", ":", L["u2"])]:
        b.plot(Gon, np.minimum(g/Gon, 9.9), ls=ls, color=col, lw=1.3, label=lab)
    b.axhspan(1, 10, color="0.88", lw=0)
    b.text(250, 2.3, L["imp"], fontsize=7, color="0.3")
    b.axvspan(0.9, 4.5, color="#f0d9c0", lw=0)
    b.text(2.0, 0.003, L["jet"], fontsize=7, color="#7a3f00", rotation=90, va="bottom", ha="center")
    b.axvline(9, color="0.3", lw=0.8)
    b.set_xscale("log"); b.set_yscale("log"); b.set_xlim(0.8, 3000); b.set_ylim(1e-3, 10)
    b.set_xticks([1, 10, 100, 1000]); b.set_xticklabels(["1", "10", "100", "1000"])
    b.set_yticks([1e-3, 1e-2, 0.1, 1, 10])
    b.set_yticklabels(["0.001" if lang == "en" else "0,001", "0.01" if lang == "en" else "0,01",
                       "0.1" if lang == "en" else "0,1", "1", "10"])
    b.set_xlabel(L["xb"]); b.set_ylabel(L["yb"]); b.set_title(L["tb"], loc="left")
    b.legend(fontsize=7, loc="lower left", bbox_to_anchor=(0.2, 0.0))
    for ax, l in [(a, "a"), (b, "b")]:
        ax.text(-0.27, 1.06, l, transform=ax.transAxes, fontweight="bold", fontsize=10)
    out = f"{outdir}/fig1_{lang}.png"
    fig.savefig(out, dpi=400, bbox_inches="tight")
    return fig, out


if __name__ == "__main__":
    for lang in ("en", "tr"):
        f, o = draw(lang, sys.argv[1] if len(sys.argv) > 1 else ".")
        plt.close(f); print("saved", o)
