"""Paper 45 - Figure 1 (EN, TR). The Rekindled Universe (H45).
(a) Three stages within one aeon: protopyrosis (the two boundary branes collide, both are
    heated), peel-off (a bulk brane leaves the positive-tension mirror brane), anazopyrosis
    (the bulk brane hits our negative-tension brane: only our sector is heated).
(b) Delta N_eff against the warp w: two-brane radion channel with our sector on the positive-
    tension brane, symmetric three-brane variant (stabilised kick, mostly into the mirror),
    and the bound C w^4 of the surviving orientation (Standard-Model-like mirror, C = 7.40);
    2026 bound 0.107.
Numbers recomputed from kararli_tekme.py.  Usage: python sekil45.py OUTDIR
"""
import sys
import numpy as np
import matplotlib.pyplot as plt
sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from kararli_tekme import sim

C = (8/7)*(11/4)**(4/3) + 3
RED, BLUE, GREY = "#b03a2e", "#1f5fa8", "0.35"
T = {"en": dict(ta="One aeon of the rekindled universe",
                s1="1  protopyrosis", s2="2  peel-off", s3="3  anazopyrosis",
                ours="ours", mir="mirror", hot="hot", cold="cold", both="both hot,\nlater diluted",
                tb="Only our negative-tension brane may be rekindled",
                xb="warp factor $w$", yb="$\\Delta N_{\\rm eff}$",
                c1="two branes, us UV", c2="symmetric copy, us UV", c3="rekindled, us IR (bound, $C=7.40$)",
                lim="2026 bound"),
     "tr": dict(ta="Yeniden tutuşan evrende bir çağ",
                s1="1  protopyrosis", s2="2  kopma", s3="3  anazopyrosis",
                ours="bizim", mir="ayna", hot="sıcak", cold="soğuk", both="ikisi de sıcak,\nsonra seyrelir",
                tb="Yalnız negatif gerilimli branımız yeniden tutuşabilir",
                xb="bükülme çarpanı $w$", yb="$\\Delta N_{\\rm eff}$",
                c1="iki bran, biz UV", c2="simetrik kopya, biz UV", c3="yeniden tutuşma, biz IR (sınır, $C=7{,}40$)",
                lim="2026 sınırı")}


def draw(lang, outdir, style=None):
    L = T[lang]
    if style:
        style()
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.2), gridspec_kw=dict(wspace=0.30, width_ratios=[1.05, 1]))
    a.set_xlim(0, 12); a.set_ylim(0, 10); a.axis("off")
    rows = [8.3, 5.0, 1.7]
    for y, s in zip(rows, (L["s1"], L["s2"], L["s3"])):
        a.text(0.0, y + 1.25, s, fontsize=7.5, fontweight="bold", va="center")
    # 1 protopyrosis
    y = rows[0]
    a.plot([4.9, 4.9], [y - 0.9, y + 0.9], color=RED, lw=2.4)
    a.plot([5.5, 5.5], [y - 0.9, y + 0.9], color=BLUE, lw=2.4)
    a.text(4.6, y, L["ours"], fontsize=6.5, ha="right", va="center")
    a.text(5.8, y, L["mir"], fontsize=6.5, ha="left", va="center")
    a.text(8.0, y, L["both"], fontsize=6.5, va="center", color=GREY)
    # 2 peel-off
    y = rows[1]
    a.plot([1.6, 1.6], [y - 0.9, y + 0.9], color=RED, lw=2.4)
    a.plot([9.6, 9.6], [y - 0.9, y + 0.9], color=BLUE, lw=2.4)
    a.plot([8.6, 8.6], [y - 0.9, y + 0.9], color=GREY, lw=1.3)
    a.annotate("", xy=(6.3, y), xytext=(8.3, y), arrowprops=dict(arrowstyle="->", color=GREY, lw=1.1))
    a.text(1.3, y, "$-$", fontsize=8, ha="right", va="center", color=RED)
    a.text(9.9, y, "$+$", fontsize=8, ha="left", va="center", color=BLUE)
    # 3 anazopyrosis
    y = rows[2]
    a.plot([1.6, 1.6], [y - 0.9, y + 0.9], color=RED, lw=3.6)
    a.plot([9.6, 9.6], [y - 0.9, y + 0.9], color=BLUE, lw=2.2)
    a.text(2.0, y, L["hot"], fontsize=7, color=RED, va="center")
    a.text(9.2, y, L["cold"], fontsize=7, color=BLUE, va="center", ha="right")
    a.set_title(L["ta"], loc="left", fontsize=9)
    # (b)
    w = np.linspace(0.2, 0.46, 60)
    b.axhline(0.107, color="0.25", lw=0.9, ls="--")
    b.text(0.205, 0.125, L["lim"], fontsize=6.5, color="0.25")
    b.plot(w, C/w**4, color="#7a3f00", lw=1.4, label=L["c1"])
    ws = np.linspace(0.2, 0.46, 9)
    lo = np.array([sim(x, 0.1) for x in ws]); hi = np.array([sim(x, 100) for x in ws])
    b.fill_between(ws, C*lo/(1-lo), C*hi/(1-hi), color="#c46a00", alpha=0.45, lw=0, label=L["c2"])
    b.plot(w, C*w**4, color=BLUE, lw=1.6, label=L["c3"])
    wm=(0.107/C)**0.25; b.plot([wm, wm], [5e-3, 0.107], color=BLUE, lw=0.8, ls=":")
    b.set_yscale("log"); b.set_xlim(0.2, 0.46); b.set_ylim(5e-3, 1e4)
    b.set_yticks([1e-2, 1e-1, 1, 1e1, 1e2, 1e3, 1e4])
    tl = ["0.01", "0.1", "1", "10", "100", "$10^3$", "$10^4$"]
    b.set_yticklabels([t.replace(".", ",") if lang == "tr" else t for t in tl])
    xt = [0.2, 0.25, 0.3, 0.35, 0.4, 0.45]
    b.set_xticks(xt); b.set_xticklabels([f"{v:.2f}".replace(".", ",") if lang == "tr" else f"{v:.2f}" for v in xt])
    b.set_xlabel(L["xb"]); b.set_ylabel(L["yb"]); b.set_title(L["tb"], loc="left", fontsize=9)
    b.legend(fontsize=6.3, loc="center right", bbox_to_anchor=(1.0, 0.64), frameon=False)
    for ax, l in [(a, "a"), (b, "b")]:
        ax.text(-0.06 if ax is a else -0.22, 1.06, l, transform=ax.transAxes, fontweight="bold", fontsize=10)
    out = f"{outdir}/fig1_{lang}.png"
    fig.savefig(out, dpi=400, bbox_inches="tight")
    return fig, out


if __name__ == "__main__":
    for lang in ("en", "tr"):
        f, o = draw(lang, sys.argv[1] if len(sys.argv) > 1 else ".")
        plt.close(f); print("saved", o)
