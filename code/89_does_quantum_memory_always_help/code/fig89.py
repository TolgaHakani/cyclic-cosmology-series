"""Vector plots for Paper 89. Run python3 -B code/fig89.py figures."""
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

P0 = 0.6634677260732097
BLUE = "#126496"
ORANGE = "#BC581D"
TEXT = "#223544"
GREY = "#677684"

def draw(out, lang):
    tr = lang == "TR"
    labels = (["Dolanıklık kırılır", "Dolanıklık korunabilir", "Dolanıklık korunabilir"],
              ["Kazanç yok", "Kazanç yok", "Kazanç mümkün"]) if tr else (
              ["Entanglement broken", "Entanglement can survive", "Entanglement can survive"],
              ["No advantage", "No advantage", "Advantage possible"])
    legend = (["Zayıf ön ölçüm", "Bell ölçümü", "Klasik sınır"] if tr else
              ["Weak premeasurement", "Bell readout", "Classical bound"])
    fig = plt.figure(figsize=(16/2.54, 8.65/2.54))
    strip = fig.add_axes([.033, .842, .937, .142])
    strip.set(xlim=(0,1), ylim=(0,1))
    strip.set_axis_off()
    bounds = [0, 1/3, P0, 1]
    for i, bg in enumerate(["#E8EDF0", "#FBEBDC", "#DAEDF7"]):
        a, b = bounds[i:i+2]
        strip.axvspan(a, b, color=bg, lw=0)
        strip.text((a+b)/2, .70, labels[0][i], ha="center", va="center", fontsize=8)
        strip.text((a+b)/2, .295, labels[1][i], ha="center", va="center", fontsize=8.4,
                   fontweight="bold", color=BLUE if i==2 else TEXT)
    strip.axhline(0, lw=.75, color=GREY, clip_on=False)
    for q, s in zip(bounds, ["0", "1/3", r"$p_0$", "1"]):
        strip.plot([q,q], [0,-.10], lw=.8, color=GREY, clip_on=False)
        strip.text(q, -.19, s, ha="center", va="top", fontsize=9)
    ax = fig.add_axes([.115, .164, .85, .53])
    x = np.linspace(.658, .672, 701)
    weak = np.where(x <= 1/np.sqrt(2), (x+1/np.sqrt(1-x*x))/2, 1.5*x)
    weakline, = ax.plot(x, 1000*(weak-1), lw=1.75, color=BLUE)
    bell, = ax.plot(x, 1000*(1.5*x-1), ls=(0,(4,2)), lw=1.6, color=ORANGE)
    baseline = ax.axhline(0, color=TEXT, lw=.85, zorder=1)
    ax.set(xlim=(x[0], x[-1]), ylim=(-14,14), yticks=range(-12,13,4))
    ax.grid(axis="y", lw=.5, color="#DFE4E8")
    ax.set_axisbelow(True)
    for p, lab, color, direction in [(P0,r"$p_0$",BLUE,1),(2/3,"2/3",ORANGE,-1)]:
        ax.plot(p, 0, marker="o", markersize=5.4, color=color, mec="white", mew=.9, zorder=4)
        ax.annotate(lab, (p,0), xytext=(-6*direction,8*direction), textcoords="offset points",
                    va="bottom" if direction==1 else "top",
                    ha="right" if direction==1 else "left", color=color, fontsize=9.5)
    ax.set_xticks(np.arange(658,673,2)/1000,
                  [f"0,{i}" if tr else f"0.{i}" for i in range(658,673,2)])
    ax.set_ylabel(r"$10^3\,(S-1)$", fontsize=10, labelpad=4)
    ax.set_xlabel(("Depolarizasyon kanalının katsayısı " if tr else
                   "Depolarizing channel coefficient ")+r"$p$", fontsize=9.5, labelpad=5)
    ax.tick_params(length=3, width=.65, color=GREY, labelsize=8.3)
    ax.spines[["top","right"]].set_visible(False)
    ax.spines[["left","bottom"]].set(color=GREY, linewidth=.7)
    ax.legend([weakline,bell,baseline], legend, loc="upper left", fontsize=8.3, frameon=False,
              handlelength=2.3, handletextpad=.65, labelspacing=.45, borderaxespad=.25)
    fig.savefig(out / f"threshold_{lang}.pdf",
                metadata={k: None for k in ("Creator","Producer","CreationDate")})
    plt.close(fig)

def main(out):
    out.mkdir(parents=True,exist_ok=True)
    with plt.rc_context({"pdf.fonttype":42, "font.family":"DejaVu Sans", "text.color":TEXT,
                         "axes.labelcolor":TEXT, "xtick.color":TEXT, "ytick.color":TEXT}):
        for lang in ("TR","EN"):
            draw(out,lang)

if __name__=="__main__":
    main(Path(sys.argv[1]))
