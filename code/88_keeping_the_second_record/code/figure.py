"""Rebuild the two vector figures from the waiting-time table. Matplotlib 3.10.8."""
import csv
from datetime import datetime, timezone
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter


ROOT = Path(__file__).resolve().parent.parent
DARK = "#242930"
BLUE = "#125D7A"
RED = "#A3441F"
META = {"CreationDate": datetime(2026, 12, 20, tzinfo=timezone.utc),
        "Creator": None, "Producer": None}
plt.rcParams.update({
    "font.family": "DejaVu Serif", "font.size": 8, "pdf.fonttype": 42,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.linewidth": 0.55, "axes.edgecolor": DARK, "axes.labelcolor": DARK,
    "text.color": DARK, "xtick.color": DARK, "ytick.color": DARK,
    "xtick.major.width": 0.55, "ytick.major.width": 0.55,
    "xtick.major.size": 2.6, "ytick.major.size": 2.6,
    "xtick.labelsize": 7.4, "ytick.labelsize": 7.4,
    "mathtext.fontset": "dejavuserif", "axes.labelsize": 8,
})


def draw(language):
    tr = language == "TR"
    def number(value, digits=2):
        formatted = f"{value:.{digits}f}"
        return formatted.replace(".", ",") if tr else formatted

    fig, (left,right) = plt.subplots(1, 2, figsize=(15.7/2.54, 5.75/2.54))
    fig.subplots_adjust(left=0.118, right=0.98, bottom=0.235, top=0.958, wspace=0.385)
    for ax in (left,right):
        ax.set_xlim(0,40)
        ax.set_xticks([0,10,20,30,40])
        ax.set_xlabel(r"Bekleme süresi $g$ (adım)" if tr else r"Waiting time $g$ (steps)", labelpad=2)
        ax.grid(axis="y", color="#DDE0E3", linewidth=0.45)
        ax.set_axisbelow(True)
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v,pos: number(v)))
    left.set_ylim(33.32,33.75)
    left.set_yticks([33.35,33.45,33.55,33.65,33.75])
    left.set_ylabel("Başarı olasılığı (%)" if tr else "Success probability (%)", labelpad=3)
    left.plot(g, encoded, color=BLUE, lw=1.35,
              label="Tek kübitli bellek" if tr else "One-qubit memory")
    left.plot(g, separate, color=DARK, lw=1.1, dashes=(4,2.4),
              label="Ayrı okuma" if tr else "Separate readout")
    left.legend(loc="lower right", fontsize=7.2, frameon=True, facecolor="white", edgecolor="none", framealpha=1, handlelength=2.4,
                handletextpad=0.55, borderaxespad=0.25, labelspacing=0.45)

    right.set_ylim(0,0.056)
    right.set_yticks([0,0.01,0.02,0.03,0.04,0.05])
    right.set_ylabel("Kazanç (yüzde puan)" if tr else "Gain (percentage points)", labelpad=3)
    right.plot(g, gain, color=BLUE, lw=1.3, marker="o", ms=1.9)
    right.vlines(peak,0,gain[peak],color=RED,lw=0.7,linestyles=(0,(2,2)))
    right.plot(peak,gain[peak],"o",color=RED,ms=4.1,mec="white",mew=0.45)
    right.annotate(r"$g = %d$" % peak + "   " + number(gain[peak],5),
                   xy=(peak,gain[peak]), xytext=(14,0.0444), fontsize=7.6,
                   color=RED, va="center", ha="left",
                   arrowprops={"arrowstyle":"-", "color":RED, "lw":0.65, "shrinkB":4})
    fig.savefig(ROOT / "figures" / f"wait_{language}.pdf", metadata=META)
    plt.close(fig)


if __name__ == "__main__":
    with (ROOT / "results" / "wait.csv").open(encoding="utf-8", newline="") as table:
        rows = [row for row in csv.DictReader(table) if int(row["g"]) <= 40]
    g = [int(row["g"]) for row in rows]
    assert g == list(range(41))
    separate, encoded, gain = [[100*float(row[key]) for row in rows]
                                for key in ("separate","encoded_Z","gain")]
    peak = g[gain.index(max(gain))]
    assert peak == 7
    (ROOT / "figures").mkdir(exist_ok=True)
    for language in ("TR", "EN"):
        draw(language)
