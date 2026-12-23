"""Regenerate bilingual Figure 7 from exchange_curves.csv, with no refit.

The two crops have equal angular widths and the same vertical scale.
Each acceleration zero and the required derivative there are linearly
interpolated from the supplied 768 nodes. Squares mark the analytic zero
of the proposed two-coefficient law at that acceleration zero. No data fit
is performed here. No smoothing or extrapolation is used.
"""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

HERE = Path(__file__).resolve().parent
INK, TEAL, GOLD = "#15344A", "#006C70", "#A5660D"
GRID, FRAME = "#DCE5EA", "#9BAEB8"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8.4, "text.color": INK,
    "axes.labelcolor": INK, "axes.titlecolor": INK, "axes.titleweight": "bold",
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": FRAME, "axes.linewidth": .65, "axes.axisbelow": True,
    "xtick.color": INK, "ytick.color": INK, "pdf.fonttype": 42,
    "mathtext.fontset": "dejavusans", "legend.frameon": False,
    "path.simplify": False
})
DATA = np.genfromtxt(HERE / "exchange_curves.csv", names=True, delimiter=",",
                     dtype=None, encoding="utf-8")


def panel_data(tag):
    data = DATA[DATA["tag"] == tag]
    x, a = data["chi"], data["p_acceleration"]
    assert len(x) == 768 and (np.diff(x) > 0).all()
    j, = np.flatnonzero(a[1:]*a[:-1] < 0)
    root = x[j] - a[j]*(x[j+1]-x[j])/(a[j+1]-a[j])
    required, fit = 1e7*data["required"], 1e7*data["predicted"]
    height = np.interp(root, x, required)
    assert abs(np.interp(root, x, fit)) < 1e-4
    return x, required, fit, root, height


def draw(lang):
    tr = lang == "tr"
    def num(y, n=1):
        s = f"{y:.{n}f}".replace("-", "−")
        return s.replace(".", ",") if tr else s
    titles = (["A   Uyum", "B   Aynı katsayılarla sınama"] if tr else
              ["A   Fit", "B   Test with fixed coefficients"])
    labels = (["Gerekli türev", "İki katsayılı yasanın öngörüsü"] if tr else
              ["Required derivative", "Two-coefficient law"])
    labels.append(r"$\ddot p(0)=0$")
    fig, axes = plt.subplots(1, 2, figsize=(6.25, 2.55))
    fig.subplots_adjust(left=.088, right=.988, top=.848, bottom=.315, wspace=.15)
    for k, (ax, tag, phase, mid) in enumerate(zip(
            axes, ["k32", "k32matched"], ["0", r"\pi"], [1.45, 2.10])):
        x, required, fit, root, height = panel_data(tag)
        ax.set_xlim(mid-.28, mid+.28)
        ax.set_ylim(-1, 2.85)
        ax.set_xticks(np.arange(12,18)/10 if k == 0 else np.arange(19,24)/10)
        ax.set_yticks([-1, 0, 1, 2])
        ax.xaxis.set_major_formatter(FuncFormatter(lambda z,j: num(z)))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda z,j: num(z, 0)))
        ax.grid(axis="y", color=GRID, linewidth=.55)
        ax.tick_params(length=2.4, width=.65, pad=2.7)
        ax.axhline(0, color=FRAME, lw=.65)
        marker = ax.axvline(root, color=GOLD, lw=1.15, ls=(0,(3.2,2.25)))
        line, = ax.plot(x, required, color=TEAL, lw=1.7)
        prediction, = ax.plot(x, fit, color=INK, lw=1.55, ls=(0,(5,1.55)))
        ax.plot(root, height, "o", ms=5, mec="white", mew=.75, color=TEAL)
        ax.plot(root, 0, "s", ms=4.5, mec="white", mew=.7, color=INK)
        ax.annotate(num(height,3), (root,height), xytext=(6,4),
                    textcoords="offset points", color=TEAL, weight="bold")
        ax.set_title(titles[k], fontsize=8.65, loc="left", pad=7)
        ax.set_title(r"$\varphi="+phase+"$", fontsize=9.4, loc="right", pad=7)
        ax.set_xlabel(r"$\chi$ (rad)", labelpad=2)
        if k == 0:
            ax.set_ylabel(r"$10^7 \times \dot{\Gamma}(0)$", labelpad=2)
    fig.legend([line, prediction, marker], labels, ncol=3, loc="lower center",
               bbox_to_anchor=(.5,.004), columnspacing=2, handlelength=2.5,
               handletextpad=.55, borderaxespad=.25, fontsize=8.35)
    fig.savefig(HERE.parent/lang/"sekil7.pdf",
                metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


if __name__ == "__main__":
    for language in ("tr", "en"):
        draw(language)
