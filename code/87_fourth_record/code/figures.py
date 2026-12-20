"""Recreate the two bilingual vector figures from the supplied CSV tables."""
from pathlib import Path
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import NullLocator
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "results"
DEST = ROOT / "figures"

NAVY, JADE, RUST = "#284A73", "#00756A", "#B7481C"
INK, GRAY, RULE = "#142737", "#304656", "#D5DFE4"
SIZE = (15.7 / 2.54, 7.35 / 2.54)
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9,
    "axes.labelcolor": INK, "text.color": INK, "mathtext.fontset": "dejavusans",
    "xtick.color": GRAY, "ytick.color": GRAY,
    "pdf.fonttype": 42, "pdf.compression": 9, "axes.unicode_minus": True
})


def records(filename):
    with (DATA / (filename + ".csv")).open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def panel(title_a, title_b, xlabel, left=.09):
    fig, axes = plt.subplots(1, 2, figsize=SIZE)
    fig.subplots_adjust(left=left, right=.979, top=.767, bottom=.223, wspace=.285)
    for ax, heading, mark in zip(axes, [title_a, title_b], ["(a)", "(b)"]):
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=RULE, lw=.65)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        for s in ("bottom", "left"):
            ax.spines[s].set_linewidth(.55)
            ax.spines[s].set_color("#879AA8")
        ax.tick_params(axis="x", length=2.5, width=.55, pad=4)
        ax.tick_params(axis="y", length=0, pad=4)
        ax.set_title(mark + "  " + heading, loc="left", size=9.5, pad=7,
                     color=INK, fontweight="semibold")
        ax.set_xlabel(xlabel, labelpad=4)
    return fig, axes


def legend(fig, symbols):
    fig.legend(handles=symbols, loc="upper center", bbox_to_anchor=(.5, 1),
               frameon=False, ncol=len(symbols), handletextpad=.55,
               columnspacing=1.65, handlelength=2.05, borderaxespad=.5, fontsize=9.2)


def save(fig, key, tr):
    suffix = "TR" if tr else "EN"
    fig.savefig(DEST / (key + "_" + suffix + ".pdf"), format="pdf",
                metadata={"CreationDate": None, "ModDate": None, "Creator": "H87"})
    plt.close(fig)


def gaps(tr):
    # The large unfilled ring is intentional. The flip curve coincides with
    # redraw for D, and with hold for B. All estimates retain their actual x.
    titles = (r"$D$  ·  Sinüs çarpımı", r"$B$  ·  Kosinüs çarpımı") if tr else (
              r"$D$  ·  Sine product", r"$B$  ·  Cosine product")
    fig, axes = panel(*titles, r"Bekleme süresi $g$ (adım)" if tr else
                      r"Waiting time $g$ (steps)")
    rows = records("gaps")
    groups = [
        ("hold", "Hız sabit" if tr else "Fixed rate", NAVY, "s", 3.3, "-"),
        ("redraw", "Yeni hız seçimi" if tr else "Rate redrawn", RUST, "D", 3.3, "-"),
        ("flip", "Yön değişimi" if tr else "Sign flip", JADE, "o", 7.0, (0, (2, 3)))
    ]
    g = np.arange(1, 33)
    c = .72**6 / 2
    d0 = (.9**6 - .72**6) / 4
    symbols = []
    for mode, name, color, marker, size, line in groups:
        subset = sorted([row for row in rows if row["mode"] == mode and
                         float(row["a"]) == (0 if mode == "hold" else 1)],
                        key=lambda row: int(row["g"]))
        x = np.array([int(row["g"]) for row in subset])
        assert x.tolist() == [1, 4, 8, 16, 32]
        edge = dict(marker=marker, markersize=size, markeredgecolor=color,
                    markerfacecolor="none" if mode == "flip" else color,
                    markeredgewidth=1.1 if mode == "flip" else .55)
        width = 1.15 if mode == "flip" else 1.45
        symbols.append(Line2D([], [], color=color, lw=width, ls=line, label=name, **edge))
        for i, (ax, stat) in enumerate(zip(axes, ["D", "B"])):
            variable = mode == "redraw" or (mode == "flip" and stat == "D")
            y = c * i + d0 * (.9**g if variable else np.ones_like(g))
            check = [float(row[stat]) for row in subset]
            np.testing.assert_allclose(y[x - 1], check, atol=1e-11, rtol=0)
            # White interruptions keep the dashed coincident curve legible.
            if mode == "flip":
                ax.plot(g, y, color="white", ls=line, lw=1.55, zorder=2.2)
            ax.plot(g, y, color=color, lw=width, ls=line, zorder=2.4 if mode == "flip" else 2)
            ax.plot(x, [float(row[stat + "_rot"]) for row in subset],
                    ls="", zorder=4 if mode == "flip" else 3, **edge)
    legend(fig, symbols)
    for ax, low, high, ticks in zip(axes, [-.004, .062], [.107, .177],
                                    [np.arange(6)*.02, .07+np.arange(6)*.02]):
        ax.set_xlim(-.15, 33.15)
        ax.set_xticks([1, 4, 8, 16, 24, 32])
        ax.set_ylim(low, high)
        labels = [format(t, ".2f").replace(".", "," if tr else ".") for t in ticks]
        ax.set_yticks(ticks, labels=labels)
    save(fig, "gap", tr)


def scales(tr):
    # Use the paired uncertainty of the difference, not two independent
    # rate errors. The two panels have distinct y scales.
    rates = {(row["model"], int(row["d"])): row for row in records("rates")
             if row["stat"] == "D"}
    curv = {(row["model"], int(row["d"])): row for row in records("curvature")}
    title = [r"İlk azalma hızı  $10^3\,\kappa_d$", r"Azalma hızı farkı  $10^3\,\Delta\kappa_d$"] if tr else [
             r"Early rate  $10^3\,\kappa_d$", r"Rate difference  $10^3\,\Delta\kappa_d$"]
    fig, axes = panel(*title, r"Dış aralık $d$ (adım)" if tr else
                      r"Outer interval $d$ (steps)", left=.070)
    axes[0].set_yscale("log", base=2)
    axes[0].set_ylim(.85, 68)
    axes[0].set_yticks([1, 2, 4, 8, 16, 32, 64], labels=["1","2","4","8","16","32","64"])
    axes[0].yaxis.set_minor_locator(NullLocator())
    axes[1].set_ylim(-1.15, 2.65)
    axes[1].set_yticks([-1, 0, 1, 2])
    for ax in axes:
        ax.set_xlim(1.7, 6.3)
        ax.set_xticks([2, 3, 4, 6])
    groups = [
        ("redraw", "Yeni hız seçimi" if tr else "Rate redrawn", NAVY, "s", (0, (4, 2))),
        ("diffusion", "Gauss artışı" if tr else "Gaussian increments", RUST, "D", (0, (2, 2))),
        ("stationary", "Durağan kontrol" if tr else "Stationary control", JADE, "o", "-")
    ]
    x = np.array([2, 3, 4, 6])
    symbols = []
    for mode, name, color, marker, line in groups:
        edge = dict(marker=marker, markersize=4.0, markeredgecolor=color,
                    markerfacecolor="white", markeredgewidth=1.05)
        symbols.append(Line2D([], [], color=color, lw=1.35, ls=line, label=name, **edge))
        def column(rows, key):
            return np.array([float(rows[mode, d][key]) for d in x]) * 1000
        early, late = column(curv, "early_exact"), column(curv, "late_exact")
        np.testing.assert_allclose(early, column(rates, "k_exact"))
        # The redraw model has zero theoretical change and is omitted in
        # panel (b) to keep its curve from hiding the Gaussian prediction.
        axes[0].plot(x, early, color=color, lw=1.35, ls=line)
        axes[0].errorbar(x, column(rates, "k_mc"), yerr=column(rates, "k_se"),
                         color=color, elinewidth=.9, capsize=1.9, ls="none", **edge)
        if mode != "redraw":
            axes[1].plot(x, early-late, color=color, lw=1.35, ls=line)
            offset = -.08 if mode == "diffusion" else .08
            axes[1].errorbar(x + offset, column(curv, "difference_mc"), yerr=column(curv, "difference_se"),
                             color=color, elinewidth=.9, capsize=1.9, ls="none", **edge)
    legend(fig, symbols)
    save(fig, "scales", tr)


if __name__ == "__main__":
    DEST.mkdir(exist_ok=True)
    for lang in (True, False):
        gaps(lang)
        scales(lang)
