"""
Konformal Katlanma — Şekiller ve Sayısal Doğrulama (Makale 3)
Conformal Folding — Figures and Numerical Verification (Paper 3)

Kullanım / Usage:  python katlanma_gorseller.py [tr|en]
Üretir / Produces: fig7_{lang}, fig8_{lang}, fig9_{lang} (.pdf/.png)

Teorem 1: Kalan konformal zaman sonludur  <=>  eps < 4/3
Teorem 2: a ~ (eta_inf - eta)^(-q),  q = 4/(4-3eps);  w_yeni = -2/3 - w_eski
Önerme 3: Modülasyon frekansı 2*q*omega (u = ln(eta_inf-eta)); genlik
          A = 3eps / (8 omega sqrt((1-3eps/4)^2 + 4 omega^2))
"""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"figure.dpi": 150, "savefig.dpi": 300, "font.size": 10,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42})
MAVI, KIRMIZI, GRI, YESIL = "#1f4e79", "#c0504d", "#555555", "#4a7c59"
OMM, OM, PH = 0.31, 3.58, 1.15


def lnH(x, eps):
    lf = -1.5 * eps * x + 3 * eps / (4 * OM) * (np.sin(2 * OM * x + 2 * PH) - np.sin(2 * PH))
    return 0.5 * np.logaddexp(np.log(OMM) - 3 * x, np.log(1 - OMM) + lf)


def dEta(x, eps):
    """d eta / d ln a = 1/(aH), H0 = 1 birimleri"""
    return np.exp(-x - lnH(x, eps))


def kalan(x, eps):
    y = dEta(x, eps)
    dx = x[1] - x[0]
    return np.cumsum(y[::-1])[::-1] * dx


L = {
    "tr": dict(X="$\\ln a_{\\max}$", eta="$\\int_0^{\\ln a_{\\max}} d\\eta$  ($H_0=1$)",
               crit="sınır $\\varepsilon=4/3$", conv="sonlu (katlanma var)",
               div="ıraksak (katlanma yok)",
               etaax="Konformal zaman $\\eta-\\eta_\\infty$", lna="$\\ln a$",
               old="Eski katman $\\hat{a}$", new="Yeni katman $1/\\hat{a}$",
               fold="Katlanma yüzeyi", wold="Eski katmanın son hal denklemi $w_{\\rm eski}$",
               wnew="Yeni katmanın ilk hal denklemi $w_{\\rm yeni}$",
               rule="$w_{\\rm yeni}=-2/3-w_{\\rm eski}$", rad="Işınım ($w=1/3$)",
               ours="Bu model, $\\varepsilon=0{,}1;\\,0{,}3;\\,0{,}6$",
               u="$u=\\ln(\\eta_\\infty-\\eta)$", res="$\\ln a$ modülasyonu",
               resold="Eski katman (sayısal)", resan="Analitik genlik",
               fr="Frekans ($u$ cinsinden)", pw="Güç (normalize)",
               pred="Öngörü $2q\\omega$"),
    "en": dict(X="$\\ln a_{\\max}$", eta="$\\int_0^{\\ln a_{\\max}} d\\eta$  ($H_0=1$)",
               crit="bound $\\varepsilon=4/3$", conv="finite (folding exists)",
               div="divergent (no folding)",
               etaax="Conformal time $\\eta-\\eta_\\infty$", lna="$\\ln a$",
               old="Old layer $\\hat{a}$", new="New layer $1/\\hat{a}$",
               fold="Folding surface", wold="Final equation of state of old layer $w_{\\rm old}$",
               wnew="Initial equation of state of new layer $w_{\\rm new}$",
               rule="$w_{\\rm new}=-2/3-w_{\\rm old}$", rad="Radiation ($w=1/3$)",
               ours="This model, $\\varepsilon=0.1,\\,0.3,\\,0.6$",
               u="$u=\\ln(\\eta_\\infty-\\eta)$", res="$\\ln a$ modulation",
               resold="Old layer (numerical)", resan="Analytic amplitude",
               fr="Frequency (in $u$)", pw="Power (normalized)",
               pred="Prediction $2q\\omega$"),
}


def kaydet(fig, ad, lang):
    for ext in ("pdf", "png"):
        fig.savefig(f"{ad}_{lang}.{ext}", bbox_inches="tight")
    plt.close(fig)


def fig7(l, lang):
    """Teorem 1"""
    fig, ax = plt.subplots(figsize=(6.5, 3.9))
    Xs = np.linspace(1, 60, 120)
    x = np.linspace(0, 60, 600001)
    renk = {0.0: "#9ecae1", 0.3: "#4292c6", 1.0: "#08519c", 1.2: "#08306b",
            1.4: KIRMIZI, 1.6: "#7f1d1d"}
    for eps, c in renk.items():
        y = np.cumsum(dEta(x, eps)) * (x[1] - x[0])
        ax.semilogy(Xs, np.interp(Xs, x, y), color=c, lw=2,
                    ls="-" if eps < 4 / 3 else "--", label=f"$\\varepsilon={eps}$")
    ax.set_xlabel(l["X"]); ax.set_ylabel(l["eta"])
    ax.text(30, 0.45, l["conv"], color=MAVI, fontsize=9); ax.set_ylim(0.3, 3e6)
    ax.text(25, 3e4, l["div"], color=KIRMIZI, fontsize=9)
    ax.legend(frameon=False, fontsize=8, ncol=2, loc="upper left")
    fig.tight_layout(); kaydet(fig, "fig7", lang)
    res = {}
    for eps in renk:
        xx = np.linspace(0, 200, 400001)
        res[eps] = [np.trapezoid(dEta(xx[xx <= X], eps), xx[xx <= X]) for X in (20, 60, 200)]
    return res


def fig8(l, lang):
    """Teorem 2"""
    eps = 0.3
    x = np.linspace(0, 200, 2000001)
    r = kalan(x, eps)
    sel = x > 3
    d = r[sel]; lna = x[sel]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.9))
    ax1.plot(-d, lna, color=MAVI, lw=2.2, label=l["old"])
    ax1.plot(d, -lna, color=YESIL, lw=2.2, label=l["new"])
    ax1.axvline(0, color=GRI, ls=":", lw=1)
    ax1.text(0.02, 0.06, l["fold"], transform=ax1.transAxes, fontsize=8, color=GRI)
    ax1.set_xlim(-0.3, 0.3); ax1.set_ylim(-25, 25)
    ax1.set_xlabel(l["etaax"]); ax1.set_ylabel(l["lna"])
    ax1.legend(frameon=False, fontsize=8, loc="upper right")
    ax1.text(-0.12, 1.02, "(a)", transform=ax1.transAxes, fontweight="bold")
    wo = np.linspace(-1.05, -0.5, 100)
    ax2.plot(wo, -2 / 3 - wo, color=MAVI, lw=2, label=l["rule"])
    ax2.axhline(1 / 3, color=GRI, ls=":", lw=1)
    ax2.plot(-1, 1 / 3, "o", color=KIRMIZI, ms=7, label=l["rad"])
    for e in (0.1, 0.3, 0.6):
        ax2.plot(-1 + e / 2, 1 / 3 - e / 2, "*", color=YESIL, ms=11)
    ax2.plot([], [], "*", color=YESIL, ms=11, label=l["ours"])
    ax2.set_xlabel(l["wold"]); ax2.set_ylabel(l["wnew"])
    ax2.legend(frameon=False, fontsize=8, loc="lower left")
    ax2.text(-0.12, 1.02, "(b)", transform=ax2.transAxes, fontweight="bold")
    fig.tight_layout(); kaydet(fig, "fig8", lang)
    out = []
    for e in (0.1, 0.3, 0.6):
        xx = np.linspace(0, 400, 2000001); rr = kalan(xx, e)
        s = (xx > 100) & (xx < 300)
        out.append((e, -np.polyfit(np.log(rr[s]), xx[s], 1)[0], 4 / (4 - 3 * e)))
    return out


def fig9(l, lang):
    """Önerme 3"""
    eps = 0.3
    q = 4 / (4 - 3 * eps); beta = 1 - 3 * eps / 4
    A = 3 * eps / (8 * OM * np.sqrt(beta ** 2 + 4 * OM ** 2))
    x = np.linspace(0, 400, 4000001)
    r = kalan(x, eps)
    s = (x > 150) & (x < 350)
    u = np.log(r[s]); X = x[s]
    p = np.polyfit(u, X, 1); res = X - np.polyval(p, u)
    order = np.argsort(u); u, res = u[order], res[order]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.7))
    m = (u > u.min() + 20) & (u < u.min() + 23)
    ax1.plot(u[m], res[m], color=MAVI, lw=1.8, label=l["resold"])
    ax1.axhline(A, color=KIRMIZI, ls="--", lw=1, label=l["resan"])
    ax1.axhline(-A, color=KIRMIZI, ls="--", lw=1)
    ax1.set_xlabel(l["u"]); ax1.set_ylabel(l["res"])
    ax1.legend(frameon=False, fontsize=8, loc="upper right")
    ax1.set_ylim(-1.8 * A, 1.8 * A)
    ax1.text(-0.12, 1.02, "(a)", transform=ax1.transAxes, fontweight="bold")
    uu = np.linspace(u.min(), u.max(), 2 ** 16)
    rr = np.interp(uu, u, res)
    F = np.abs(np.fft.rfft(rr - rr.mean())); fr = np.fft.rfftfreq(len(uu), uu[1] - uu[0]) * 2 * np.pi
    ax2.plot(fr, F / F.max(), color=MAVI, lw=1.6)
    ax2.axvline(2 * q * OM, color=KIRMIZI, ls="--", lw=1, label=l["pred"])
    ax2.set_xlim(0, 20); ax2.set_xlabel(l["fr"]); ax2.set_ylabel(l["pw"])
    ax2.legend(frameon=False, fontsize=8)
    ax2.text(-0.12, 1.02, "(b)", transform=ax2.transAxes, fontweight="bold")
    fig.tight_layout(); kaydet(fig, "fig9", lang)
    k = np.argmax(F[1:]) + 1
    return fr[k], 2 * q * OM, (rr.max() - rr.min()) / 2, A


if __name__ == "__main__":
    for lang in (sys.argv[1:] or ["tr", "en"]):
        l = L[lang]
        print(f"--- {lang} ---")
        for e, v in fig7(l, lang).items():
            print(f"[T1] eps={e}: X=20,60,200 -> " + ", ".join(f"{t:.4g}" for t in v))
        for e, qf, qa in fig8(l, lang):
            print(f"[T2] eps={e}: q_sayisal={qf:.5f}, q_analitik={qa:.5f}, w_yeni={1/3-e/2:.4f}")
        f1, f2, a1, a2 = fig9(l, lang)
        print(f"[O3] frekans sayisal={f1:.4f}, analitik={f2:.4f}; genlik sayisal={a1:.5f}, analitik={a2:.5f}")
