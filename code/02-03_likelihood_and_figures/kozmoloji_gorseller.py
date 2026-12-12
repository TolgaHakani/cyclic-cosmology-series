"""
Döngüsel Kozmoloji Modeli — Görselleştirme ve Doğrulama Betiği
Cyclic Cosmology Model — Visualization and Verification Script

Yazar / Author: Tolga Hakani

Kullanım / Usage:
    python kozmoloji_gorseller.py            # Türkçe + English, PDF + PNG
    python kozmoloji_gorseller.py tr         # yalnızca Türkçe
    python kozmoloji_gorseller.py en         # English only

Üretilen şekiller / Figures produced (fig{N}_{lang}.pdf / .png):
  1  LQC kuantum sıçraması ve CPT-ayna simetrisi / LQC bounce and CPT mirror
  2  w(z): model, CPL, ΛCDM
  3  Kapalı form ρ_DE(a) çözümünün sayısal doğrulaması / closed-form check
  4  Ω_DE(z)
  5  Tutarlılık bağıntısı / consistency relation
  6  Salınımlı karanlık enerji ailesinde hayaletsiz sınır / ghost-free boundary

Not: Şekiller modelin iç tutarlılığını gösterir ve türetmeleri doğrular;
gözlemle uyumu kanıtlamaz. Parametreler gösterim amaçlıdır, veri uyumu değildir.
Note: The figures demonstrate internal consistency and verify derivations;
they do not establish agreement with data. Parameters are illustrative.

Gereksinimler / Requirements: numpy, scipy, matplotlib
"""

import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.integrate import quad, solve_ivp

plt.rcParams.update({
    "figure.dpi": 150, "savefig.dpi": 300, "font.size": 10,
    "axes.spines.top": False, "axes.spines.right": False,
    "pdf.fonttype": 42,
})
MAVI, KIRMIZI, GRI, YESIL = "#1f4e79", "#c0504d", "#555555", "#4a7c59"

# Gösterim amaçlı parametreler / illustrative parameters
W0_HEDEF, WA_HEDEF, EPS = -0.75, -0.80, 0.30
PHI = np.arcsin(np.sqrt((W0_HEDEF + 1) / EPS))
OMEGA = -WA_HEDEF / (EPS * np.sin(2 * PHI))
OMEGA_M = 0.31

L = {
    "tr": dict(
        lqc="LQC (kuantum sıçrama)", gr="Klasik GR (tekillik)",
        bounce="Sıçrama: $a=a_b>0$\n(ayna yüzeyi)",
        m5="M$_5$ fazı\n(CPT görüntüsü)", m4="M$_4$ fazı\n(gözlenen evren)",
        t="Kozmik zaman $t$ ($\\rho_c=1$ birimleri)", a="Ölçek faktörü $a(t)$",
        rho="$\\rho/\\rho_c$ (LQC)", rhoc="$\\rho_c$ (kritik yoğunluk)",
        rhoy="Enerji yoğunluğu $\\rho/\\rho_c$", tt="Kozmik zaman $t$",
        model="Log-periyodik model ($w\\geq-1$)", cpl="CPL, aynı $(w_0,w_a)$",
        lcdm="$\\Lambda$CDM ($w=-1$)", phantom="Fantom bölgesi\n(hayalet alan gerekir)",
        z="Kırmızıya kayma $z$", wz="Hal denklemi $w(z)$",
        closed="Kapalı form $f(a)$", num="Sayısal integral",
        trend="Ortalama eğilim $a^{-3\\varepsilon/2}$", reldiff="Göreli fark",
        af="Ölçek faktörü $a$", modelshort="Log-periyodik model", lcdm2="$\\Lambda$CDM",
        y4="$z>2$: karanlık enerji payı küçük\n$\\Rightarrow$ Y4 testi pratikte zor",
        sample="Örnek nokta", reject="$w_0<-1$:\nmodel reddedilir",
        ghostfree="Hayaletsiz: $A\\leq 1+w_c$", ghost="$w$ bazen $<-1$ (hayalet)",
        thismodel="Bu model: $A=1+w_c$", samplepar="Örnek parametreler",
        wc="Merkez değer $w_c$", amp="Genlik $A$"),
    "en": dict(
        lqc="LQC (quantum bounce)", gr="Classical GR (singularity)",
        bounce="Bounce: $a=a_b>0$\n(mirror surface)",
        m5="M$_5$ phase\n(CPT image)", m4="M$_4$ phase\n(observed universe)",
        t="Cosmic time $t$ (units $\\rho_c=1$)", a="Scale factor $a(t)$",
        rho="$\\rho/\\rho_c$ (LQC)", rhoc="$\\rho_c$ (critical density)",
        rhoy="Energy density $\\rho/\\rho_c$", tt="Cosmic time $t$",
        model="Log-periodic model ($w\\geq-1$)", cpl="CPL, same $(w_0,w_a)$",
        lcdm="$\\Lambda$CDM ($w=-1$)", phantom="Phantom regime\n(requires a ghost)",
        z="Redshift $z$", wz="Equation of state $w(z)$",
        closed="Closed form $f(a)$", num="Numerical integral",
        trend="Mean trend $a^{-3\\varepsilon/2}$", reldiff="Relative difference",
        af="Scale factor $a$", modelshort="Log-periodic model", lcdm2="$\\Lambda$CDM",
        y4="$z>2$: small dark-energy fraction\n$\\Rightarrow$ test F4 hard in practice",
        sample="Example point", reject="$w_0<-1$:\nmodel refuted",
        ghostfree="Ghost-free: $A\\leq 1+w_c$", ghost="$w$ sometimes $<-1$ (ghost)",
        thismodel="This model: $A=1+w_c$", samplepar="Example parameters",
        wc="Central value $w_c$", amp="Amplitude $A$"),
}


def w_model(a, eps=EPS, om=OMEGA, ph=PHI):
    return -1 + eps * np.sin(om * np.log(a) + ph) ** 2


def w_cpl(a, w0=W0_HEDEF, wa=WA_HEDEF):
    return w0 + wa * (1 - a)


def f_kapali(a, eps=EPS, om=OMEGA, ph=PHI):
    return a ** (-1.5 * eps) * np.exp(
        3 * eps / (4 * om) * (np.sin(2 * om * np.log(a) + 2 * ph) - np.sin(2 * ph)))


def f_sayisal(a, wfun):
    integ, _ = quad(lambda x: (1 + wfun(x)) / x, 1.0, a, limit=400,
                    epsabs=1e-14, epsrel=1e-13)
    return np.exp(-3 * integ)


def f_cpl(a, w0=W0_HEDEF, wa=WA_HEDEF):
    return a ** (-3 * (1 + w0 + wa)) * np.exp(-3 * wa * (1 - a))


def kaydet(fig, ad, lang):
    for ext in ("pdf", "png"):
        fig.savefig(f"{ad}_{lang}.{ext}", bbox_inches="tight")
    plt.close(fig)


def fig1(l, lang):
    w = 1.0 / 3.0
    k = 3 * (1 + w)

    def rhs(t, y):
        a, H = y
        rho = a ** (-k)
        return [a * H, -1.5 * (1 + w) * rho * (1 - 2 * rho)]

    tf = np.linspace(0, 6, 600)
    sol = solve_ivp(rhs, (0, 6), [1.0, 0.0], t_eval=tf, rtol=1e-10, atol=1e-12)
    af = sol.y[0]
    t = np.concatenate([-tf[::-1], tf[1:]])
    a = np.concatenate([af[::-1], af[1:]])
    rho = a ** (-k)
    a_kl = af[-1] / tf[-1] ** 0.5 * np.abs(t) ** 0.5

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.8))
    ax1.plot(t, a, color=MAVI, lw=2.2, label=l["lqc"])
    ax1.plot(t, a_kl, color=KIRMIZI, lw=1.6, ls="--", label=l["gr"])
    ax1.axvline(0, color=GRI, lw=0.8, ls=":")
    ax1.annotate(l["bounce"], (0, 1), xytext=(-5.6, 0.3),
                 arrowprops=dict(arrowstyle="->", color=GRI), fontsize=8, color=GRI)
    ax1.text(-4.2, 1.7, l["m5"], fontsize=8, color=GRI, ha="center")
    ax1.text(4.2, 1.7, l["m4"], fontsize=8, color=GRI, ha="center")
    ax1.set_xlabel(l["t"]); ax1.set_ylabel(l["a"])
    ax1.legend(frameon=False, fontsize=8, loc="upper center")
    ax1.set_ylim(0, a.max() * 1.05)
    ax1.text(-0.12, 1.02, "(a)", transform=ax1.transAxes, fontweight="bold")
    ax2.plot(t, rho, color=MAVI, lw=2.2, label=l["rho"])
    ax2.axhline(1, color=KIRMIZI, lw=1, ls="--", label=l["rhoc"])
    ax2.set_xlabel(l["tt"]); ax2.set_ylabel(l["rhoy"])
    ax2.set_ylim(0, 1.15)
    ax2.legend(frameon=False, fontsize=8)
    ax2.text(-0.12, 1.02, "(b)", transform=ax2.transAxes, fontweight="bold")
    fig.tight_layout()
    kaydet(fig, "fig1", lang)
    return rho.max()


def fig2(l, lang):
    z = np.linspace(0, 3, 800)
    a = 1 / (1 + z)
    fig, ax = plt.subplots(figsize=(6.5, 3.9))
    ax.fill_between(z, -1.7, -1, color=KIRMIZI, alpha=0.07)
    ax.text(2.25, -1.62, l["phantom"], fontsize=8, color=KIRMIZI)
    ax.plot(z, w_model(a), color=MAVI, lw=2.3, label=l["model"])
    ax.plot(z, w_cpl(a), color=KIRMIZI, lw=1.8, ls="--", label=l["cpl"])
    ax.axhline(-1, color=GRI, lw=1, ls=":", label=l["lcdm"])
    for n in (1, 2):
        zn = np.exp((PHI + (n - 1) * np.pi) / OMEGA) - 1
        ax.plot(zn, -1, "o", color=MAVI, ms=6)
        ax.annotate(f"$z_{n}={zn:.2f}$", (zn, -1), xytext=(zn + 0.05, -1.12),
                    fontsize=8, color=MAVI)
    ax.set_xlim(0, 3); ax.set_ylim(-1.7, -0.6)
    ax.set_xlabel(l["z"]); ax.set_ylabel(l["wz"])
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    fig.tight_layout()
    kaydet(fig, "fig2", lang)
    return w_model(a).min(), w_cpl(a).min()


def fig3(l, lang):
    a = np.logspace(-3, 0, 120)
    kap = f_kapali(a)
    say = np.array([f_sayisal(x, w_model) for x in a])
    hata = np.abs(kap - say) / say
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(6.5, 5.2), sharex=True,
                                   gridspec_kw={"height_ratios": [2.2, 1]})
    ax1.loglog(a, kap, color=MAVI, lw=2.2, label=l["closed"])
    ax1.loglog(a[::6], say[::6], "o", color=KIRMIZI, ms=4, label=l["num"])
    ax1.loglog(a, a ** (-1.5 * EPS), color=GRI, lw=1, ls="--", label=l["trend"])
    ax1.set_ylabel("$\\rho_{DE}(a)/\\rho_{DE,0}$")
    ax1.legend(frameon=False, fontsize=8)
    ax2.semilogx(a, np.maximum(hata, 1e-17), color=YESIL, lw=1.6)
    ax2.set_yscale("log"); ax2.set_ylim(1e-17, 1e-11)
    ax2.axhline(1e-12, color=GRI, lw=0.8, ls=":")
    ax2.set_xlabel(l["af"]); ax2.set_ylabel(l["reldiff"])
    fig.tight_layout()
    kaydet(fig, "fig3", lang)
    return hata.max()


def fig4(l, lang):
    z = np.linspace(0, 4, 400)
    a = 1 / (1 + z)

    def pay(f, a):
        de = (1 - OMEGA_M) * f
        return de / (de + OMEGA_M * a ** -3)

    fig, ax = plt.subplots(figsize=(6.5, 3.8))
    ax.plot(z, pay(f_kapali(a), a), color=MAVI, lw=2.2, label=l["modelshort"])
    ax.plot(z, pay(f_cpl(a), a), color=KIRMIZI, lw=1.8, ls="--", label="CPL")
    ax.plot(z, pay(np.ones_like(a), a), color=GRI, lw=1.4, ls=":", label=l["lcdm2"])
    ax.axvspan(2, 4, color=GRI, alpha=0.08)
    ax.text(2.1, 0.52, l["y4"], fontsize=8, color=GRI)
    ax.set_xlabel(l["z"]); ax.set_ylabel("$\\Omega_{DE}(z)$")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    kaydet(fig, "fig4", lang)
    return [(zz, pay(f_kapali(1 / (1 + zz)), 1 / (1 + zz)),
             pay(1.0, 1 / (1 + zz))) for zz in (1, 2, 3)]


def fig5(l, lang):
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    renk = plt.cm.Blues(np.linspace(0.45, 0.95, 4))
    for om, c in zip((1.5, 2.5, 3.58, 5.0), renk):
        w0 = np.linspace(-1, -1 + EPS, 400)
        wa = -2 * om * np.sqrt(np.clip((1 + w0) * (EPS - 1 - w0), 0, None))
        ax.plot(w0, wa, color=c, lw=2, label=f"$\\omega={om}$")
    ax.plot(W0_HEDEF, WA_HEDEF, "*", color=KIRMIZI, ms=13, label=l["sample"])
    ax.axvline(-1, color=GRI, lw=1, ls=":")
    ax.axvspan(-1.3, -1, color=KIRMIZI, alpha=0.07)
    ax.text(-1.27, -1.65, l["reject"], fontsize=8, color=KIRMIZI)
    ax.set_xlim(-1.3, -0.6); ax.set_ylim(-2, 0.1)
    ax.set_xlabel("$w_0$"); ax.set_ylabel("$w_a$")
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    fig.tight_layout()
    kaydet(fig, "fig5", lang)
    return WA_HEDEF ** 2, 4 * OMEGA ** 2 * (1 + W0_HEDEF) * (EPS - 1 - W0_HEDEF)


def fig6(l, lang):
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    wc = np.linspace(-1.2, -0.6, 300)
    ax.fill_between(wc, 0, np.clip(1 + wc, 0, None), color=YESIL, alpha=0.15,
                    label=l["ghostfree"])
    ax.fill_between(wc, np.clip(1 + wc, 0, None), 0.5, color=KIRMIZI, alpha=0.08,
                    label=l["ghost"])
    ax.plot(wc, np.clip(1 + wc, 0, None), color=MAVI, lw=2.5, label=l["thismodel"])
    ax.plot(-1 + EPS / 2, EPS / 2, "*", color=KIRMIZI, ms=13, label=l["samplepar"])
    ax.set_xlim(-1.2, -0.6); ax.set_ylim(0, 0.5)
    ax.set_xlabel(l["wc"]); ax.set_ylabel(l["amp"])
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    fig.tight_layout()
    kaydet(fig, "fig6", lang)
    a = np.logspace(-3, 0, 500)
    alt = (-1 + EPS / 2) - (EPS / 2) * np.cos(2 * OMEGA * np.log(a) + 2 * PHI)
    return np.abs(alt - w_model(a)).max()


def calistir(lang):
    l = L[lang]
    print(f"--- {lang} ---")
    print(f"[1] max(rho/rho_c) = {fig1(l, lang):.6f}")
    wm, wc = fig2(l, lang)
    print(f"[2] min w_model = {wm:.6f}, min w_CPL = {wc:.3f}")
    print(f"[3] max relative difference = {fig3(l, lang):.2e}")
    for zz, m, lc in fig4(l, lang):
        print(f"[4] z={zz}: Omega_DE model={m:.3f}, LCDM={lc:.3f}")
    lhs, rhs = fig5(l, lang)
    print(f"[5] wa^2 = {lhs:.6f}, rhs = {rhs:.6f}")
    print(f"[6] family vs model max diff = {fig6(l, lang):.2e}")


if __name__ == "__main__":
    print(f"eps = {EPS}, omega = {OMEGA:.4f}, phi = {PHI:.4f} rad")
    diller = sys.argv[1:] or ["tr", "en"]
    for d in diller:
        calistir(d)
