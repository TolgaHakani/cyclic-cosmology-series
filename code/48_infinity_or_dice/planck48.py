# -*- coding: utf-8 -*-
"""Makale 48 — kinasyon belleği tayfının Planck 2018 olabilirliğiyle (TT,TE,EE yüksek ℓ + düşük ℓ TT + düşük ℓ EE) sınanması.

Veri: Planck 2018 (PR3) olabilirliklerinin Python sürümleri (Cobaya paketinin sınıfları; veri CobayaSampler/planck_native_data v1):
  yüksek ℓ: plik-lite TTTEEE (ℓ = 30–2508; 613 bant),  düşük ℓ TT: Commander (ℓ = 2–29),  düşük ℓ EE: SimAll (ℓ = 2–29).
Kuram: CAMB; ilkel tayf tablo olarak verilir. Pivot k* = 0,05/Mpc.

Modeller (hepsi düz ΛCDM; ω_b, ω_c, 100θ_MC, τ, ln 10¹⁰A_s serbest; Σm_ν = 0,06 eV; A_planck = 1 ± 0,0025 önseli):
  PL   güç yasası:               P = A (k/k*)^(n−1)                                  [biçim parametresi n]
  RUN  güç yasası + kayma:       P = A (k/k*)^(n−1 + ½ α ln(k/k*))                   [n, α]
  KM   kinasyon belleği (ψ = 0): P = A exp[F(x_p + ln(k/k*)) − F(x_p)],  n ≡ 1 + F'(x_p)   [n; tayf48.py tablosu]
  KM27 aynı, geçmiş yönü ψ = 27°
  ASY  çözümsel asimptotik:      P = A exp{3(1−n)[(k/k*)^(−1/3) − 1]}                [n]
KM/KM27/ASY'de serbest parametre sayısı PL ile AYNI (genlik + geçişin zamanı). Varsayım: dönüşüm ζ ∝ δχ, k'den bağımsız.

Yöntem: her modelde tam CAMB hesabı çevresinde doğrusal yanıt (Jacobi) kurulur, doğrusal modelde χ² en küçüklenir,
merkez yeni noktaya taşınıp tam hesap yinelenir (Gauss–Newton). Bildirilen χ² değerleri TAM CAMB hesabındandır.
Çıktı: planck48_cikti.txt, planck48_sonuc.json, planck48_Dl.npz
"""
import os, time, json
import numpy as np, camb
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq, minimize, minimize_scalar

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.environ.get("COBAYA_PACKAGES_PATH", os.path.join(HERE, "pkg"))   # Planck verisi ayrıca indirilir / Planck data must be downloaded separately (cobaya-install)
from cobaya.likelihoods.planck_2018_lowl.TT import TT as LowT
from cobaya.likelihoods.planck_2018_lowl.EE import EE as LowE
from cobaya.likelihoods.planck_2018_highl_plik.TTTEEE_lite_native import TTTEEE_lite_native as PlikLite
lowT = LowT(packages_path=PKG); lowE = LowE(packages_path=PKG); plik = PlikLite(packages_path=PKG)

out = []
def p_(s=""):
    out.append(s); print(s, flush=True)
T0 = time.time(); NCAMB = [0]

# ------------------------------------------------------------------ ilkel tayflar
KP = 0.05; KMIN, KMAX, NK = 1e-7, 1e3, 4001
lnk = np.linspace(np.log(KMIN), np.log(KMAX), NK); Lk = lnk - np.log(KP)
tab = np.load(os.path.join(HERE, "tayf48_tablo.npz"))
csF = CubicSpline(tab["x"], tab["F"]); csF27 = CubicSpline(tab["x27"], tab["F27"])
def xp_of(n, cs=csF, lo=-2.0, hi=28.0):
    return brentq(lambda x: 1 + cs(x, 1) - n, lo, hi)

def pk_model(model, lnA, n, a=0.0):
    A = 1e-10*np.exp(lnA)
    if model == "PL":   return A*np.exp((n - 1)*Lk)
    if model == "RUN":  return A*np.exp((n - 1)*Lk + 0.5*a*Lk**2)
    if model == "KM":   xp = xp_of(n); return A*np.exp(csF(xp + Lk) - csF(xp))
    if model == "KM27": xp = xp_of(n, csF27, -2.0, 15.5); return A*np.exp(csF27(xp + Lk) - csF27(xp))
    if model == "ASY":  return A*np.exp(3*(1 - n)*(np.exp(-Lk/3) - 1))
    raise ValueError(model)

def camb_Dl(model, th):
    ombh2, omch2, th100, tau, lnA, n = th[:6]; a = th[6] if len(th) > 6 else 0.0
    p = camb.CAMBparams()
    p.set_cosmology(cosmomc_theta=th100/100, ombh2=ombh2, omch2=omch2, mnu=0.06, omk=0, tau=tau, nnu=3.046, num_massive_neutrinos=1)
    ip = camb.initialpower.SplinedInitialPower()
    ip.set_scalar_log_regular(KMIN, KMAX, pk_model(model, lnA, n, a))
    ip.effective_ns_for_nonlinear = float(n)
    p.set_initial_power(ip)
    p.set_for_lmax(2700, lens_potential_accuracy=1)
    p.WantTensors = False
    r = camb.get_results(p); NCAMB[0] += 1
    t = r.get_cmb_power_spectra(p, CMB_unit="muK", raw_cl=False)["total"]
    return np.array([t[:2509, 0], t[:2509, 3], t[:2509, 1]]), p.H0          # tt, te, ee

# ------------------------------------------------------------------ olabilirlik (indirgenmiş veri vektörü üzerinde)
NB = len(plik.used_indices); Xd = plik.X_data; Cinv = plik.invcov
def reduce(D):
    b = np.empty(NB); ix = 0
    for tp in range(3):
        for i in plik.used_bins[tp]:
            b[ix] = D[tp, plik.blmin[i]:plik.blmax[i] + 1] @ plik.weights[plik.blmin[i]:plik.blmax[i] + 1]; ix += 1
    return np.concatenate([b, D[0, 2:30], D[2, 2:30]])
PE = lowE.probEE; stepE = lowE._stepEE; _c28 = np.arange(28)
def lowE_smooth(ee, Ap):
    v = ee[2:30]/(Ap**2*stepE); i0 = np.floor(v).astype(int)
    if i0.min() < 0 or i0.max() > PE.shape[0] - 2: return -np.inf
    f = v - i0
    return float(((1 - f)*PE[i0, _c28] + f*PE[i0 + 1, _c28]).sum())
def chi2_red(v, Ap, official=False):
    d = Xd - v[:NB]/Ap**2
    tt = np.zeros(30); tt[2:] = v[NB:NB + 28]; ee = np.zeros(30); ee[2:] = v[NB + 28:NB + 56]
    lt = lowT.log_likelihood(tt, Ap)
    le = lowE.log_likelihood(ee, Ap) if official else lowE_smooth(ee, Ap)
    if not (np.isfinite(lt) and np.isfinite(le)): return np.array([1e9, 1e9, 1e9, 0.0])
    return np.array([d @ Cinv @ d, -2*lt, -2*le, ((Ap - 1)/0.0025)**2])     # yüksek ℓ, düşük TT, düşük EE, önsel

SIG = np.array([0.00015, 0.0012, 0.00031, 0.0075, 0.015, 0.0044, 0.0070])
NAMES = ["ω_b", "ω_c", "100θ_MC", "τ", "ln10¹⁰A", "n", "α"]

def jac(model, th, idx):
    J = np.zeros((len(th), NB + 56))
    for i in idx:
        h = 0.5*SIG[i]; tp = th.copy(); tm = th.copy(); tp[i] += h; tm[i] -= h
        J[i] = (reduce(camb_Dl(model, tp)[0]) - reduce(camb_Dl(model, tm)[0]))/(2*h)
    return J

def lin_fit(v0, J, free):
    """Doğrusal modelde χ²'nin en küçüğü; değişkenler: serbest parametreler (σ biriminde) + A_planck."""
    nf = len(free); sg = SIG[:J.shape[0]]
    def f(z):
        dth = np.zeros(J.shape[0]); dth[free] = z[:nf]*sg[free]
        return chi2_red(v0 + dth @ J, 1 + 0.0025*z[nf]).sum()
    r = minimize(f, np.zeros(nf + 1), method="BFGS")
    r2 = minimize(f, r.x, method="Nelder-Mead", options=dict(xatol=1e-5, fatol=1e-7, maxiter=6000))
    z = r2.x if r2.fun < r.fun else r.x
    dth = np.zeros(J.shape[0]); dth[free] = z[:nf]*sg[free]
    return dth, 1 + 0.0025*z[nf], min(r.fun, r2.fun)

def best_Ap(v):
    r = minimize_scalar(lambda a: chi2_red(v, a).sum(), bounds=(0.99, 1.01), method="bounded", options=dict(xatol=1e-7))
    return r.x

def solve(model, th, J, free, n_iter=5, rebuild_at=None, tol=0.03, label=None):
    """Gauss–Newton: merkezde tam hesap, doğrusal modelde en küçükleme, merkezin taşınması."""
    th = th.copy(); hist = []
    for it in range(n_iter):
        D, H0 = camb_Dl(model, th); v0 = reduce(D)
        if rebuild_at is not None and it == rebuild_at: J = jac(model, th, free)
        dth, Ap, c_lin = lin_fit(v0, J, free)
        step = np.max(np.abs(dth[free])/SIG[:len(th)][free])
        c_here = chi2_red(v0, best_Ap(v0)).sum()
        hist.append((it, c_here, c_lin, step))
        if step < tol or it == n_iter - 1: break          # son yinelemede merkez taşınmaz: (th, v0) tutarlı kalır
        th = th + dth
    Ap = best_Ap(v0)
    parts = chi2_red(v0, Ap, official=True)
    if label: p_(f"    [{label}] yineleme: " + "; ".join(f"#{a}: χ²(tam) = {b:.3f}, doğrusal en küçük = {c_:.3f}, adım = {d:.2f}σ" for a, b, c_, d in hist))
    return dict(th=th, Ap=Ap, parts=parts, tot=float(parts.sum()), D=D, v=v0, J=J, H0=H0)

def show(nm, r, ref=None):
    th = r["th"]; s = f"  {nm:5s} ω_b = {th[0]:.5f}, ω_c = {th[1]:.5f}, 100θ = {th[2]:.5f}, τ = {th[3]:.4f}, ln10¹⁰A = {th[4]:.4f}, n = {th[5]:.4f}"
    if len(th) > 6: s += f", α = {th[6]:+.4f}"
    s += f", H0 = {r['H0']:.2f}, A_planck = {r['Ap']:.5f}"
    p_(s)
    pr = r["parts"]; s = f"        χ²: yüksek ℓ = {pr[0]:.2f}, düşük ℓ TT = {pr[1]:.2f}, düşük ℓ EE = {pr[2]:.2f}, önsel = {pr[3]:.2f};  TOPLAM = {r['tot']:.2f}"
    if ref is not None:
        d = r["parts"] - ref["parts"]
        s += f"\n        Δχ² (PL'ye göre): yüksek ℓ {d[0]:+.2f}, düşük ℓ TT {d[1]:+.2f}, düşük ℓ EE {d[2]:+.2f}, önsel {d[3]:+.2f};  TOPLAM {r['tot'] - ref['tot']:+.2f}"
    p_(s)

# ------------------------------------------------------------------ P0 doğrulama
p_("P0  Doğrulama: Planck 2018 en iyi uyumunda (TT,TE,EE+lowE, plik) χ² değerleri")
thP = np.array([0.022383, 0.12011, 1.040909, 0.0543, 3.0448, 0.96605])
D, H0 = camb_Dl("PL", thP); v = reduce(D); pr = chi2_red(v, 1.0, official=True); prs = chi2_red(v, 1.0)
p_(f"    tablo ile verilen güç yasası, A_planck = 1: yüksek ℓ (plik-lite TTTEEE) = {pr[0]:.2f}, düşük ℓ TT = {pr[1]:.2f}, düşük ℓ EE = {pr[2]:.2f};  H0 = {H0:.2f}")
p_(f"    (beklenen: ≈ 585, 23,2, 396,1;  düşük EE'de ara değerlemeli sürümle fark: {prs[2] - pr[2]:+.3f})")
fs = np.linspace(0.6, 1.3, 71); cl = []
for f_ in fs:
    v2 = v.copy(); v2[NB:NB + 28] *= f_; cl.append(chi2_red(v2, 1.0)[1])
cl = np.array(cl); ok = cl < 1e8; fs, cl = fs[ok], cl[ok]
j = cl.argmin(); cq = CubicSpline(fs, cl)
fb = minimize_scalar(cq, bounds=(fs[max(j - 2, 0)], fs[min(j + 2, len(fs) - 1)]), method="bounded").x
fl = brentq(lambda t: cq(t) - cq(fb) - 1, fs[0], fb); fh = brentq(lambda t: cq(t) - cq(fb) - 1, fb, fs[-1])
p_(f"    Düşük ℓ TT verisinin kendi tercihi: ΛCDM D_ℓ (ℓ = 2–29) × f, f = {fb:.3f} (+{fh - fb:.3f}/−{fb - fl:.3f});  χ²(f=1) − χ²(en iyi) = {cq(1.0) - cq(fb):.2f}")

# ------------------------------------------------------------------ P1 en iyi uyumlar
p_("\nP1  En iyi uyumlar (tam CAMB + tam olabilirlik)")
F6 = list(range(6)); F7 = list(range(7))
J_pl = jac("PL", thP, F6)
R = {}
R["PL"] = solve("PL", thP, J_pl, F6, label="PL")
show("PL", R["PL"])
p_(f"    [CAMB çağrısı: {NCAMB[0]}, süre {time.time() - T0:.0f} s]")

th0 = np.append(R["PL"]["th"], 0.0); J_run = np.zeros((7, NB + 56)); J_run[:6] = R["PL"]["J"]
J_run[6] = jac("RUN", th0, [6])[6]
R["RUN"] = solve("RUN", th0, J_run, F7, label="RUN"); show("RUN", R["RUN"], R["PL"])

def start_shape(model, th_c, J_c):
    """Kozmolojik türevler J_c'den; biçim parametresinin (n) türevi bu modelde yeniden hesaplanır."""
    J = J_c.copy(); J[5] = jac(model, th_c, [5])[5]; return J
thK = R["PL"]["th"].copy(); thK[5] = 0.975
R["KM"] = solve("KM", thK, start_shape("KM", thK, R["PL"]["J"]), F6, rebuild_at=1, n_iter=6, label="KM"); show("KM", R["KM"], R["PL"])
p_(f"    [CAMB çağrısı: {NCAMB[0]}, süre {time.time() - T0:.0f} s]")
for m in ("KM27", "ASY"):
    thm = R["KM"]["th"].copy()
    R[m] = solve(m, thm, start_shape(m, thm, R["KM"]["J"]), F6, n_iter=6, label=m); show(m, R[m], R["PL"])
p_(f"    [CAMB çağrısı: {NCAMB[0]}, süre {time.time() - T0:.0f} s]")

nK = R["KM"]["th"][5]; xpK = xp_of(nK)
p_(f"\n    KM en iyi uyumunun ilkel tayfı: n(k*) = {nK:.4f}, x_p = {xpK:.2f} (geçiş ortasından sonra e-kat), α_s = {csF(xpK, 2):+.4f}, β_s = {csF(xpK, 3):+.4f}")
pkK = pk_model("KM", R["KM"]["th"][4], nK); pkP = pk_model("PL", R["PL"]["th"][4], R["PL"]["th"][5])
p_("    P_KM/P_PL (her biri kendi en iyi uyumunda):  " + ",  ".join(f"k = {k_:g}: {np.interp(np.log(k_), lnk, pkK/pkP):.3f}" for k_ in (2e-4, 1e-3, 5e-3, 0.02, 0.05, 0.1, 0.2)))
ms = np.loadtxt(os.path.join(PKG, "data/planck_2018_lowT_native/mu_sigma.txt"))
p_("    Düşük ℓ: D_ℓ^TT [μK²]   ℓ:       " + "  ".join(f"{l:6d}" for l in (2, 3, 5, 10, 15, 20, 25, 29)))
p_("      olabilirliğin başvuru tayfı:  " + "  ".join(f"{ms[l - 2]:6.0f}" for l in (2, 3, 5, 10, 15, 20, 25, 29)))
for m in ("PL", "KM"):
    p_(f"      {m:3s} en iyi uyum:              " + "  ".join(f"{R[m]['D'][0, l]:6.0f}" for l in (2, 3, 5, 10, 15, 20, 25, 29)))
p_("      KM/PL:                        " + "  ".join(f"{R['KM']['D'][0, l]/R['PL']['D'][0, l]:6.3f}" for l in (2, 3, 5, 10, 15, 20, 25, 29)))

# ------------------------------------------------------------------ P2 profiller
def profile(model, base, grid, ipar, free, extra=None):
    """ipar'ıncı parametre ızgarada sabit; diğerleri doğrusal modelde en küçüklenir, sonuç noktada TAM hesap yapılır."""
    res = []
    for g in grid:
        th = base["th"].copy(); th[ipar] = g
        D, H0 = camb_Dl(model, th); v0 = reduce(D)
        dth, Ap, c_lin = lin_fit(v0, base["J"], free)
        th2 = th + dth
        D2, H02 = camb_Dl(model, th2); v2 = reduce(D2); Ap2 = best_Ap(v2)
        pr = chi2_red(v2, Ap2, official=True)
        res.append((g, float(pr.sum()), c_lin, pr, th2))
    return res
def summarize(res, lab, unit=""):
    g = np.array([r[0] for r in res]); c_ = np.array([r[1] for r in res]); cs = CubicSpline(g, c_)
    j = c_.argmin(); lo, hi = g[max(j - 2, 0)], g[min(j + 2, len(g) - 1)]
    gb = minimize_scalar(cs, bounds=(lo, hi), method="bounded", options=dict(xatol=1e-7)).x; cb = float(cs(gb))
    def edge(a, b_):
        try: return brentq(lambda t: cs(t) - cb - 1, a, b_)
        except ValueError: return np.nan
    gl, gh = edge(g[0], gb), edge(gb, g[-1])
    p_(f"    {lab}: en iyi = {gb:.4f}, Δχ² = 1 aralığı [{gl:.4f}, {gh:.4f}] (−{gb - gl:.4f}/+{gh - gb:.4f}); χ²_min = {cb:.2f};  |tam − doğrusal|_maks = {max(abs(r[1] - r[2]) for r in res):.3f}")
    return gb, gl, gh, cb, cs

p_("\nP2  Profil olabilirlikleri (ızgara noktalarında tam hesap)")
F5 = [0, 1, 2, 3, 4]
prof = {}
prof["PL"] = profile("PL", R["PL"], np.arange(0.9525, 0.9801, 0.0025), 5, F5)
sPL = summarize(prof["PL"], "PL:  n_s")
p_("      (Planck 2018, TT,TE,EE+lowE: n_s = 0,9649 ± 0,0044)")
p_(f"    [CAMB çağrısı: {NCAMB[0]}, süre {time.time() - T0:.0f} s]")
prof["RUN"] = profile("RUN", R["RUN"], np.arange(-0.020, 0.0201, 0.004), 6, F6)
sRUN = summarize(prof["RUN"], "RUN: α_s")
p_("      (karşılaştırma: Planck 2018 + mercekleme + BAO için yayımlanan değer −0,0041 ± 0,0067)")
p_(f"    [CAMB çağrısı: {NCAMB[0]}, süre {time.time() - T0:.0f} s]")
prof["KM"] = profile("KM", R["KM"], np.arange(0.9575, 0.9951, 0.0025), 5, F5)
sKM = summarize(prof["KM"], "KM:  n(k*)")
for nm, gg in (("en iyi", sKM[0]), ("−1σ", sKM[1]), ("+1σ", sKM[2])):
    x_ = xp_of(gg); p_(f"      {nm}: n(k*) = {gg:.4f} → x_p = {x_:.2f}, α_s = {csF(x_, 2):+.4f}, β_s = {csF(x_, 3):+.4f}")
p_("      KM profili, n(k*) → Δχ² (PL en iyi uyumuna göre) [yüksek ℓ; düşük ℓ TT; düşük ℓ EE]:")
for g, c_, cl_, pr, th2 in prof["KM"]:
    d = pr - R["PL"]["parts"]
    p_(f"        n = {g:.4f}: {c_ - R['PL']['tot']:+6.2f}   [{d[0]:+6.2f}; {d[1]:+5.2f}; {d[2]:+5.2f}]   (ω_c = {th2[1]:.4f}, τ = {th2[3]:.4f})")
p_(f"    [CAMB çağrısı: {NCAMB[0]}, süre {time.time() - T0:.0f} s]")

# n = 0,9682 (Makale 47'nin değeri) sabitken KM
thf = R["KM"]["th"].copy(); thf[5] = 0.9682
Df, _ = camb_Dl("KM", thf); dth, Ap, c_lin = lin_fit(reduce(Df), R["KM"]["J"], F5)
thf2 = thf + dth; Df2, H0f = camb_Dl("KM", thf2); vf = reduce(Df2); Apf = best_Ap(vf); prf = chi2_red(vf, Apf, official=True)
p_(f"\n    KM, n(k*) = 0,9682 sabit (Makale 47'nin değeri): Δχ² (PL'ye göre) = {prf.sum() - R['PL']['tot']:+.2f}  [yüksek ℓ {prf[0] - R['PL']['parts'][0]:+.2f}; düşük ℓ TT {prf[1] - R['PL']['parts'][1]:+.2f}; düşük ℓ EE {prf[2] - R['PL']['parts'][2]:+.2f}]")

# ------------------------------------------------------------------ P3 özet
p_("\nP3  Özet (Δχ², güç yasası ΛCDM'e göre; + = daha kötü uyum)")
for m, npar in (("PL", 0), ("RUN", 1), ("KM", 0), ("KM27", 0), ("ASY", 0)):
    d = R[m]["parts"] - R["PL"]["parts"]
    p_(f"    {m:5s} (ek parametre: {npar}):  toplam {R[m]['tot'] - R['PL']['tot']:+6.2f}   yüksek ℓ {d[0]:+6.2f}   düşük ℓ TT {d[1]:+5.2f}   düşük ℓ EE {d[2]:+5.2f}")
dK = R["KM"]["tot"] - R["PL"]["tot"]; dKR = R["KM"]["tot"] - R["RUN"]["tot"]
p_(f"    KM − PL = {dK:+.2f} (aynı parametre sayısı; olabilirlik oranı e^(−Δχ²/2) = {np.exp(-dK/2):.3f});  KM − RUN = {dKR:+.2f}")
p_(f"    Toplam CAMB çağrısı: {NCAMB[0]};  süre: {time.time() - T0:.0f} s")

js = dict(models={m: dict(th=[float(t) for t in R[m]["th"]], Ap=float(R[m]["Ap"]), parts=[float(t) for t in R[m]["parts"]], tot=R[m]["tot"], H0=float(R[m]["H0"])) for m in R},
          profiles={m: [(float(r[0]), float(r[1]), [float(t) for t in r[3]]) for r in prof[m]] for m in prof},
          summary=dict(PL=[float(t) for t in sPL[:4]], RUN=[float(t) for t in sRUN[:4]], KM=[float(t) for t in sKM[:4]]))
json.dump(js, open(os.path.join(HERE, "planck48_sonuc.json"), "w"), indent=1)
np.savez(os.path.join(HERE, "planck48_Dl.npz"), **{m: R[m]["D"] for m in R})
open(os.path.join(HERE, "planck48_cikti.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
