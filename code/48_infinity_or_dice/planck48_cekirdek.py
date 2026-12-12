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

HERE = "/home/claude/m48/kod"; PKG = "/home/claude/m48/veri/pkg"
from cobaya.likelihoods.planck_2018_lowl.TT import TT as LowT
from cobaya.likelihoods.planck_2018_lowl.EE import EE as LowE
from cobaya.likelihoods.planck_2018_highl_plik.TTTEEE_lite_native import TTTEEE_lite_native as PlikLite
lowT = LowT(packages_path=PKG); lowE = LowE(packages_path=PKG); plik = PlikLite(packages_path=PKG)

out = []  # (planck48.py düzeneği; mavi48.py tarafından yeniden kullanılır)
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
    if model == "MAVI": return A*np.exp((n - 1)*Lk - 3*a*(np.exp(-Lk/3) - 1))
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

