# -*- coding: utf-8 -*-
"""Makale 48 — planck48.py'nin eki: düşük ℓ TT olabilirliği ÇIKARILINCA (yalnız ℓ ≥ 30 TT,TE,EE + düşük ℓ EE)
güç yasası (PL) ile kinasyon belleği (KM) arasındaki fark. Amaç: gerilimin ne kadarının ℓ < 30 sıcaklık verisinden
geldiğini, parametreler yeniden en küçüklenerek (yalnızca parçaları ayırarak değil) görmek.
Çıktı: planck48b_cikti.txt
"""
import os, json, time
import numpy as np
import os; HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, "planck48.py"), encoding="utf-8").read()
head = src.split("# ------------------------------------------------------------------ P0 doğrulama")[0]
exec(head)                                   # fonksiyonlar: camb_Dl, reduce, chi2_red, jac, best_Ap, SIG, ...
out.clear(); T0 = time.time()
js = json.load(open(os.path.join(HERE, "planck48_sonuc.json")))
MASK = np.array([1.0, 0.0, 1.0, 1.0])        # [yüksek ℓ, düşük ℓ TT, düşük ℓ EE, önsel] → düşük ℓ TT yok

def lin_fit_m(v0, J, free):
    nf = len(free); sg = SIG[:J.shape[0]]
    def f(z):
        dth = np.zeros(J.shape[0]); dth[free] = z[:nf]*sg[free]
        return float(chi2_red(v0 + dth @ J, 1 + 0.0025*z[nf]) @ MASK)
    r = minimize(f, np.zeros(nf + 1), method="BFGS")
    r2 = minimize(f, r.x, method="Nelder-Mead", options=dict(xatol=1e-5, fatol=1e-7, maxiter=6000))
    z = r2.x if r2.fun < r.fun else r.x
    dth = np.zeros(J.shape[0]); dth[free] = z[:nf]*sg[free]
    return dth, 1 + 0.0025*z[nf], min(r.fun, r2.fun)
def best_Ap_m(v):
    return minimize_scalar(lambda a: float(chi2_red(v, a) @ MASK), bounds=(0.99, 1.01), method="bounded", options=dict(xatol=1e-7)).x

p_("P4  Düşük ℓ TT olabilirliği olmadan (ℓ ≥ 30 TT,TE,EE + düşük ℓ EE): PL ve KM yeniden en küçüklenir")
F6 = list(range(6)); res = {}
for m in ("PL", "KM"):
    th = np.array(js["models"][m]["th"][:6]); J = jac(m, th, F6); hist = []
    for it in range(5):
        D, H0 = camb_Dl(m, th); v0 = reduce(D)
        dth, Ap, c_lin = lin_fit_m(v0, J, F6)
        step = np.max(np.abs(dth)/SIG[:6]); hist.append((it, float(chi2_red(v0, best_Ap_m(v0)) @ MASK), c_lin, step))
        if step < 0.03 or it == 4: break
        th = th + dth
    Ap = best_Ap_m(v0); pr = chi2_red(v0, Ap, official=True)
    res[m] = dict(th=th, pr=pr, tot=float(pr @ MASK), H0=H0)
    p_(f"    [{m}] yineleme: " + "; ".join(f"#{a}: χ² = {b:.3f}, doğrusal en küçük = {c_:.3f}, adım = {d:.2f}σ" for a, b, c_, d in hist))
    p_(f"  {m}: ω_b = {th[0]:.5f}, ω_c = {th[1]:.5f}, 100θ = {th[2]:.5f}, τ = {th[3]:.4f}, ln10¹⁰A = {th[4]:.4f}, n = {th[5]:.4f}, H0 = {H0:.2f}")
    p_(f"      χ²: yüksek ℓ = {pr[0]:.2f}, düşük ℓ EE = {pr[2]:.2f}, önsel = {pr[3]:.2f}; toplam (düşük ℓ TT hariç) = {res[m]['tot']:.2f};  [bu noktada düşük ℓ TT = {pr[1]:.2f}]")
d = res["KM"]["pr"] - res["PL"]["pr"]
p_(f"    KM − PL (düşük ℓ TT hariç): Δχ² = {res['KM']['tot'] - res['PL']['tot']:+.2f}  [yüksek ℓ {d[0]:+.2f}, düşük ℓ EE {d[2]:+.2f}]")
nK = res["KM"]["th"][5]; xK = xp_of(nK)
p_(f"    KM'nin bu durumda en iyi n(k*) = {nK:.4f} (x_p = {xK:.2f}, α_s = {csF(xK, 2):+.4f})")
p_(f"    Tüm veriyle fark: {js['models']['KM']['tot'] - js['models']['PL']['tot']:+.2f} (planck48.py).  CAMB çağrısı: {NCAMB[0]}, süre {time.time() - T0:.0f} s")
open(os.path.join(HERE, "planck48b_cikti.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
