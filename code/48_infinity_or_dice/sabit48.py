# -*- coding: utf-8 -*-
"""Makale 48 — E5 adayı: SS yarıçapının somut sabitleme modelleri ve kırmızı sapma.

Alanlar (kanonik): φ_S = ln s/√2 ; r = ln R_str (SS dairesi, Coudarchet vd. normalizasyonu ½(∂ ln R)²).
Sürücü (tek döngü SS):        V1 = −A s^-2 R^-4         = −A e^{−α1·x},  α1 = (2√2, 4)
Duvar (pozitif sabitleyici):   V2 = +B s^-a W(R)
Entropik alan: S-aksiyonu, kinetik ∝ s^-2 = e^{−2√2 φ_S}.

S1  Üstel duvar W = R^-γ (α2 = (√2 a, γ)): tam ölçekleme çözümü
      û ⊥ (α2 − α1),  c = α1·û,  b = 2√2 û_x,  δ ≡ −d ln R*/d ln s = (a−2)/(γ−4),  b/c = 1/(1−2δ)
      genlikler v1 = −(2/c²)(1−3p)(1−t*), v2 = −(2/c²)(1−3p) t*  → t* < 0 ⇔ v1<0, v2>0 (sürücü negatif, duvar pozitif)
      radyon kütlesi m_r²/H² = 4(γ−4)(1 − 4/γ)^-1·... (sayısal) ; kayma tam sıfır.
    + sayısal arka plan sınaması (çekicilik ve ölçülen b, c, n_s).
S2  Gereken (a, γ) haritası.
S3  Eşik duvarı W = (R/R_c − 1)^-k (bir durum R_c'de hafifliyor): δ(s) koşar → kayma; gereken k.
S4  11B-birim karışımı W = (R s^ω)^-γ: δ = (a + ωγ − 2)/(γ − 4).
Çıktı: sabit48_cikti.txt
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
out = []; p_ = out.append
r2 = np.sqrt(2)
NS, SNS = 0.9682, 0.0032
def ns_an(b, c):
    p = 2/c**2; n = (p - b/c)/(1 - p); return 4 - abs(2*n - 1)
a1 = np.array([2*r2, 4.0])

def expo(a, g):
    a2 = np.array([r2*a, float(g)]); d = a2 - a1
    t = -(a1 @ d)/(d @ d); P = a1 + t*d; c = np.linalg.norm(P); u = P/c
    b = 2*r2*u[0]; p = 2/c**2
    v1 = -(2/c**2)*(1 - 3*p)*(1 - t); v2 = -(2/c**2)*(1 - 3*p)*t
    dl = (a - 2)/(g - 4)
    # radyon (dik) kütlesi: Hess(V) = Σ α α^T V_k ; dik yön e ⊥ u
    e = np.array([-u[1], u[0]])
    Vee = (v1*(a1 @ e)**2 + v2*(a2 @ e)**2)      # t² · V_ee
    H2 = p**2                                       # t² H²
    return dict(c=c, b=b, bc=b/c, ns=ns_an(b, c), t=t, v1=v1, v2=v2, delta=dl, mperp=Vee/H2, u=u, p=p)

# ------------------------------------------------------------ S1
p_("S1  Üstel (güç yasası) duvar: V = −A s^-2 R^-4 + B s^-a R^-γ")
p_("     a    γ      δ=(a−2)/(γ−4)   c       b/c      n_s     t*     genlik işaretleri   m_⊥²/H²")
for a, g in ((3, 6), (3, 10), (3, 30), (3, 100), (3, 171), (4, 340), (1, 6), (2, 10)):
    r = expo(a, g)
    sg = ("V1<0,V2>0 ✓" if (r['v1'] < 0 < r['v2']) else "işaret uygun değil")
    ekp = r['c'] > np.sqrt(6)
    p_(f"    {a:2d}  {g:4d}   {r['delta']:+.5f}     {r['c']:.4f}  {r['bc']:.5f}  "
       f"{(f'{r[chr(110)+chr(115)]:.4f}' if ekp else '  —   ')}  {r['t']:+.4f}  {sg:18s} {r['mperp']:8.1f}")
p_("    Not: a=2 → δ=0 → b/c=1 (n_s=1) her γ için; a<2 → δ<0 (mavi); a>2 → δ>0 (kırmızı).")

# sayısal arka plan — ÖZERK değişkenler (X = φ̇/H, U_k = V_k/H², saat N = ln a). Sabit-t değişkenleri
# çöküş anı kaymasını (zaman ötelemesi modu) 1/|t| ile büyüyen sahte bir mod olarak gösterir; burada o yok.
def run_bg(a, g, dr0, dX, N_end=-12.0):
    r = expo(a, g); c, u = r['c'], r['u']; A = [a1, np.array([r2*a, float(g)])]
    U = np.array([r['v1'], r['v2']])/r['p']**2*np.exp(-np.array([A[0][1], A[1][1]])*dr0)
    X0 = c*u*(1 + dX); X0 = X0*np.sqrt(2*(3 - U.sum()))/np.linalg.norm(X0)
    def rhs(N, Y):
        X = Y[:2]; Uk = Y[2:]; X2 = X @ X
        return np.concatenate([-3*X + (A[0]*Uk[0] + A[1]*Uk[1]) + 0.5*X2*X,
                               Uk*(np.array([-(A[0] @ X), -(A[1] @ X)]) + X2)])
    sol = solve_ivp(rhs, [0, N_end], np.concatenate([X0, U]), method='Radau', rtol=1e-10, atol=1e-12)
    X = sol.y[:2, -1]; cm = np.linalg.norm(X); bm = 2*r2*X[0]/cm
    return cm, bm, ns_an(bm, cm), r
for (a_, g_, dr0, dX) in ((3, 171, 0.01, 0.0), (3, 171, 0.03, 0.05), (4, 346, 0.01, 0.02)):
    cm, bm, nsm, r = run_bg(a_, g_, dr0, dX)
    p_(f"    Sayısal (özerk) a={a_}, γ={g_}, vadiden δr={dr0}, δX={dX}: 12 e-kat sonra c={cm:.4f} (beklenen {r['c']:.4f}), "
       f"b/c={bm/cm:.5f} (beklenen {r['bc']:.5f}), n_s={nsm:.4f} → çekici: {abs(cm-r['c'])<1e-3 and abs(bm/cm-r['bc'])<2e-4}")

# ------------------------------------------------------------ S2
p_("\nS2  Gözlenen n_s için gereken δ ve (a, γ):")
dl_req = brentq(lambda d: ns_an(*(lambda u: (2*r2*u[0], a1 @ u))(np.array([1, -r2*d])/np.sqrt(1 + 2*d*d))) - NS, 1e-4, 0.05)
lo = brentq(lambda d: ns_an(*(lambda u: (2*r2*u[0], a1 @ u))(np.array([1, -r2*d])/np.sqrt(1 + 2*d*d))) - (NS+SNS), 1e-4, 0.05)
hi = brentq(lambda d: ns_an(*(lambda u: (2*r2*u[0], a1 @ u))(np.array([1, -r2*d])/np.sqrt(1 + 2*d*d))) - (NS-SNS), 1e-4, 0.05)
p_(f"    δ = {dl_req:.5f} (1σ: {lo:.5f}–{hi:.5f})")
for a in (3, 4, 5):
    p_(f"    a={a} ({a-1} döngü): γ = 4 + (a−2)/δ = {4 + (a-2)/dl_req:.0f} (1σ {4+(a-2)/hi:.0f}–{4+(a-2)/lo:.0f})")
p_("    => tamsayı döngü düzeyli bir duvarla, duvarın log-eğimi γ ~ 170 olmalı: R'de %0,6'lık değişimle e kat değişen çok dik bir duvar.")
p_(f"    Bu durumda radyon çok ağır: m_⊥²/H² ≈ {expo(3, round(4 + 1/dl_req))['mperp']:.0f} → adyabatik izleme sorunsuz, ek entropik mod yok.")

# ------------------------------------------------------------ S3 eşik duvarı
p_("\nS3  Eşik duvarı: V = −A s^-2 R^-4 + B s^-a (R/R_c − 1)^-k  (R_c = 1; bir durum R_c'de hafifliyor)")
def valley(s, a, k, B):
    f = lambda R: 4*s**-2*R**-5 - B*s**-a*k*(R - 1)**(-k - 1)
    return brentq(f, 1 + 1e-14, 1e8)
def local(s, a, k, B, h=1e-4):
    R = valley(s, a, k, B); Rp = valley(s*(1+h), a, k, B); Rm = valley(s*(1-h), a, k, B)
    dl = -(np.log(Rp) - np.log(Rm))/(np.log(1+h) - np.log(1-h))
    u = np.array([1, -r2*dl])/np.sqrt(1 + 2*dl*dl)
    Vv = lambda ss: -ss**-2*valley(ss, a, k, B)**-4 + B*ss**-a*(valley(ss, a, k, B) - 1)**-k
    dlnV = (np.log(-Vv(s*(1+h))) - np.log(-Vv(s*(1-h))))/(np.log(1+h) - np.log(1-h))   # d ln|V|/d ln s
    c = -dlnV*r2*u[0]          # d ln|V|/dψ = (d ln|V|/d ln s)(d ln s/dφ_S)(dφ_S/dψ)
    b = 2*r2*u[0]
    # radyon kütlesi (r = ln R): V_rr
    Vrr = (-16*s**-2*R**-4) + B*s**-a*(k*(k+1)*R**2*(R-1)**(-k-2) - k*R*(R-1)**(-k-1))
    mH = Vrr/abs(Vv(s))*(c*c/2 - 3)
    return dl, c, b, ns_an(b, c), R, mH
sp = 30.0     # pivot dilaton değeri (g_s² ~ V_str/30)
p_("     a  k    B(ayarlı)   R*−R_c    δ        n_s(pivot)  |α_s|      m_r²/H²")
for a in (3,):
    for k in (1, 2, 4, 8, 16):
        def fB(lB):
            return local(sp, a, k, 10**lB)[3] - NS
        try:
            lB = brentq(fB, -14, 0)
        except ValueError:
            p_(f"    {a}  {k:2d}   ayarlanamadı"); continue
        B = 10**lB
        dl, c, b, ns0, R, mH = local(sp, a, k, B)
        # kayma: dφ_S/d ln k ≈ −0,96 (Makale 47), ψ ≈ φ_S/u_x
        e = 0.05
        ns1 = local(sp*np.exp(r2*e), a, k, B)[3]; ns2 = local(sp*np.exp(-r2*e), a, k, B)[3]
        dns_dphi = (ns1 - ns2)/(2*e); alpha = abs(0.96*dns_dphi)
        p_(f"    {a}  {k:2d}  {B:9.2e}  {R-1:8.2e}  {dl:.5f}   {ns0:.4f}     {alpha:.4f}   {mH:9.1f}")
p_("    Beklenti (analitik): δ ∝ s^{−1/(k+1)} → E2 teoremiyle |α_s| ≈ 0,044/(k+1).")
p_("    DÜZELTME (gecis48.py, G0–G1): bu tabloda pivot s = 30 alındı. Tek döngü ölçeklemesinde KMA modları çıkarken")
p_("    s_KMA/s_son = e^(4N_k/3) ~ 10^29–10^41 olduğundan aynı δ için B/A ≳ 10^11–10^27 gerekir: eşik duvarı DIŞLANIR.")
p_("    S1'deki saf güç yasası (γ ≈ 175) ölçeksiz olduğu için biçimsel olarak ayakta kalır, ama bilinen bir kaynağı yoktur.")

# ------------------------------------------------------------ S4 11B-birim karışımı
p_("\nS4  11B-birim duvarı: W = (R s^ω)^-γ (ω = 1/6 tam 11B birimi, t sabit)")
p_("    δ = (a + ωγ − 2)/(γ − 4)")
for a, g, w in ((2, 6, 1/6), (2, 30, 1/6), (2, 171, 1/6), (1, 6, 1/6), (2, 30, 0.006), (1, 6.07, 1/6)):
    d = (a + w*g - 2)/(g - 4)
    p_(f"    a={a}, γ={g}, ω={w:.4f}: δ = {d:+.4f}  {'(gözlenen ~0,006)' if abs(d - dl_req) < 0.002 else ''}")
p_("    => saf 11B birimi (ω=1/6) δ ≳ 1/6 verir (çok kırmızı) ya da ağaç düzeyi ile γ≈6,07'ye ince ayar ister.")

open("sabit48_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
print("\n".join(out))
