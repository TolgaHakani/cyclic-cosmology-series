# -*- coding: utf-8 -*-
"""
casimir49.py — Makale 49: (A) tek döngü Casimir enerjisinin beş boyutlu modelleri ve 4B potansiyele indirgenmesi;
               (B) her model için duvara varış ve çarpışma üssü κ;  (C) çarpışmanın 11B kaldırması (3. test).

5B önde gelen mertebe (LMT/LOSW, BPS profili): e^{φ(y)} = x (yerel CY hacmi) y boyunca doğrusal, A(y) = a e^{−2P/(3√2)} x^{1/6};
bran değerleri x_± = e^{P/√2} {cosh, sinh}^{3/2} w  (w = 2u/√6; x_- bizim branımız, duvarda → 0).
4B Einstein çerçevesi: M_Pl² ∝ ∫A²dy sabittir (denetlenir);  bulk enerji yoğunluğu U_C(y) için  V_E = ∫ dy A⁴ U_C / a⁴.
Heterotik tek döngü terimi zayıf bükülmede V = −A s^{-n} (n = 2; sabit eğimde n = 1,9766) vermelidir. Model seçimi yalnız güçlü
bükülmede, yani duvar yakınında fark eder:
   M+  : enerji ayna branda yerel          V ∝ −x_+^{-n}            (Makale 48'in kullandığı biçim)
   Mb  : bulk boyunca yerel CY hacmiyle    V ∝ −t e^{−8P/3√2} ∫ x^{2/3−n} dx    (Casimir enerjisi bulk'ta, yerel sicim ölçeğiyle)
   M−  : enerji bizim branda yerel         V ∝ −x_-^{-n}
Hepsi zayıf bükülmede aynı limite normalleştirilir; böylece ekpirotik tayf değişmez.
"""
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp, quad
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
S6 = np.sqrt(6.0); S2 = np.sqrt(2.0)
e_s = np.array([0.5, np.sqrt(3)/2]); e_T = np.array([np.sqrt(3)/2, -0.5])

def xpm(P, u):
    w = 2*u/S6; return np.exp(P/S2)*np.cosh(w)**1.5, np.exp(P/S2)*np.sinh(w)**1.5
def tmod(P, u):
    w = 2*u/S6; return np.exp(P/S2)*np.cosh(w)**-0.5

# ------------------------------------------------------------------ (A)
p_("(A) 5B → 4B indirgeme denetimi (BPS profili, sayısal integral)")
for P, u, n in [(0.3, 0.4, 2.0), (-1.0, 2.0, 1.9766)]:
    xp, xm = xpm(P, u); k = 5/3 - n
    Iq = quad(lambda x: x**(2/3 - n), xm, xp, epsrel=1e-12)[0]
    Ia = xp**k*np.expm1(k*1.5*np.log(np.tanh(2*u/S6)))/(-k)
    p_(f"   bulk integrali, P = {P:+.1f}, u = {u:.1f}, n = {n}: sayısal {Iq:.10g}, kapalı biçim {Ia:.10g}")
for P, u in [(0.3, 0.4), (-1.0, 2.0), (0.7, 6.0)]:
    xp, xm = xpm(P, u)
    I2 = quad(lambda x: np.exp(-4*P/(3*S2))*x**(1/3)/S2, xm, xp)[0]
    p_(f"   P = {P:+.1f}, u = {u:.1f}:  ∫A²dy/a² = {I2:.10f}  (sabit beklenen 3/(4√2) = {3/(4*S2):.10f})")
def Vraw(model, P, u, n):
    xp, xm = xpm(P, u)
    if model == "M+": return -xp**(-n)
    if model == "M-": return -xm**(-n)
    # ∫_{x_-}^{x_+} x^{2/3−n} dx = x_+^k (r^k − 1)/(−k),  k = 5/3 − n < 0,  r = x_-/x_+ = tanh^{3/2} w  (kesin, iptalsiz)
    k = 5/3 - n; w = 2*u/S6
    I = xp**k*np.expm1(-k*1.5*np.log1p(2/np.expm1(2*w)))/(-k)     # ln tanh w = −ln(1 + 2/(e^{2w}−1))
    return -tmod(P, u)*np.exp(-8*P/(3*S2))*I/S2
def norm(model, n):            # zayıf bükülme (u büyük) limitinde V/(−x_+^{-n}) → 1
    P, u = 0.0, 40.0
    return Vraw(model, P, u, n)/Vraw("M+", P, u, n)
p_("   Zayıf bükülme limitinde normalleştirme ve P bağımlılığı (−∂ln|V|/∂P = n/√2 beklenir):")
NRM = {}
for n in [2.0, 1.9766]:
    for m in ["M+", "Mb", "M-"]:
        NRM[(m, n)] = norm(m, n)
        h = 1e-5; cP = -(np.log(abs(Vraw(m, 0.3 + h, 1.7, n))) - np.log(abs(Vraw(m, 0.3 - h, 1.7, n))))/(2*h)
        p_(f"      n = {n}: {m}: normalleştirme {NRM[(m, n)]:.6g};  c_P = {cP:.6f} (n/√2 = {n/S2:.6f})")
def cu(model, u, n):
    """−∂ ln|V|/∂u (P'den bağımsız)"""
    w = 2*u/S6
    if model == "M+": return n*1.5*np.tanh(w)*2/S6
    if model == "M-": return n*1.5/np.tanh(w)*2/S6
    h = 1e-6*max(u, 1e-3)
    f = lambda uu: np.log(abs(Vraw("Mb", 0.0, uu, n)))
    return -(f(u + h) - f(u - h))/(2*h)
p_("   Duvara doğru potansiyel (V/V_M+, aynı P):  u →")
for u in [6.0, 3.0, 1.5, 0.8, 0.4, 0.2, 0.1, 0.05]:
    r = [Vraw(m, 0.0, u, 2.0)/NRM[(m, 2.0)]/Vraw("M+", 0.0, u, 2.0) for m in ["Mb", "M-"]]
    p_(f"      u = {u:5.2f} (ξ = {1 - np.tanh(2*u/S6)**1.5:.3f}):  Mb/M+ = {r[0]:9.4g}   M−/M+ = {r[1]:9.4g}")
p_("   => üç model ekpirotik bölgede (zayıf bükülme) aynıdır; duvara yaklaşırken Mb ve M− potansiyeli derinleştirir (duvara çeker).")

# ------------------------------------------------------------------ (B)
def make_rhs(model, n):
    cP = n/S2
    if model == "Mb":                         # c_u tablosu (bulk integrali pahalı)
        ug = np.concatenate([np.geomspace(1e-4, 0.5, 400), np.linspace(0.5, 60, 600)[1:]])
        cg = np.array([cu("Mb", uu, n) for uu in ug])
        cfun = lambda uu: np.interp(uu, ug, cg) if uu > 1e-4 else cg[0]*np.sqrt(1e-4/max(uu, 1e-12))
    else:
        cfun = lambda uu: cu(model, max(uu, 1e-12), n)
    def rhs(nn, y):
        X1, X2, u, P, lnk = y
        eps = 3*(X1*X1 + X2*X2); Y2 = X1*X1 + X2*X2 - 1.0
        return [-X1*(eps - 3) + np.sqrt(1.5)*cP*Y2, -X2*(eps - 3) + np.sqrt(1.5)*cfun(u)*Y2, -S6*X2, -S6*X1, eps - 1]
    return rhs
def wall(nn, y): return y[2]
wall.terminal = True; wall.direction = -1
def far(nn, y): return y[2] - 60.0
far.terminal = True; far.direction = 1
def to_collision(model, n, u0=28.0, maxb=40):
    rhs = make_rhs(model, n); c = n*S2; X = c/S6
    st = [X*e_s[0], X*e_s[1], u0, 0.0, 0.0]
    sol = solve_ivp(rhs, [0, 800], st, events=[wall], rtol=1e-10, atol=1e-12, method="LSODA")
    if not len(sol.t_events[0]): return None
    X1a, X2a, ua, Pa, lk = sol.y_events[0][0]
    th_arr = 60 - np.degrees(np.arctan2(X2a, X1a))
    st = [X1a, -X2a, 1e-7, Pa, lk]; nb = 1
    while True:
        s2 = solve_ivp(rhs, [0, 800], st, events=[wall, far], rtol=1e-10, atol=1e-12, method="LSODA")
        if len(s2.t_events[0]) and nb < maxb:
            X1b, X2b, ub, Pb, lk = s2.y_events[0][0]; st = [X1b, -X2b, 1e-7, Pb, lk]; nb += 1
        else:
            X1f, X2f = s2.y[0, -1], s2.y[1, -1]; break
    v = np.array([-X1f, -X2f]); v /= np.linalg.norm(v)
    kap = np.sqrt(2/3)*S2*(v@e_s)
    return th_arr, kap, nb, v@e_s, v@e_T
p_("\n(B) Her Casimir modeli için duvara varış açısı ve çarpışma üssü κ (V_CY ∝ |t|^{−κ}; düzgün LMT çarpışması: 30°, κ = 0)")
p_("     model     n        varış θ     duvar teması     κ        son yön (ê_s, ê_T)")
RES = {}
for n in [2.0, 1.9766]:
    for m in ["M+", "Mb", "M-"]:
        try:
            r = to_collision(m, n)
        except Exception as ex:
            p_(f"     {m:4s}   {n:6.4f}   sayısal hata: {type(ex).__name__} (duvar yakınında tekil kuvvet)"); continue
        if r is None:
            p_(f"     {m:4s}   {n:6.4f}   duvara varmadı"); continue
        th, kap, nb, cs, cT = r; RES[(m, n)] = r
        p_(f"     {m:4s}   {n:6.4f}   {th:8.3f}°     {nb if nb < 40 else '≥40':>5}        {kap:+.4f}    ({cs:+.3f}, {cT:+.3f})")
p_("   => duvara doğru derinleşen potansiyel (Mb, M−) yörüngeyi duvara bastırır; hiçbir model 30°'lik varışı ve κ = 0'ı vermez.")

# ------------------------------------------------------------------ (C)
p_("\n(C) 3. test: çarpışmanın 11B kaldırması. Çarpışmaya yakın kinasyon (4B Einstein zamanı t): s ∝ |t|^{σ}, t_mod ∝ |t|^{τ},")
p_("    σ = (2/√3) n_s, τ = (2/3) n_T, n_s² + n_T² = 1;  11B metrik  ds² = (s L)^{-1} g_E + s^{1/3} ds²_CY + L² dy²,  L = t_mod s^{−1/3}.")
p_("    Öz zamanda Kasner üsleri (3 uzay, 6 CY, 1 aralık) ve Kretschmann katsayısı C = T⁴ R_abcd R^abcd:")
def kasner(kap):
    sig = -kap; ns = np.sqrt(3)/2*sig
    nT = np.sqrt(max(1 - ns*ns, 0.0))          # çarpışmaya giden kol: aralık sıfıra gider
    tau = 2/3*nT
    q = (2*sig/3 + tau)/2
    px = (1/3 - q)/(1 - q); pc = (sig/6)/(1 - q); py = (tau - sig/3)/(1 - q)
    ps = np.array([px]*3 + [pc]*6 + [py])
    C = 4*np.sum(ps**2*(ps - 1)**2) + 4*sum(ps[i]**2*ps[j]**2 for i in range(10) for j in range(i + 1, 10))
    return px, pc, py, ps.sum(), (ps**2).sum(), C
# formülün sembolik denetimi: 3B Kasner (p1, p2, p3) için Riemann'dan Kretschmann
T = sp.symbols("T", positive=True); p1, p2, p3 = sp.Rational(2, 3), sp.Rational(2, 3), -sp.Rational(1, 3)
xs = sp.symbols("x1:4"); co = [T, *xs]
g = sp.diag(-1, T**(2*p1), T**(2*p2), T**(2*p3)); gi = g.inv()
Gam = [[[sum(gi[a, d]*(sp.diff(g[d, b], co[cc]) + sp.diff(g[d, cc], co[b]) - sp.diff(g[b, cc], co[d])) for d in range(4))/2
         for cc in range(4)] for b in range(4)] for a in range(4)]
def Riem(a, b, cc, d):
    return sp.diff(Gam[a][b][d], co[cc]) - sp.diff(Gam[a][b][cc], co[d]) + sum(Gam[a][cc][e]*Gam[e][b][d] - Gam[a][d][e]*Gam[e][b][cc] for e in range(4))
Kr = 0
for a in range(4):
    for b in range(4):
        for cc in range(4):
            for d in range(4):
                r = Riem(a, b, cc, d)
                if r != 0:
                    Kr += r**2*g[a, a]*gi[b, b]*gi[cc, cc]*gi[d, d]
Kr = sp.simplify(Kr*T**4)
psym = [p1, p2, p3]
Cf = 4*sum(p**2*(p - 1)**2 for p in psym) + 4*sum(psym[i]**2*psym[j]**2 for i in range(3) for j in range(i + 1, 3))
p_(f"    (formül denetimi, 4B Kasner (2/3, 2/3, −1/3): Riemann'dan T⁴K = {Kr}, formülden {sp.nsimplify(Cf)})")
p_("       senaryo                         κ          p_uzay    p_CY      p_aralık   Σp      Σp²      C = T⁴K")
for lab, kap in [("LMT düzgün çarpışması (30°)", 0.0), ("yön eğimi (28,93°)", 0.0215),
                 ("tek döngü (n = 2, M+)", RES.get(("M+", 2.0), [0, 0.483])[1]),
                 ("sabit eğim (n = 1,9766, M+)", RES.get(("M+", 1.9766), [0, 0.492])[1]),
                 ("aksiyon yansıması (Hipotez 2)", -0.49),
                 ("sabit eğim, bulk Casimir (Mb)", RES.get(("Mb", 1.9766), [0, np.nan])[1]),
                 ("sabit eğim, bizim bran (M−)", RES.get(("M-", 1.9766), [0, np.nan])[1])]:
    px, pc, py, s1, s2_, C = kasner(kap)
    p_(f"       {lab:32s} {kap:+.4f}    {px:+.4f}   {pc:+.4f}   {py:+.4f}    {s1:.4f}   {s2_:.4f}   {C:9.4f}")
p_("   => Σp = Σp² = 1: kinasyon tam bir 11B vakum Kasner çözümüne kalkar.  C = 0 (eğrilik yok: sıkıştırılmış Milne × düz uzay)")
p_("      yalnız κ = 0'da olur. κ ≠ 0 iken çarpışma gerçek bir eğrilik tekilliğidir (K ∝ C/T⁴). LMT'ye göre bu kaldırma, branların")
p_("      çarpışma hızının (rapidite) önde gelen mertebesinde tamdır; düzeltmeler rapidite² mertebesindedir ve C'nin O(1)")
p_("      değerini sıfırlayamaz. Yani 5B/11B fiziği κ ≠ 0 bir yaklaşımı düzgün bir çarpışmaya çeviremez: düzgünlük, çarpışmaya")
p_("      gelen yörüngenin yönüyle (30°) belirlenir.")
kk = np.linspace(-0.6, 0.6, 13)
p_("    C(κ) profili: " + ", ".join(f"κ={k:+.1f}: {kasner(k)[5]:.3f}" for k in kk))
open("./casimir49_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
