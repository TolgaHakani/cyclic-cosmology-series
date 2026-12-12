# -*- coding: utf-8 -*-
"""
gecerlilik49.py — Makale 49: beş boyutlu geçerlilik sınaması.

Dört boyutlu (modül uzayı) tarif, 5B'nin gradyan açılımının önde gelen mertebesidir. Açılım parametresi, 4B eğriliğinin
orbifold Kaluza–Klein ölçeğine oranıdır. Heterotik M-kuramında (S = V + iσ, T = R V^{1/3} + iχ; K = −ln(S+S̄) − 3 ln(T+T̄))
orbifoldun Einstein çerçevesindeki uzunluğu L_E = t^{3/2} (M_Pl = 1), dolayısıyla
        ε_g ≡ (L_E)² · K_E = t³ · K_E ,      K_E = 4B eğrilik ölçeği (|R_μν| ya da H²).
(A) Güney kutbunda 4B geometri düzgündür: O(4) denklemlerinden a''/a = (1 − a'²)/a² = −V_SP/3 (φ' = 0); yani kutbun
    çevresi yerel olarak sabit eğrilikli bir toptur, ε_g orada sonludur. 5B'de önde gelen mertebe: BPS statik iki bran
    çözümü × (düz top), tam bir 5B çözümdür (eğrilik sıfırken).  Bu, LOSW denklemleriyle sembolik olarak denetlenir.
(B) Karmaşık eyer boyunca |K_E|/|V_SP| profili (ε = 4, tek döngü): ε_g en küçük değerini kutupta alır, ekpirotik evre
    boyunca büyür.
(C) Ölçüyle birleşim: ε_g(kutup)/ε_g(kip çıkışı) = |V_SP|/|V_*| = 16 e^{−8N/3}.
(D) Sayısal ölçek: m_KK = t^{−3/2} M_Pl;  ε_g = (H/m_KK)².
"""
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

# ------------------------------------------------------------------ (A)
p_("(A) 5B önde gelen mertebe: LOSW denklemleri (K = 1/2, U = U0 e^{−2φ}, U0 = 1/6; β = 1), ds² = dy² + A(y)² ĝ_4,  R̂_μν = 3k ĝ_μν")
y, k = sp.symbols("y k", real=True)
ph = sp.Function("phi")(y); A = sp.Function("A")(y)
U0 = sp.Rational(1, 6); U = U0*sp.exp(-2*ph); Kc = sp.Rational(1, 2)
E1 = sp.diff(ph, y, 2) + 4*sp.diff(A, y)/A*sp.diff(ph, y) - sp.diff(U, ph)/Kc          # dilaton
E2 = -4*sp.diff(A, y, 2)/A - (Kc*sp.diff(ph, y)**2 + sp.Rational(2, 3)*U)               # R_yy
E3 = -(sp.diff(A, y, 2)/A + 3*sp.diff(A, y)**2/A**2) + 3*k/A**2 - sp.Rational(2, 3)*U   # R_μν
c0 = sp.symbols("c0", positive=True)
phs = sp.log(c0 + sp.sqrt(2)*y)                 # e^φ = c0 + √2 y  (BPS: φ' = √2 e^{−φ})
As = (c0 + sp.sqrt(2)*y)**sp.Rational(1, 6)     # A'/A = e^{−φ}/(3√2)  →  A ∝ e^{φ/6}
sub = {ph: phs, A: As}
res = [sp.simplify(e.subs({sp.diff(ph, y, 2): sp.diff(phs, y, 2), sp.diff(ph, y): sp.diff(phs, y),
                           sp.diff(A, y, 2): sp.diff(As, y, 2), sp.diff(A, y): sp.diff(As, y)}).subs(sub)) for e in (E1, E2, E3)]
p_(f"   BPS çözümü e^φ = c0 + √2 y,  A = e^(φ/6):  dilaton artığı = {res[0]},  R_yy artığı = {res[1]},  R_μν artığı = {sp.simplify(res[2])}")
p_("   => k = 0 iken artıklar sıfırdır: dünya hacmi herhangi bir Ricci-düz 4B metrik olabilir; düz top (güney kutbunun çevresi)")
p_("      tam bir 5B çözümdür ve kutupta düzgündür.  k ≠ 0 artığı 3k/A²: eğrilik, gradyan açılımında ilk düzeltmedir, kaynağı")
p_("      4B potansiyeldir (tek döngü Casimir enerjisi; klasik 5B eylemde yoktur).")
p_("   Bran gerilimleri: birleşme koşulu A'/A = λ/6, φ' = λ'(φ)  →  λ_BPS = √2 e^{−φ} (iki uçta da sağlanır; aralık L serbest modüldür)")

# ------------------------------------------------------------------ (B)
p_("\n(B) Karmaşık eyer boyunca eğrilik ölçeği (ε = 4, V = −e^{−cφ}, c = 2√2, φ_SP = iφ^I, φ^I = −π ε/((ε−1)c); |V_SP| = 1)")
c = 2*np.sqrt(2.0); eps = 4.0
phiI = -np.pi*eps/(eps - 1)/c
def f(yv):
    a, ap, p, pp = yv
    V = -np.exp(-c*p); Vp = c*np.exp(-c*p)
    return np.array([ap, -(a/3)*(pp*pp + V), pp, -3*ap/a*pp + Vp])
def path(y0, t0, t1, n=1):
    d = t1 - t0
    sol = solve_ivp(lambda l, yy: d*f(yy), [0, 1], y0, rtol=1e-12, atol=1e-14, method="DOP853", dense_output=True)
    return sol
t0 = 1e-3
phSP = 1j*phiI; VSP = -np.exp(-c*phSP); VpSP = c*np.exp(-c*phSP)
y0 = np.array([t0 - VSP*t0**3/18*0, 1 + 0j, phSP + VpSP*t0**2/8, VpSP*t0/4], dtype=complex)
a0 = t0*(1 - VSP*t0**2/18); y0[0] = a0; y0[1] = 1 - VSP*t0**2/6
tc = 1.223409*np.exp(-1j*np.pi/(2*(eps - 1)))
s1 = path(y0, t0, tc)
def curv(yv):
    a, ap, p, pp = yv
    V = -np.exp(-c*p)
    K1 = -(pp*pp + V)/3                 # −a''/a ... a''/a
    K2 = (1 - ap*ap)/(a*a)
    return V, max(abs(K1), abs(K2), abs(pp*pp))
p_("     yol                     |a|        Im a/Re a     |V|/|V_SP|    |K_E|/|V_SP|")
rows = []
for l in [0.0, 0.25, 0.5, 0.75, 0.9]:
    yv = s1.sol(l); V, K = curv(yv)
    p_(f"   kutup→τ_c  l = {l:4.2f}     {abs(yv[0]):8.4f}   {yv[0].imag/yv[0].real:+10.2e}    {abs(V):10.4f}    {K:10.4f}")
# klasik kol: τ = τ_c'den önce durup Lorentzçi yön: τ = τ_c^* + i·t yerine, çöküşe yaklaşırken (−t) ∝ uzaklık; τ_c'ye ışın boyunca yaklaş
for l in [0.97, 0.99, 0.997, 0.999]:
    yv = s1.sol(l); V, K = curv(yv)
    p_(f"   τ_c'ye yaklaşma l = {l:5.3f}  {abs(yv[0]):8.4f}   {yv[0].imag/yv[0].real:+10.2e}    {abs(V):10.4f}    {K:10.4f}")
Vk, Kk = curv(s1.sol(0.0))
p_(f"   kutupta |K_E|/|V_SP| = {Kk:.4f} (beklenen 1/3 = 0,3333);  ε_g(kutup) = t³|V_SP|/3")
p_("   => eğrilik ölçeği kutupta en küçüktür ve ekpirotik evre boyunca (çöküşe doğru) |V| ile birlikte büyür; 4B tarifin en")
p_("      güvenilir olduğu yer yaratılıştır.  Kutup çevresinde τ < L_E bölgesi bir bozulma bölgesi DEĞİLDİR: orada geometri yerel")
p_("      olarak düz/sabit eğriliklidir; S³ dilimlerinin 1/τ² eğriliği koordinat etkisidir.")

# ------------------------------------------------------------------ (C)
p_("\n(C) Ölçüyle birleşim:  ε_g(kutup)/ε_g(kip çıkışı) ≈ |V_SP|/|V_*| = 16 e^{−8N/3}")
for N in [5, 10, 20, 40]:
    p_(f"   N = {N:3d}:  oran = {16*np.exp(-8*N/3):.2e}")
p_("   => yaratılışın 5B geçerliliği, gözlenen kiplerin üretildiği ekpirotik evrenin geçerliliğinden (Makale 47'nin zaten")
p_("      gerektirdiği) kendiliğinden çıkar; ölçü N'yi büyüttükçe kutup daha da güvenli olur.")

# ------------------------------------------------------------------ (D)
p_("\n(D) Sayısal ölçek: m_KK = t^{−3/2} M_Pl (indirgenmiş Planck kütlesi 2,435e18 GeV);  ε_g = (H/m_KK)²")
MPl = 2.435e18
for mkk in [1e15, 1e16, 1e17]:
    t3 = (MPl/mkk)**2
    for H in [1e-5, 1e-6]:
        p_(f"   m_KK = {mkk:.0e} GeV (t³ = {t3:.1e}), H = {H:.0e} M_Pl:  ε_g = {t3*H*H:.1e}")
p_("   => kip çıkışında H ≲ 1e−5 M_Pl ve m_KK ≳ 1e15 GeV için ε_g ≲ 6e−4; yaratılışta çok daha küçük.  Açılım yalnız")
p_("      çarpışmaya yakın (H → m_KK) bozulur; bu, ateşin zaten beş boyutlu bir olay olmasıyla uyumludur.")
p_("   Uyarı: t³ = (M_Pl/m_KK)² bağıntısı 2π ve hacim çarpanlarını içermez (mertebe düzeyinde).")
open("./gecerlilik49_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
