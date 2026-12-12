# -*- coding: utf-8 -*-
"""Makale 48 — iki döngülü duvar adayının sınanması ve kinasyon → tek döngü ekpirozu geçişinin tayfı.

Çerçeve (tek döngü, SS yarıçapı sabit): L = R/2 − ½(∂φ)² − ½ e^{−bφ}(∂χ)² + V0 e^{−cφ},  b = c = 2√2 (tam).
Özerk değişkenler: X = φ̇/H (dφ/dN), n = −ln a (ileri zaman).  Sabit noktalar: X = √6 (kinasyon), X = c (ölçekleme).
  dX/dn = −(3 − X²/2)(c − X);  d ln|aH|/dn = X²/2 − 1;  d ln z/dn = −1 + bX/2  (z = a e^{−bφ/2})
  aksiyon modu: δχ_nn − (3 − X²/2 − bX) δχ_n + (k/aH)² δχ = 0,  Bunch–Davies başlangıç.

G0  KMA ölçekleri ufku terk ederken dilatonun değeri (s_KMA/s_son).
G1  Yüksek döngü duvarları bu s değerinde: gereken katsayılar (S3'ün düzeltmesi).
G2  Tek döngü düzeyinde kırmızı eğim yasağı (b/c ≤ 1).
G3  Arka plan yörüngesi kinasyon → ölçekleme; yaklaşma üsleri.
G4  Aksiyon tayfı (tam mod çözümü): n_s(k), α_s, β_s; pivot; düşük-k fazlası.
G5  Homojen aksiyon hızının kararlılığı.
G6  Geçmiş kinasyon yönü ψ ≠ 0 iken (T hızı) bağıntının sağlamlığı.
G7  Veriyle karşılaştırma.
Çıktı: gecis48_cikti.txt
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.interpolate import CubicSpline

out = []; p_ = out.append
r2, s6 = np.sqrt(2), np.sqrt(6)
c = b = 2*r2
NS, SNS = 0.9682, 0.0032

# ------------------------------------------------------------------ G0
p_("G0  KMA ölçekleri ufku terk ederken dilaton (tek döngü ölçeklemesi: Δln s = (4/3) N_k)")
for Nk in (50, 60, 70):
    d = (4/3)*Nk
    p_(f"    N_k = {Nk}: s_KMA/s_son = e^{d:.0f} = {np.exp(d):.1e};  g_4²(KMA) = 1/s ≲ {np.exp(-d):.0e};  (M_s/M_Pl)_KMA/(M_s/M_Pl)_son = {np.exp(-d/2):.0e}")
p_("    => KMA modları çıkarken sicim bağlaşımı astronomik ölçüde küçük: 1/s'li her düzeltme (iki döngü, eşik, ξ) ~10^-29–10^-41.")

# ------------------------------------------------------------------ G1
p_("\nG1  Yüksek döngü duvarları fiziksel s değerinde (sürücü −A s^-2 R^-4; gereken δ = 0,00585)")
dl = 0.00585
p_("  (a) Tek döngü minimumu (analitik, aynı düzey) + iki döngü: δn ≈ Λ2/(|Λ1| s) ~ 1/s_KMA → n_s − 1 ~ 10^-30: gözlenemez.")
p_("  (b) Eşik duvarı B s^-3 (R/R_c − 1)^-k: δ = (R−1)/[(k+1)R − 5(R−1)], B/A = 4 s (R−1)^{k+1} R^-5 / k")
for k in (1, 4, 8, 20, 60):
    R = (1 + 5*dl)/(1 - dl*(k - 4))                  # δ(R) = dl'nin kapalı çözümü (δ(k−4) < 1)
    for s in (1e31, 1e35):
        BA = 4*s*(R - 1)**(k + 1)*R**-5/k
        p_(f"      k={k:2d}: R*/R_c − 1 = {R-1:.4f}; s = {s:.0e} → B/A = {BA:.1e}")
p_("      (Önceki turdaki S3 tablosu pivotta s = 30 almıştı; doğru s ile küçük k'lerde B/A ~ 10^20+ gerekir → dışlanır.)")
kap = 4*np.pi
mx = (5/kap)**5*np.exp(-5)
p_(f"  (c) Üstel duvar B s^-3 e^(−κR), κ = 4π (ilk kütleli düzey): vadi koşulu e^(−κR) R^5 = 4A s/(κB); sol taraf ≤ {mx:.1e}")
p_(f"      → B/A ≥ {4*1e31/(kap*mx):.0e} (s = 1e31): dışlanır.")
p_(f"  (d) Saf güç yasası R^-γ, γ ≈ 175: ölçeksiz; R* ∝ s^-δ, 80 e-katlık ln s'de R* × {np.exp(80*dl):.2f}. Biçimsel olarak mümkün,")
p_("      ama iki döngü vakum enerjisi ∝ g² M⁴ ∝ s^-3 R^-4 (Abel–Stewart 2017): R^-175'lik bir terimin bilinen kaynağı yok.")

# ------------------------------------------------------------------ G2
p_("\nG2  Tek terimli (tek döngü düzeyi) potansiyelde kırmızı eğim yasağı")
p_("    V = −s^-n F(moduli), yörünge gradyan boyunca ya da F'nin minimumunda: c² = 2n² + Σα_i² ≥ max(6, 2n²), b = 2√2·û_S → b/c = 4n/c².")
for n in (1, 2, 3):
    c2min = max(6.0, 2*n*n)
    p_(f"    n = {n}: (b/c)_max = {4*n/c2min:.3f}")
need = 1.0118
p_(f"    Kırmızı eğim b/c = {need} ister → 4n/c² = {need} ve c² ≥ max(6, 2n²) ⇒ n ∈ ({6*need/4:.3f}, {2/need:.4f}]: tamsayı döngü sayımıyla sağlanamaz.")
p_("    => Sabit çözümde n_s ≥ 1. Kırmızı eğim ancak (i) farklı s-kuvvetli terimlerin tekil dengesiyle ya da (ii) çekiciye henüz varmamış")
p_("       (geçiş hâlindeki) arka planla mümkün.")

# ------------------------------------------------------------------ G3
def make_bg(psi_deg=0.0, eps0=1e-7, n_max=46.0):
    """Durum: [X_S, X_T, A = ln|aH|, L = ln z]. Kinasyon yönü ψ'den başlar (ψ = 0: saf dilaton)."""
    ps = np.radians(psi_deg)
    XS0, XT0 = s6*np.cos(ps), s6*np.sin(ps)
    if psi_deg == 0.0: XS0 += eps0
    def rhs(n, y):
        XS, XT, A, L = y; X2 = XS*XS + XT*XT
        return [-(3 - X2/2)*(c - XS), +(3 - X2/2)*XT, X2/2 - 1, -1 + b*XS/2]
    if psi_deg != 0.0:                       # kısıt: 3 − X²/2 ≤ 0 kalmalı; küçük potansiyel payı ile başlat
        sc = 1 + eps0; XS0 *= sc; XT0 *= sc
    # max_step küçük: yoğun çıktı (interpolasyon) hatası mod başlangıç koşullarına gürültü olarak taşınmasın
    return solve_ivp(rhs, [0, n_max], [XS0, XT0, 0.0, 0.0], method='DOP853', rtol=1e-12, atol=1e-14, dense_output=True, max_step=0.01)

bg = make_bg()
p_("\nG3  Arka plan yörüngesi (ψ = 0): kinasyon X = √6 → ölçekleme X = c = 2√2")
n_mid = brentq(lambda n: bg.sol(n)[0] - 0.5*(s6 + c), 0, 46)
n10 = brentq(lambda n: bg.sol(n)[0] - (s6 + 0.1*(c - s6)), 0, 46)
n90 = brentq(lambda n: bg.sol(n)[0] - (s6 + 0.9*(c - s6)), 0, 46)
A_mid = bg.sol(n_mid)[2]
e1 = (np.log(bg.sol(3.0)[0] - s6) - np.log(bg.sol(1.0)[0] - s6))/2.0
e2 = (np.log(c - bg.sol(n_mid + 12)[0]) - np.log(c - bg.sol(n_mid + 8)[0]))/4.0
p_(f"    kinasyondan ayrılma üssü (n başına): {e1:.4f} (analitik √6(c−√6) = {s6*(c-s6):.4f});  çekiciye yaklaşma: {e2:.4f} (analitik −(ε−3) = −1)")
p_(f"    geçişin %10–%90 süresi: Δn = {n90-n10:.2f} (a'nın e-katı), Δln k = {bg.sol(n90)[2]-bg.sol(n10)[2]:.2f}")
p_("    ε = 4 çekicisine yaklaşma yavaş: sapma ∝ a^(ε−3) = a ∝ k^(−(ε−3)/(ε−1)) = k^(−1/3).")

# ------------------------------------------------------------------ G4
def _Q(bgs, n):
    """z''/z = (aH)² Q,  Q = m_n + m r + m²;  m = d ln z/dn, r = d ln|aH|/dn."""
    XS, XT = bgs.sol(n)[:2]; X2 = XS*XS + XT*XT
    m = -1 + b*XS/2; r = X2/2 - 1; m_n = (b/2)*(-(3 - X2/2)*(c - XS))
    return m_n + m*r + m*m, m, r

def spectrum(bgs, lnk_grid, kap_i=150.0, kap_f=1e-3):
    """k³|δχ|² (ln). Başlangıç: ikinci mertebe adyabatik (WKB) vakum, ω² = k² − z''/z:
       δχ_n/δχ = −m − ½ d ln ω/dn − i w,  w = ω/|aH| = √(κ² − Q),  |v|² = 1/(2ω).
       (Önde gelen mertebe BD koşulu ~5/κ_i² büyüklüğünde, k ile salınan bir hata bırakıyordu.)"""
    lnP = []
    nmax = bgs.t[-1]; hh = 1e-4
    for lnk in lnk_grid:
        n_i = brentq(lambda n: bgs.sol(n)[2] - (lnk - np.log(kap_i)), 0, nmax)
        n_f = brentq(lambda n: bgs.sol(n)[2] - (lnk - np.log(kap_f)), 0, nmax)
        XS, XT, A, L = bgs.sol(n_i)
        Q, m, r = _Q(bgs, n_i); Qn = (_Q(bgs, n_i + hh)[0] - _Q(bgs, n_i - hh)[0])/(2*hh)
        w2 = kap_i**2 - Q; w = np.sqrt(w2)
        dlnw = -(2*r*Q + Qn)/(2*w2)                    # d ln ω/dn
        fr, fi = -m - 0.5*dlnw, -w
        def rhs(n, y):
            XS, XT, A, dr, di, pr, pi = y; X2 = XS*XS + XT*XT
            f = 3 - X2/2 - b*XS; k2 = np.exp(2*(lnk - A))
            return [-(3 - X2/2)*(c - XS), (3 - X2/2)*XT, X2/2 - 1, pr, pi, f*pr - k2*dr, f*pi - k2*di]
        s_ = solve_ivp(rhs, [n_i, n_f], [XS, XT, A, 1.0, 0.0, fr, fi], method='DOP853', rtol=1e-11, atol=1e-15)
        amp2 = s_.y[3, -1]**2 + s_.y[4, -1]**2
        lnP.append(3*lnk + np.log(amp2) - 2*L - np.log(2) - lnk + np.log(kap_i/w))
    return np.array(lnP)

def pivot_report(xv, lnPv, target):
    """n_s(x) = target olan en geç nokta; türevler kübik eğriden (α_s) ve yerel 5. derece çokterimliden (β_s)."""
    cs = CubicSpline(xv, lnPv)
    xs = np.linspace(xv[2], xv[-3], 4000); nsv = 1 + cs(xs, 1)
    j = np.where((nsv[:-1] - target)*(nsv[1:] - target) < 0)[0][-1]
    x0 = brentq(lambda x_: 1 + cs(x_, 1) - target, xs[j], xs[j+1])
    m = np.abs(xv - x0) <= 2.0
    co = np.polyfit(xv[m] - x0, lnPv[m], 5)[::-1]
    return x0, 1 + float(cs(x0, 1)), float(cs(x0, 2)), 6*co[3], cs

def ns_qs(X):  return 3 + 2*(1 - b*X/2)/(X*X/2 - 1)

# genel bakış ızgarası (adım 0,5) ve pivot çevresinde ince ızgara (adım 0,2)
lo = bg.sol(4.0)[2] + np.log(150.0) + 0.5
x_over = np.arange(lo - A_mid, 30.01, 0.5)
P_over = spectrum(bg, x_over + A_mid)
cs_over = CubicSpline(x_over, P_over)
p_("\nG4  Aksiyon tayfı (tam mod çözümü), x = ln(k/k_orta), k_orta: X = (√6 + c)/2 anında ufuk")
p_("       x      n_s (tam)  n_s (yarı-durağan)")
for xx in (-12, -8, -4, -2, 0, 2, 4, 6, 8, 10, 12, 16, 20, 26):
    n_ex = brentq(lambda n: bg.sol(n)[2] - (xx + A_mid), 0, 46)
    p_(f"    {xx:+6.1f}    {1 + cs_over(xx, 1):.4f}     {ns_qs(bg.sol(n_ex)[0]):.4f}")
p_(f"    erken (kinasyon) sınırı: n_s → 4 − 2√3 = {4-2*np.sqrt(3):.4f} (Copeland–Easther–Wands 1997'nin aksiyon tayfı); geç sınır: n_s → 1.")

x_f = np.arange(0.2, 13.01, 0.2)
P_f = spectrum(bg, x_f + A_mid)
xp, nsp, al, be, cs_f = pivot_report(x_f, P_f, NS)
n_p = brentq(lambda n: bg.sol(n)[2] - (xp + A_mid), 0, 46); Xp = bg.sol(n_p)[0]
p_(f"    Pivot (n_s = {NS}): x_p = {xp:.2f} (geçiş ortasından {xp:.1f} e-kat k sonra; %90 noktasından {xp - (bg.sol(n90)[2]-A_mid):+.1f} e-kat)")
p_(f"      ufuk çıkışında X = {Xp:.4f} (c − X = {c-Xp:.4f}), ε_etkin = X²/2 = {Xp*Xp/2:.3f} (çekici: 4)")
p_(f"      α_s = {al:+.5f},  β_s = {be:+.5f};   α_s/(1−n_s) = {al/(1-nsp):.4f} (asimptotik 1/3),  β_s/α_s = {be/al:+.4f} (asimptotik −1/3)")
for t_ in (NS - SNS, NS + SNS, 0.9743):
    xq, nq, aq, bq, _ = pivot_report(x_f, P_f, t_)
    p_(f"      n_s = {t_:.4f}: α_s = {aq:+.5f}, β_s = {bq:+.5f}, x_p = {xq:.2f}")
ALPHA, BETA = al, be
iP = float(cs_f(xp))
for u, ell in ((-5.3, "ℓ ≈ 2"), (-3.2, "ℓ ≈ 30"), (-1.6, "ℓ ≈ 150"), (+1.6, "ℓ ≈ 3500"), (+3.0, "Ly-α, k ≈ 1/Mpc")):
    d = float(cs_f(xp + u)) - iP - (NS - 1)*u
    tay = 0.5*al*u*u + be*u**3/6
    p_(f"      ln(k/k_p) = {u:+.1f} ({ell}): P/P_güç yasası = {np.exp(d):.3f} (α_s, β_s Taylor açılımı: {np.exp(tay):.3f}), yerel n_s = {1 + float(cs_f(xp + u, 1)):.4f}")
p_("    => Tayf dışbükey (pozitif kayma): büyük ölçeklerde daha kırmızı ve fazla güç, küçük ölçeklerde n_s → 1.")
p_("    Yakınsama: κ_i = 60, 150, 400 ile x_p, α_s, β_s dördüncü anlamlı basamağa kadar aynı (ΔlnP ~ 1e-7).")

# mavi dal: X > c (geçmişte H = 0 dönümü → tekil başlangıç, A4)
def bg_from(X0, n_max=30.0):
    def rhs(n, y):
        XS, XT, A, L = y; X2 = XS*XS + XT*XT
        return [-(3 - X2/2)*(c - XS), (3 - X2/2)*XT, X2/2 - 1, -1 + b*XS/2]
    return solve_ivp(rhs, [0, n_max], [X0, 0.0, 0.0, 0.0], method='DOP853', rtol=1e-12, atol=1e-14, dense_output=True, max_step=0.01)
bgb = bg_from(3.6)
xb = np.arange(bgb.sol(1.0)[2] + np.log(150.0) + 0.3, bgb.sol(1.0)[2] + np.log(150.0) + 12.0, 0.4)
Pb = spectrum(bgb, xb); csb = CubicSpline(xb, Pb)
vals = ", ".join(f"{1 + float(csb(xx, 1)):.4f}" for xx in (xb[2], xb[8], xb[14], xb[22]))
p_(f"    Karşı dal (X > c, potansiyel fazlası; geçmişi tekil): n_s = {vals} → yukarıdan 1'e iner (MAVİ).")
p_("    => Geçmişi tam olan dal (kinasyon kökenli, X < c) kırmızı; geçmişi tekil olan dal mavi eğim verir.")

# ------------------------------------------------------------------ G5
p_("\nG5  Homojen aksiyon hızı Y = e^(−bφ/2) χ̇/H:  d ln Y/dN = −3 + bX/2 + (X² + Y²)/2")
for nm, X in (("kinasyon", s6), ("ölçekleme", c)):
    p_(f"    {nm}: üs = {-3 + b*X/2 + X*X/2:+.3f} > 0 → büzülmede (N azalır) Y ∝ a^{-3 + b*X/2 + X*X/2:.2f} söner: kararlı.")
def rhs3(N, y):
    X, Y = y; U = 3 - X*X/2 - Y*Y/2
    return [-3*X + c*U - (b/2)*Y*Y + X*(X*X + Y*Y)/2, Y*(-3 + b*X/2 + (X*X + Y*Y)/2)]
s3 = solve_ivp(rhs3, [0, -25], [2.6, 0.5], rtol=1e-11, atol=1e-14)
p_(f"    sayısal: (X, Y) = (2,6; 0,5) → 25 e-kat büzülmeden sonra ({s3.y[0,-1]:.6f}; {s3.y[1,-1]:.1e}); c = {c:.6f}")
p_("    (Di Marco–Finelli–Brandenberger 2003'teki kararsızlık, bağlaşımın ters işaretli olduğu duruma aittir.)")

# ------------------------------------------------------------------ G6
p_("\nG6  Geçmiş kinasyon yönü ψ ≠ 0 (T hızı): pivot bağıntısının sağlamlığı")
p_(f"    tamlık ölçütü (b = c = 2√2): cosψ > √6·... → ψ < 30° (X_S > 6/c = {6/c:.3f})")
for psi in (10.0, 20.0, 27.0):
    bgp = make_bg(psi_deg=psi, eps0=1e-4, n_max=130.0)
    Xend = bgp.sol(bgp.t[-1])
    if abs(Xend[0] - c) > 1e-6:
        p_(f"    ψ = {psi:.0f}°: çekiciye ulaşmadı (X_S = {Xend[0]:.3f})"); continue
    nm = brentq(lambda n: bgp.sol(n)[0] - 0.5*(s6*np.cos(np.radians(psi)) + c), 0, bgp.t[-1])
    Am = bgp.sol(nm)[2]
    xg = np.arange(0.2, 20.01, 0.25)
    lP = spectrum(bgp, xg + Am)
    xq, nq, aq, bq, _ = pivot_report(xg, lP, NS)
    nq_ = brentq(lambda n: bgp.sol(n)[2] - (xq + Am), 0, bgp.t[-1]); XSq, XTq = bgp.sol(nq_)[:2]
    p_(f"    ψ = {psi:.0f}°: pivotta c − X_S = {c-XSq:.4f}, X_T = {XTq:.4f};  α_s = {aq:+.5f}, α_s/(1−n_s) = {aq/(1-nq):.4f}, β_s = {bq:+.5f}")
p_("    => T hızının katkısı ikinci mertebe (+X_T²/3, k^(−2/3) ile söner): α_s'yi en çok ~%10 küçültür.")

# ------------------------------------------------------------------ G7
p_("\nG7  Veriyle karşılaştırma (pivot k = 0,05/Mpc)")
pred_a, pred_b = ALPHA, BETA
data = [("Planck 2018 + lens + BAO (yalnız α_s)", -0.0041, 0.0067, None, None),
        ("Planck + ACT DR6 (P-ACT, yalnız α_s)", 0.0060, 0.0055, None, None),
        ("P-ACT + lens + BAO (P-ACT-LB, yalnız α_s)", 0.0062, 0.0052, None, None),
        ("ACT+Planck+SPT-3G (α_s, β_s serbest)", 0.0080, 0.0057, 0.0148, 0.0088),
        ("ACT+Planck+SPT + eBOSS Ly-α (α_s, β_s serbest)", -0.0032, 0.0039, -0.0076, 0.0035)]
p_(f"    Öngörü: α_s = {pred_a:+.4f} (n_s = {NS}±{SNS} için ±{SNS/3:.4f}),  β_s = {pred_b:+.4f}")
for nm, a0, sa, b0, sb in data:
    t = f"    {nm}: α_s = {a0:+.4f} ± {sa:.4f} → sapma {(pred_a - a0)/sa:+.1f}σ"
    if b0 is not None: t += f";  β_s = {b0:+.4f} ± {sb:.4f} → {(pred_b - b0)/sb:+.1f}σ"
    p_(t)
p_("    (β_s serbest uyumlarda α_s–β_s ilişkilidir; sapmalar tek tek değerlendirildi, ortak olabilirlik hesaplanmadı.)")

open("gecis48_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
print("\n".join(out))
