# -*- coding: utf-8 -*-
"""
bran48_yorunge.py — Makale 48 hazırlığı: ilk ateşin branlarının koreografisi.

Lehners–McFadden–Turok (LMT) modül uzayı: S = 6∫[−a'² + a²(ψ'² + χ'²)], sınır χ = 0 (negatif gerilimli branın
bükülme çarpanının sıfırına değdiği yer). Kanonik alanlar: P = √6 ψ, u = −√6 χ ≥ 0 (duvara uzaklık).
   V_+ = s ∝ e^{√3ψ} cosh^{3/2}(2χ),  V_- = s − y ∝ e^{√3ψ} |sinh 2χ|^{3/2},  ξ = y/s = 1 − tanh^{3/2}(2|χ|).

(1) Makale 47'nin tam Kähler potansiyeli K = −3 ln[s^{4/3} − (s−y)^{4/3}] LMT'nin düz yarı düzlemine eşit mi? (sympy)
(2) Yönler: dilaton yönü ê_s, T yönü ê_T; LMT'nin düzgün çarpışma çözümünün duvara geliş açısı θ_LMT.
(3) Kinasyonda dilaton aksiyonunun tayfı: n_s = 4 − 2√3 cos θ; gözlenen n_s için θ; çarpışmadaki CY hacmi üssü.
(4) Tek döngü potansiyeli V = −A s_eff^{-2} ile ölçekleme çekicisinden duvara: geliş açısı, yansıma, son yön.
(5) Tam Kähler metriğinde aksiyon kinetik matrisinin eğimi (b) LMT doğrusu boyunca.
"""
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp

out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

S6 = np.sqrt(6.0)

# ------------------------------------------------------------------ (1) Kähler ↔ LMT
p_("(1) Tam Kähler potansiyeli ile LMT modül uzayının karşılaştırılması")
psi, chi = sp.symbols("psi chi", real=True)
s_, y_ = sp.symbols("s y", positive=True)
K = -3*sp.log(s_**sp.Rational(4, 3) - (s_ - y_)**sp.Rational(4, 3))
Hs = sp.hessian(K, (s_, y_))
# χ < 0 bölgesi: |sinh 2χ| = −sinh 2χ ; işareti düşürmek için χ → −|χ| yerine x = |χ| > 0 kullan
x = sp.symbols("x", positive=True)
s_of = sp.exp(sp.sqrt(3)*psi)*sp.cosh(2*x)**sp.Rational(3, 2)
vm_of = sp.exp(sp.sqrt(3)*psi)*sp.sinh(2*x)**sp.Rational(3, 2)
y_of = s_of - vm_of
J = sp.Matrix([[sp.diff(s_of, psi), sp.diff(s_of, x)], [sp.diff(y_of, psi), sp.diff(y_of, x)]])
G = sp.Rational(1, 4)*J.T*Hs.subs({s_: s_of, y_: y_of})*J      # gerçek kısımların metriği: (1/4) Hess K
for (pv, xv) in [(0.3, 0.05), (-1.2, 0.4), (2.0, 1.7), (0.0, 3.0)]:
    Gn = np.array(G.subs({psi: pv, x: xv}).evalf(30), dtype=float)
    p_(f"   ψ={pv:+.2f}, |χ|={xv:.2f}: G = [[{Gn[0,0]:.6f}, {Gn[0,1]:+.2e}], [{Gn[1,0]:+.2e}, {Gn[1,1]:.6f}]]   (beklenen 3·1)")
Kval = sp.simplify(K.subs({s_: s_of, y_: y_of}))
p_("   K(ψ,χ) =", sp.simplify(sp.expand_log(Kval, force=True)))
p_("   => (1/4)Hess K = 3(dψ² + dχ²): Makale 47'nin tam Kähler metriği LMT'nin düz yarı düzlemidir; s = V_+, s−y = V_-.")

# ------------------------------------------------------------------ (2) yönler
p_("\n(2) Yönler (kanonik (P, u) düzlemi; duvar u = 0, P ekseni duvara paralel)")
# zayıf bağlaşım: ln s = √3ψ + 3|χ| = P/√2 + √(3/2) u ; ln y = √3ψ − |χ| = P/√2 − u/√6
e_s = np.array([1/np.sqrt(2), np.sqrt(1.5)])/np.sqrt(2)       # φ_S = ln s/√2 → birim vektör
e_T = np.sqrt(1.5)*np.array([1/np.sqrt(2), -1/S6])            # φ_T = √(3/2) ln y
p_(f"   ê_s = ({e_s[0]:.4f}, {e_s[1]:.4f}), |ê_s| = {np.linalg.norm(e_s):.4f};  ê_T = ({e_T[0]:.4f}, {e_T[1]:.4f}), |ê_T| = {np.linalg.norm(e_T):.4f};  ê_s·ê_T = {e_s@e_T:+.1e}")
# LMT ölçekleme çözümü: e^ψ = |2y0τ|^{√3/4}, e^χ = |4αy0τ|^{1/4}; geçmişte |χ| büyük; ileri zamanda ψ ve |χ| azalır
v_in = -np.array([np.sqrt(3)/4, 0.25]); v_in /= np.linalg.norm(v_in)
v_out = v_in*np.array([1, -1])
th_LMT = np.degrees(np.arctan2(-(v_in@e_T), -(v_in@e_s)))
p_(f"   LMT geliş hızı (P,u) = ({v_in[0]:.4f}, {v_in[1]:.4f}): −ê_s bileşeni {-(v_in@e_s):.4f}, −ê_T bileşeni {-(v_in@e_T):.4f} → θ_LMT = {th_LMT:.3f}°")
p_(f"   yansımadan sonra (P,u) = ({v_out[0]:.4f}, {v_out[1]:.4f}): ê_s bileşeni {v_out@e_s:+.1e} (CY hacmi sabit), ê_T bileşeni {v_out@e_T:+.4f} (aralık kapanır)")
p_(f"   duvarın normali ile dilaton yönü arasındaki açı: {np.degrees(np.arccos(e_s[1])):.3f}°")

# ------------------------------------------------------------------ (3) kinasyonda aksiyon tayfı
p_("\n(3) Kinasyonda dilaton aksiyonu: Ω² ∝ s^{-2}, z = aΩ ∝ |η|^q, q = 1/2 − (√6/4) b_eff, b_eff = 2√2 cos θ")
def ns_kin(th_deg):
    return 4 - 2*np.sqrt(3)*np.cos(np.radians(th_deg))
for th in [0, 10, 20, 27, 28, 28.93, 29, 30, 31, 35]:
    p_(f"   θ = {th:6.2f}°: b_eff = {2*np.sqrt(2)*np.cos(np.radians(th)):.4f}, n_s = {ns_kin(th):.4f}")
ns_obs, sig = 0.9682, 0.0032
th_obs = np.degrees(np.arccos((4 - ns_obs)/(2*np.sqrt(3))))
th_lo = np.degrees(np.arccos((4 - (ns_obs - sig))/(2*np.sqrt(3))))
th_hi = np.degrees(np.arccos((4 - (ns_obs + sig))/(2*np.sqrt(3))))
p_(f"   gözlenen n_s = {ns_obs} ± {sig} → θ = {th_obs:.3f}° ({th_lo:.3f}° … {th_hi:.3f}°); LMT'den fark {30-th_obs:.3f}° ± {(th_hi-th_lo)/2:.3f}°")
p_(f"   LMT yönünde (30°) n_s = {ns_kin(30):.6f}: tam ölçek değişmez")
# saf kinasyonda, θ yönünde gelip duvardan yansıyan yörüngede çarpışmadaki CY hacmi: s ∝ |t|^{-κ}
def kappa_V(th_deg):
    th = np.radians(th_deg)
    vin = -(np.cos(th)*e_s + np.sin(th)*e_T); vout = vin*np.array([1, -1])
    dlns_dlam = np.sqrt(2)*(vout@e_s)            # ln s = √2 φ_S
    return np.sqrt(2/3)*dlns_dlam                # λ = √(2/3) ln(1/|t|) çöküşe doğru artar → s ∝ |t|^{-κ}
for th in [0, 20, 28, th_obs, 30, 32]:
    p_(f"   θ = {th:6.3f}°: çarpışmada V_CY ∝ |t|^(−κ), κ = {kappa_V(th):+.4f}   [(2/3)(1−n_s) = {(2/3)*(1-ns_kin(th)):+.4f}]")
p_("   => saf kinasyonda κ ≈ (2/3)(1 − n_s): kırmızı eğim, çarpışmada CY hacminin zayıf ıraksaması demektir; κ = 0 ⇔ n_s = 1 ⇔ θ = 30°.")

# ------------------------------------------------------------------ (4) tek döngü potansiyeliyle duvara yolculuk
p_("\n(4) V = −A s_eff^{-2}, s_eff = s − κ_y·y: ölçekleme çekicisinden (ε = 4) duvara, yansıma ve son yön")
def lnseff_grad(u, kap):
    """ln s_eff = P/√2 + g(u);  g(u) = ln[cosh^{3/2} − κ(cosh^{3/2} − sinh^{3/2})],  w = 2u/√6"""
    w = 2*u/S6
    ch, sh = np.cosh(w), np.sinh(w)
    A_ = ch**1.5; B_ = sh**1.5 if sh > 0 else 0.0
    f = (1 - kap)*A_ + kap*B_
    dA = 1.5*np.sqrt(ch)*sh*(2/S6); dB = 1.5*np.sqrt(max(sh, 0.0))*ch*(2/S6)
    return ((1 - kap)*dA + kap*dB)/f
def rhs(n, yv, kap):
    X1, X2, u, P = yv
    eps = 3*(X1*X1 + X2*X2); Y2 = X1*X1 + X2*X2 - 1.0
    c1 = np.sqrt(2.0); c2 = 2*lnseff_grad(u, kap)          # V ∝ exp(−2 ln s_eff): c_i = −∂ ln|V|/∂Φ_i
    return [-X1*(eps - 3) + np.sqrt(1.5)*c1*Y2, -X2*(eps - 3) + np.sqrt(1.5)*c2*Y2, -S6*X2, -S6*X1]
def hit_wall(n, yv, kap): return yv[2]
hit_wall.terminal = True; hit_wall.direction = -1
def far(n, yv, kap): return yv[2] - 40.0
far.terminal = True; far.direction = 1
def xi_of(u): return 1 - np.tanh(2*np.clip(u, 0, None)/S6)**1.5

for kap in [0.0, 0.25, 0.5]:
    p_(f"   --- κ_y = {kap}  (s_eff = s − κ_y y)")
    u0 = 28.0
    y0 = [1/np.sqrt(3), 1.0, u0, 0.0]
    sol = solve_ivp(rhs, [0, 400], y0, args=(kap,), events=[hit_wall], rtol=1e-11, atol=1e-13, dense_output=True, method="DOP853")
    n1 = sol.t_events[0][0]; X1a, X2a, ua, Pa = sol.y_events[0][0]
    ang_wall = np.degrees(np.arctan2(X2a, X1a)); theta_arr = 60 - ang_wall
    Y2a = X1a**2 + X2a**2 - 1
    p_(f"      duvara varış: n = {n1:.3f}; X_P = {X1a:.5f}, X_u = {X2a:.5f}; ε = {3*(X1a**2+X2a**2):.4f}; |V|/(3H²) = {Y2a:.4f}")
    p_(f"      duvarla açı = {ang_wall:.3f}° → θ_varış = {theta_arr:.3f}°  (LMT: 30°; düz dilaton: 0°)")
    # ξ'nin belirli değerlerine gelindiğinde durum
    for xi_t in [0.01, 0.1, 0.262, 0.5, 0.9]:
        ns_ = np.linspace(0, n1, 400001); us = sol.sol(ns_)[2]
        i = np.argmin(np.abs(xi_of(us) - xi_t)); X1i, X2i = sol.sol(ns_[i])[:2]
        epsi = 3*(X1i**2 + X2i**2)
        # k = a|H| → d ln k/dn = ε − 1
        p_(f"      ξ = {xi_t:5.3f}: duvara kalan n = {n1-ns_[i]:7.3f} e-kat (a), ε = {epsi:.4f}, yön θ = {60-np.degrees(np.arctan2(X2i, X1i)):6.3f}°")
    # yansıma(lar)
    state = [X1a, -X2a, 1e-12, Pa]; nn = n1; nb = 1
    while True:
        sol2 = solve_ivp(rhs, [nn, nn + 400], state, args=(kap,), events=[hit_wall, far], rtol=1e-11, atol=1e-13, method="DOP853")
        if len(sol2.t_events[0]) and nb < 12:
            nn = sol2.t_events[0][0]; X1b, X2b, ub, Pb = sol2.y_events[0][0]
            p_(f"      {nb+1}. duvar teması: n = {nn:.3f}, duvarla açı = {np.degrees(np.arctan2(X2b, X1b)):.3f}°, |V|/(3H²) = {X1b**2+X2b**2-1:.2e}")
            state = [X1b, -X2b, 1e-12, Pb]; nb += 1
        else:
            X1f, X2f, uf, Pf = sol2.y[:, -1]
            vfin = np.array([-X1f, -X2f]); vfin /= np.linalg.norm(vfin)      # (dP, du) yönü ileri zamanda
            comp_s = vfin@e_s; comp_T = vfin@e_T
            kapV = np.sqrt(2/3)*np.sqrt(2)*comp_s
            p_(f"      son kinasyon yönü (P,u) = ({vfin[0]:+.4f}, {vfin[1]:+.4f}); ê_s bileşeni {comp_s:+.4f}, ê_T bileşeni {comp_T:+.4f}; |V|/(3H²) = {X1f**2+X2f**2-1:.1e}")
            p_(f"      toplam duvar teması: {nb}; çarpışmada V_CY ∝ |t|^(−κ), κ = {kapV:+.4f}  (LMT düzgün çarpışma: κ = 0)")
            break

# ------------------------------------------------------------------ (5) tam Kähler'de aksiyon eğimi, LMT doğrusu boyunca
p_("\n(5) Aksiyon kinetik matrisi A ∝ Hess K; doğrultu boyunca eğimler −b_i = özdeğer(A^{-1} dA/dλ)")
Hn = sp.lambdify((s_, y_), Hs, "mpmath")
import mpmath as mp
mp.mp.dps = 40
def Amat(P, u):
    ps = P/mp.sqrt(6); xx = u/mp.sqrt(6)
    s = mp.e**(mp.sqrt(3)*ps)*mp.cosh(2*xx)**1.5; vm = mp.e**(mp.sqrt(3)*ps)*mp.sinh(2*xx)**1.5
    return mp.matrix(Hn(s, s - vm))
def slopes(P, u, v):
    h = mp.mpf("1e-8")
    Ap = Amat(P + h*v[0], u + h*v[1]); Am = Amat(P - h*v[0], u - h*v[1]); A0 = Amat(P, u)
    M = A0**-1*(Ap - Am)/(2*h)
    ev = mp.eig(M, left=False, right=False)
    return sorted([float(mp.re(e)) for e in ev])
p_("   LMT doğrusu (θ = 30°, ileri zaman yönü v_in); λ ileri zamanda artar → Ω² ∝ e^{+bλ}")
for xi_t in [1e-4, 0.01, 0.05, 0.1, 0.2, 0.3, 0.5, 0.8]:
    uu = float(mp.findroot(lambda q: 1 - mp.tanh(2*q/mp.sqrt(6))**1.5 - xi_t, 1.0))
    ev = slopes(mp.mpf(0), mp.mpf(uu), [mp.mpf(v_in[0]), mp.mpf(v_in[1])])
    b = max(ev)
    p_(f"      ξ = {xi_t:7.4f}: özdeğerler {ev[0]:+.5f}, {ev[1]:+.5f} → b_eff = {b:.5f}; b_eff/√6 − 1 = {b/S6-1:+.5f}; kinasyon yerel n_s − 1 ≈ {3-(S6/2)*b:+.5f}")
p_("   dilaton doğrusu (θ = 0) — Makale 47'deki b(ξ) ile karşılaştırma (2,8285; 2,8310; 2,8402; 2,8587; 2,9457)")
for xi_t in [0.01, 0.1, 0.2, 0.3, 0.5]:
    uu = float(mp.findroot(lambda q: 1 - mp.tanh(2*q/mp.sqrt(6))**1.5 - xi_t, 1.0))
    ev = slopes(mp.mpf(0), mp.mpf(uu), [mp.mpf(-e_s[0]), mp.mpf(-e_s[1])])
    p_(f"      ξ = {xi_t:5.2f}: b = {max(ev):.4f}")

open("./bran48_yorunge_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
