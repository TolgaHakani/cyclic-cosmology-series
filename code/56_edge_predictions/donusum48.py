# -*- coding: utf-8 -*-
"""
donusum48.py — Makale 48 hazırlığı: duvarda aksiyon → eğrilik dönüşümü (model potansiyelle, δN yöntemi).

Alanlar: (P, u) LMT yarı düzlemi (duvar u = 0) ve bizim branımızın ayar kinetik fonksiyonunun sanal kısmı ϑ = 2 Im f_-.
Tam Kähler metriğinden (K = −3 ln[x_+^{4/3} − x_-^{4/3}], x_± = Re f_±; aksiyon metriği = Hess K) p_+ = 0 iken:
     L ⊃ −M(∂ϑ)²,  M = T²/(x_-²(3 + T²)),  T = tanh w,  x_- = e^{P/√2} sinh^{3/2} w,  w = 2u/√6.
Kanonik biçim −½Z(∂ϑ)², Z = 2M;  Y ≡ 1/Z = e^{√2P} sinh w (3cosh²w + sinh²w)/2   (duvarda Y → 0).
Kaydırma simetrisini kıran model terim (bizim brandaki gaugino yoğuşması türü):  V_np = −B e^{−2√2P} e^{−a x_-} cos(aϑ).
Arka plan: potansiyelsiz kinasyon, duvara θ açısıyla gelir (LMT yansıması). ζ = δN: aynı başlangıç yoğunluğundan aynı son
yoğunluğa e-kat sayısı, başlangıç evresi α_0 = aϑ_0'ın fonksiyonu.  f_NL = (5/6) N''/N'².
Boyutsuz parametreler: β = V_np genliği/(3H²) duvar anında (pertürbe edilmemiş yörüngede); A_w = a e^{P_w/√2}.
"""
import numpy as np
from scipy.integrate import solve_ivp
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
S6 = np.sqrt(6.0); S2 = np.sqrt(2.0)
e_s = np.array([0.5, np.sqrt(3)/2]); e_T = np.array([np.sqrt(3)/2, -0.5])

def Yfun(P, u):
    w = 2*u/S6; sh, ch = np.sinh(w), np.cosh(w)
    g = sh*(3*ch*ch + sh*sh)/2
    gw = (ch*(3*ch*ch + sh*sh) + sh*(8*sh*ch))/2
    e = np.exp(S2*P)
    return e*g, S2*e*g, e*gw*(2/S6)
def Vnp(P, u, al, B, a):
    w = 2*u/S6; sh = np.sinh(max(w, 0.0)); ch = np.cosh(w)
    xm = np.exp(P/S2)*sh**1.5
    E = B*np.exp(-2*S2*P)*np.exp(-a*xm)
    V = -E*np.cos(al)
    VP = -V*2*S2 - V*a*xm/S2                                  # ∂_P[e^{−2√2P} e^{−a x}] = (−2√2 − a x/√2)(...)
    Vu = -V*a*np.exp(P/S2)*1.5*np.sqrt(sh)*ch*(2/S6)*(-1)     # ∂_u e^{−a x} = −a x_u e^{−a x}
    Val = E*np.sin(al)
    return V, -(2*S2 + a*xm/S2)*V, -a*np.exp(P/S2)*1.5*np.sqrt(sh)*ch*(2/S6)*V, Val

def run(theta_deg, beta, Aw, al0, N_after=3.0, u0=5.0):
    """log-zaman σ = −ln(−t); durum: P, Pd, u, ud, α, π_α, N.  a = 1 alınır (A_w, P'nin kaydırılmasıyla ayarlanır)."""
    th = np.radians(theta_deg); d = -(np.cos(th)*e_s + np.sin(th)*e_T)
    t0 = -1.0; H0 = 1/(3*t0)
    # pertürbe edilmemiş yörünge: duvara varış zamanı ve P_w çözümsel (kinasyon: Φ = Φ0 + d √(2/3) ln(t0/t))
    lam_w = u0/(-d[1]); tw = t0*np.exp(-lam_w/np.sqrt(2/3)); Hw = 1/(3*tw)
    Pw = np.log(Aw)*S2                                       # a = 1: A_w = e^{P_w/√2}
    lnrho_f = 6*(lam_w/S6 + N_after)                         # duvardan N_after e-kat sonrası (pertürbe edilmemiş)
    P0 = Pw - d[0]*lam_w
    B = beta*3*Hw*Hw*np.exp(2*S2*Pw)
    sp = np.sqrt(6)*abs(H0)
    y = [P0, d[0]*sp, u0, d[1]*sp, al0, 0.0, 0.0]
    def rhs(n, y):                                           # bağımsız değişken n = −ln a (büzülmede artar)
        P, Pd, u, ud, al, pi, N = y
        Y, YP, Yu = Yfun(P, u)
        V, VP, Vu, Val = Vnp(P, u, al, B, 1.0)
        rho = 0.5*Pd*Pd + 0.5*ud*ud + 0.5*Y*pi*pi + V
        H = -np.sqrt(max(rho, 1e-300)/3)
        f = [Pd, -3*H*Pd - 0.5*YP*pi*pi - VP, ud, -3*H*ud - 0.5*Yu*pi*pi - Vu, Y*pi, -3*H*pi - Val, H]
        return [v/(-H) for v in f]
    def wall(n, y): return y[2]
    wall.terminal = True; wall.direction = -1
    def done(n, y):
        P, Pd, u, ud, al, pi, N = y
        Y = Yfun(P, u)[0]; V = Vnp(P, u, al, B, 1.0)[0]
        return np.log(max(0.5*Pd*Pd + 0.5*ud*ud + 0.5*Y*pi*pi + V, 1e-300)) - (np.log(3*H0*H0) + lnrho_f)
    done.terminal = True; done.direction = 1
    n0 = 0.0; nb = 0
    while True:
        sol = solve_ivp(rhs, [n0, n0 + 40], y, events=[wall, done], rtol=1e-10, atol=1e-12, method="DOP853")
        if len(sol.t_events[1]): return sol.y_events[1][0][6], nb
        if len(sol.t_events[0]) and nb < 12:
            y = list(sol.y_events[0][0]); y[2] = 1e-12; y[3] = -y[3]; n0 = sol.t_events[0][0]; nb += 1
        else:
            return np.nan, nb

p_("(1) Simetri: V_np = 0 iken N, ϑ_0'dan bağımsız (kaydırma simetrisi) → duvar yansıması aksiyonu HİÇBİR mertebede çevirmez")
Ns = [run(30.0, 0.0, 10.0, a0)[0] for a0 in [0.0, 1.0, 2.5]]
p_(f"    β = 0: N(α_0 = 0; 1; 2,5) = {Ns[0]:.10f}; {Ns[1]:.10f}; {Ns[2]:.10f}   (beklenen −(10/√6 + 3) = {-(10/S6 + 3):.10f})")

p_("\n(2) Model: N(α_0) = N_0 + n_1 cos α_0 + n_2 cos 2α_0 + …   (θ_varış = 30°)")
p_("    (duvardan 3 e-kat sonraki eş yoğunluk yüzeyine; son gauge bağlaşımı Re f_- → A_w/2√2)")
p_("     A_w      β        n_1         n_2        n_2/n_1²    N_0 kayması     f_NL(α_0 = π/2)   f_NL(π/3)   f_NL(2π/3)   kalıntı e^(−A_w/2√2)")
al = np.linspace(0, 2*np.pi, 25)[:-1]
res = {}
for Aw in [3.0, 10.0, 30.0]:
    for beta in [0.003, 0.01, 0.03, 0.1, 0.3]:
        rr_ = [run(30.0, beta, Aw, a0) for a0 in al]
        Nv = np.array([r[0] for r in rr_]); nbm = max(r[1] for r in rr_)
        if np.any(np.isnan(Nv)): p_(f"    {Aw:5.1f}   {beta:6.3f}   (çözüm tamamlanmadı; en çok duvar teması {nbm})"); continue
        ck = np.fft.rfft(Nv)/len(al)
        n1 = 2*ck[1].real; n2 = 2*ck[2].real; s1 = -2*ck[1].imag
        def fnl(a0):
            N1 = -n1*np.sin(a0) - 2*n2*np.sin(2*a0); N2 = -n1*np.cos(a0) - 4*n2*np.cos(2*a0)
            return (5/6)*N2/N1**2
        res[(Aw, beta)] = (n1, n2)
        p_(f"    {Aw:5.1f}   {beta:6.3f}   {n1:+.5f}   {n2:+.6f}   {n2/n1**2:+8.3f}        {ck[0].real + (10/S6 + 3):+.5f}        {fnl(np.pi/2):+8.2f}     {fnl(np.pi/3):+8.2f}    {fnl(2*np.pi/3):+8.2f}      {np.exp(-Aw/(2*S2)):.1e}   (duvar teması ≤ {nbm})")
p_("    Planck 2018: f_NL(yerel) = −0,9 ± 5,1.")
p_("\n(3) Genlik koşulu: P_ζ = (dN/dα_0)² P_α,  P_α = 18 a² A/(4π²) (ölçekleme, ε = 4; V = −A s^{-2}); P_ζ = 2,1e-9")
for (Aw, beta), (n1, n2) in res.items():
    if Aw == 10.0:
        p_(f"    A_w = {Aw}, β = {beta}: α_0 = π/2'de |dN/dα| = {abs(n1):.4f} → a²A = {2.1e-9*4*np.pi**2/(18*n1*n1):.2e}")
p_("\n(4) Varış açısına duyarlılık (A_w = 10, β = 0,1)")
for th in [28.931, 30.0, 20.0, 4.1]:
    Nv = np.array([run(th, 0.1, 10.0, a0)[0] for a0 in al]); ck = np.fft.rfft(Nv)/len(al)
    p_(f"    θ = {th:6.3f}°: n_1 = {2*ck[1].real:+.5f}, n_2 = {2*ck[2].real:+.6f}")
open("/home/claude/m48/kod/donusum48_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
