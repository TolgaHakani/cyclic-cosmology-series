# -*- coding: utf-8 -*-
"""
bkt51.py — Alt mertebe brane katkıları: kütle alanlarının brane kinetik terimleri (BKT, güç r ~ ℓ₁₁) altında brane'ler arası Casimir
enerjisi ve bunun H48 çarpışmasına etkisi.
Model: 5B aralık [0, L]; bozon (Neumann) + bükülmüş fermiyon (SUSY kırılması); her iki uçta BKT r.
  KK koşulu: F(m) = (r²m² − 1) sin mL − 2 r m cos mL = 0  (fermiyon: bükülmüş ⇒ e^{−2pL} işareti ters)
  E(L, r) = (1/16π²) ∫ p³ [ln(1 − X e^{−2pL}) − ln(1 + X e^{−2pL})] dp,  X = ((1 − rp)/(1 + rp))²
  r = 0: E = −a/L⁴ (Fabinger–Hořava ile aynı yasa, çekici).  g(x) = E(L, r)/E(L, 0), x = r/L.
4B: M_P² ∝ s L, L = t s^{−1/3} ⇒ V_FH = −C t⁻⁶ g(r s^{1/3}/t).  Çarpışma düzeni durma51.py ile aynı.
"""
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.interpolate import CubicSpline
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
def E(L, r):
    def f(p):
        X = ((1 - r*p)/(1 + r*p))**2; q = X*np.exp(-2*p*L)
        return p**3*(np.log1p(-q) - np.log1p(q))
    edges = [0, 0.5/L, 2/L, 8/L, 40/L]
    return sum(quad(f, a, b, limit=200)[0] for a, b in zip(edges[:-1], edges[1:]))/(16*np.pi**2)
a0 = -E(1.0, 0.0)
lx = np.linspace(np.log(1e-5), np.log(5.0), 400)
lg = np.array([np.log(E(1.0, np.exp(v))/(-a0)) for v in lx])
gs = CubicSpline(lx, lg); dgs = gs.derivative()
p_("(1) g(x) = E/E(r=0), x = r/L  (1'den küçük: itici düzeltme çekimi zayıflatır)")
for x in [1e-4, 1e-3, 1e-2, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0, 2.0, 5.0]:
    p_(f"     x = {x:7.4f}: g = {np.exp(gs(np.log(x))):.4f},  d ln g/d ln x = {dgs(np.log(x)):+.4f},  "
       f"etkin 5B üs  −d ln|E|/d ln L = {4 + dgs(np.log(x)):.3f}")
p_(f"   küçük x: g ≈ 1 − {-(np.exp(gs(np.log(1e-4))) - 1)/1e-4:.3f} x  (birinci mertebe katsayı b/a)")

S6 = np.sqrt(6.0); s2 = np.sqrt(2.0)
e_s = np.array([0.5, np.sqrt(3)/2]); e_T = np.array([np.sqrt(3)/2, -0.5])
def logcosh(w): aw = abs(w); return aw + np.log1p(np.exp(-2*aw)) - np.log(2.0)
def run(lnC, lnr, xstop=0.5, u0=28.0, P0=0.0, nmax=4000.0):
    def parts(P, u):
        w = 2*u/S6; lc = logcosh(w); th = np.tanh(w)
        lns = P/s2 + 1.5*lc; lnt = P/s2 - 0.5*lc
        lx_ = lnr + lns/3 - lnt
        lxc = np.clip(lx_, lx[0], lx[-1])
        l1 = -2*lns; l2 = lnC - 6*lnt + gs(lxc)
        dlg = dgs(lxc) if lx[0] < lx_ < lx[-1] else 0.0
        dlns = np.array([1/s2, 1.5*th*2/S6]); dlnt = np.array([1/s2, -0.5*th*2/S6])
        # −∇ ln|V2| = 6 ∇lnt − dlg (∇lns/3 − ∇lnt)
        c2 = 6*dlnt - dlg*(dlns/3 - dlnt)
        L_ = max(l1, l2); w1 = np.exp(l1 - L_); w2 = np.exp(l2 - L_)
        return (w1*2*dlns + w2*c2)/(w1 + w2), lx_
    def rhs(nn, y):
        X1, X2, u, P, lk = y
        eps = 3*(X1*X1 + X2*X2); Y2 = X1*X1 + X2*X2 - 1.0; c, _ = parts(P, u)
        return [-X1*(eps - 3) + np.sqrt(1.5)*c[0]*Y2, -X2*(eps - 3) + np.sqrt(1.5)*c[1]*Y2, -S6*X2, -S6*X1, eps - 1]
    def wall(nn, y): return y[2]
    wall.terminal = True; wall.direction = -1
    def stop(nn, y): return parts(y[3], y[2])[1] - np.log(xstop)
    stop.terminal = True; stop.direction = 1
    X0 = 2*s2/S6; st = [X0*e_s[0], X0*e_s[1], u0, P0, 0.0]; nb = 0; t0 = 0.0; thf = None
    while True:
        sol = solve_ivp(rhs, [t0, nmax], st, events=[wall, stop], rtol=1e-10, atol=1e-12, method="LSODA")
        if len(sol.t_events[0]) and nb < 30:
            X1, X2, u, P, lk = sol.y_events[0][0]
            if thf is None: thf = 60 - np.degrees(np.arctan2(X2, X1))
            st = [X1, -X2, 1e-12, P, lk]; nb += 1; t0 = sol.t_events[0][0]
        else:
            X1f, X2f = sol.y[0, -1], sol.y[1, -1]; reason = "L = r/x_stop" if len(sol.t_events[1]) else "son"
            break
    v = -np.array([X1f, X2f]); v /= np.linalg.norm(v)
    return thf, nb, v @ e_s, v @ e_T, np.sqrt(2/3)*s2*(v @ e_s), 3*(X1f**2 + X2f**2), reason

p_("\n(2) Çarpışma: V = −s⁻² − C t⁻⁶ g(r s^{1/3}/t).  Yörünge L = 2r'ye (x = 0,5) kadar izlenir; orada son yön ve κ okunur.")
p_("    ln r: BKT ölçeği (büyük ln r ⇒ düzeltme daha erken devreye girer).  ln C = 0.")
p_("    ln r     ilk varış θ    temas    son ê_s    son ê_T      κ        ε      durma")
for lnr in [-70.0, -60.0, -50.0, -45.0, -40.0, -35.0, -30.0, -26.0]:
    th, nb, vs, vT, kap, eps, why = run(0.0, lnr)
    ths = f"{th:8.3f}°" if th is not None else "   yok   "
    p_(f"   {lnr:6.1f}    {ths}     {nb:3d}     {vs:+.4f}   {vT:+.4f}   {kap:+.4f}   {eps:6.2f}    {why}")
p_("    (başlangıçta ln x = ln r + 22,2; geçerli tarama x_başlangıç ≪ 1 ⇔ ln r ≲ −25)")
p_("\n(3) Durma noktasına duyarlılık (ln r = −50): x_stop = 0,01 / 0,05 / 0,1 / 0,3 / 0,5 / 1")
for xs in [0.01, 0.05, 0.1, 0.3, 0.5, 1.0]:
    th, nb, vs, vT, kap, eps, why = run(0.0, -50.0, xstop=xs)
    p_(f"   x_stop = {xs:4.2f}: son ê_s {vs:+.4f}, ê_T {vT:+.4f}, κ = {kap:+.4f}, ε = {eps:.2f}")
open("bkt51_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")

# --- (4) g(x)'in büyük x'e uzatılması ve çarpışma yönü (UV'ye doğru)
lx = np.linspace(np.log(1e-5), np.log(2000.0), 600)
lg = np.array([np.log(E(1.0, np.exp(v))/(-a0)) for v in lx])
gs = CubicSpline(lx, lg); dgs = gs.derivative(); pe = 4 + dgs(lx)
with open("bkt51_cikti.txt", "a", encoding="utf-8") as fh:
    fh.write(f"\n(4) g aralığı: min {np.exp(lg).min():.4f} (x = {np.exp(lx)[np.argmin(lg)]:.3f}), etkin 5B üs min {pe.min():.3f}, maks {pe.max():.3f}; E her yerde < 0: {bool(np.all(np.exp(lg) > 0))}\n")
    for x in [10, 100, 1000]: fh.write(f"   x = {x}: g = {np.exp(gs(np.log(x))):.4f}, d ln g/d ln x = {dgs(np.log(x)):+.4f}\n")
    fh.write("   ln r = −50, yörünge daha küçük L'ye (büyük x) kadar:\n")
    for xs in [0.01, 0.1, 0.5, 1, 2, 5, 20, 100, 1000]:
        th, nb, vs, vT, kap, eps, why = run(0.0, -50.0, xstop=xs)
        fh.write(f"   x_stop = {xs:7.2f}: ê_s {vs:+.4f}, ê_T {vT:+.4f}, κ = {kap:+.4f}, ε = {eps:.2f}\n")
    fh.write("   Not: bu tablo FH baskın başlangıçla (ln C = 0) hesaplandı; FH evresine giriş zamanlaması zamanlama51'dedir.\n")
