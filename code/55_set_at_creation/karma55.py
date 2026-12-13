# -*- coding: utf-8 -*-
"""
karma53.py — Her branda bir gaugino yoğuşması:  W = A1 e^{-c1 f_-} + A2 e^{-c2 f_+},  K = -3 ln(x_+^{4/3} - x_-^{4/3}), f = x + i y.
Kinetik: L = -K_ij (dx_i dx_j + dy_i dy_j), K_ij = (1/4) d²K/dx_i dx_j  ->  (P,u) kanonik; aksiyonlar: H = (1/4) p^T K^{-1} p.
(Denetim: K^{--} = 2Y, yani Makale 48'in ½Yπ² terimi p_+ = 0 ile; kanonik ϑ = y_- = Im f_-.)
V = e^K [ A1² e^{-2c1 x_-} G11 + A2² e^{-2c2 x_+} G22 + 2 A1 A2 e^{-c1 x_- - c2 x_+} G12 cos(c1 y_- - c2 y_+) ],  G_ab = v_a K^{-1} v_b - 3.
Birimler: c1 = 1; ρ = c2/c1 = N1/N2;  A_w = c1 x_+(duvar);  β = çapraz terimin duvardaki genliği/ρ_duvar;  r = A2 e^{-ρ A_w}/A1.
"""
import numpy as np, sympy as sp, time
from scipy.integrate import solve_ivp
XS = 1.0      # Makale 55: başlangıç hızı X = XS·c (XS = 1: ölçekleme çözümü)
S6 = np.sqrt(6.0); S2 = np.sqrt(2.0); e_s = np.array([0.5, np.sqrt(3)/2])
FAM = {28.9: (1.5168, 1.4503), 28.7: (1.5226, 1.4438)}
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
# ---------- sembolik
a_, b_ = sp.symbols('a b', positive=True); xp, xm = sp.symbols('x_p x_m', positive=True); c1, c2 = sp.symbols('c1 c2', positive=True)
K = -3*sp.log(xp**sp.Rational(4, 3) - xm**sp.Rational(4, 3)); X = [xp, xm]; sub = {xp: a_**3, xm: b_**3}
Rr = lambda e: sp.factor(sp.cancel(sp.powdenest(e.subs(sub), force=True)))
Ki = [Rr(sp.diff(K, v)/2) for v in X]
Kij = sp.Matrix(2, 2, lambda i, j: Rr(sp.diff(K, X[i], X[j])/4)); Kinv = Kij.inv().applyfunc(lambda e: sp.factor(sp.cancel(e)))
vm = sp.Matrix([Ki[0], Ki[1] - c1]); vp = sp.Matrix([Ki[0] - c2, Ki[1]])
Gf = lambda u, v: sp.factor(sp.cancel((u.T*Kinv*v)[0] - 3))
G11, G22, G12 = Gf(vm, vm), Gf(vp, vp), Gf(vm, vp)
Ps, us, ph, Bs, rs, rho, Aws = sp.symbols('P u phi B r rho A_w', real=True)
w = 2*us/sp.sqrt(6); lam = sp.exp(Ps/(3*sp.sqrt(2)))
tr = {a_: lam*sp.sqrt(sp.cosh(w)), b_: lam*sp.sqrt(sp.sinh(w))}
xP = (a_**3).subs(tr); xM = (b_**3).subs(tr)
g11, g22, g12 = [g.subs({c1: 1, c2: rho}).subs(tr) for g in (G11, G22, G12)]
kpp, kpm, kmm = [Kinv[i, j].subs(tr) for i, j in ((0, 0), (0, 1), (1, 1))]
# 2A1A2 e^{-ρA_w} = B ;  A1² = B/(2r), (A2 e^{-ρA_w})² = B r/2
Vs = sp.exp(-2*sp.sqrt(2)*Ps)*(Bs/(2*rs)*sp.exp(-2*xM)*g11 + Bs*rs/2*sp.exp(-2*rho*(xP - Aws))*g22 - Bs*sp.exp(-xM - rho*(xP - Aws))*g12*sp.cos(ph))
args = (Ps, us, ph, Bs, rs, rho, Aws)
fV = sp.lambdify(args, [Vs, sp.diff(Vs, Ps), sp.diff(Vs, us), sp.diff(Vs, ph)], "numpy", cse=True)
fK = sp.lambdify((Ps, us), [kpp, kpm, kmm, sp.diff(kpp, Ps), sp.diff(kpm, Ps), sp.diff(kmm, Ps), sp.diff(kpp, us), sp.diff(kpm, us), sp.diff(kmm, us)], "numpy", cse=True)
fG = sp.lambdify((Ps, us, rho), [g11, g22, g12], "numpy")
def make_bg(n, m):
    def Vbg(P, u):
        w = 2*u/S6; lcw = np.log(np.cosh(w)); th = np.tanh(w)
        V = -np.exp(-n*(P/S2 + 1.5*lcw) - m*(P/S2 - 0.5*lcw))
        g = -(n*np.array([1/S2, 1.5*th*2/S6]) + m*np.array([1/S2, -0.5*th*2/S6]))*V
        return V, g[0], g[1]
    return Vbg
def traj(Vbg, n, m, P0, par, ph0, u0=10.0, rho_stop=None, want="end"):
    """par = None (arka plan) ya da (B, r, ρ, A_w).  Durum: P, Pd, u, ud, y_-, y_+, p_-, p_+, N;  faz φ = y_- - ρ y_+."""
    th = np.tanh(2*u0/S6); c = n*np.array([1/S2, 1.5*th*2/S6]) + m*np.array([1/S2, -0.5*th*2/S6]); c = c*XS; eps = 0.5*(c @ c)
    H0 = -np.sqrt(-Vbg(P0, u0)[0]/(eps - 3))
    y = [P0, H0*c[0], u0, H0*c[1], ph0, 0.0, 0.0, 0.0, 0.0]
    rr = par[2] if par else 0.0
    def pieces(y):
        P, Pd, u, ud, ym, yp, pm, pp, N = y; u = max(u, 1e-14)
        k = fK(P, u); Vb = Vbg(P, u)
        Vn = fV(P, u, ym - rr*yp, *par) if par else (0.0, 0.0, 0.0, 0.0)
        Tax = 0.25*(k[0]*pp*pp + 2*k[1]*pp*pm + k[2]*pm*pm)
        return k, Vb, Vn, Tax, 0.5*Pd*Pd + 0.5*ud*ud + Tax + Vb[0] + Vn[0]
    def rhs(nn, y):
        P, Pd, u, ud, ym, yp, pm, pp, N = y
        k, Vb, Vn, Tax, rho_ = pieces(y); H = -np.sqrt(max(rho_, 1e-300)/3)
        TP = 0.25*(k[3]*pp*pp + 2*k[4]*pp*pm + k[5]*pm*pm); Tu = 0.25*(k[6]*pp*pp + 2*k[7]*pp*pm + k[8]*pm*pm)
        f = [Pd, -3*H*Pd - TP - Vb[1] - Vn[1], ud, -3*H*ud - Tu - Vb[2] - Vn[2],
             0.5*(k[1]*pp + k[2]*pm), 0.5*(k[0]*pp + k[1]*pm), -3*H*pm - Vn[3], -3*H*pp + rr*Vn[3], H]
        return [v/(-H) for v in f]
    def wall(nn, y): return y[2]
    wall.terminal = True; wall.direction = -1
    def done(nn, y): return np.log(max(pieces(y)[4], 1e-300)) - rho_stop
    done.terminal = True; done.direction = 1
    n0 = 0.0; nb = 0
    while True:
        ev = [wall] if rho_stop is None else [wall, done]
        sol = solve_ivp(rhs, [n0, n0 + 80], y, events=ev, rtol=1e-10, atol=1e-12, method="DOP853")
        if rho_stop is not None and len(sol.t_events[1]): return sol.y_events[1][0], nb
        if len(sol.t_events[0]) and nb < 15:
            y = list(sol.y_events[0][0])
            if nb == 0 and want == "wall": return y, pieces(y)[4]
            y[2] = 1e-12; y[3] = -y[3]; n0 = sol.t_events[0][0]; nb += 1
        else: return None, nb
def setup(thd, Aw):
    n, m = FAM[thd]; Vbg = make_bg(n, m)
    yw, rw = traj(Vbg, n, m, 0.0, None, 0.0, want="wall"); P0 = S2*np.log(Aw) - yw[0]
    yw, rw = traj(Vbg, n, m, P0, None, 0.0, want="wall")
    return Vbg, n, m, P0, yw[0], rw
al = np.linspace(0, 2*np.pi, 24, endpoint=False); a0g = np.linspace(0, 2*np.pi, 2000, endpoint=False)
def scan(thd, Aw, beta, r, rho_, N_after=4.0):
    Vbg, n, m, P0, Pw, rw = setup(thd, Aw); g12w = fG(Pw, 1e-14, rho_)[2]
    B = beta*rw*np.exp(2*S2*Pw)/abs(g12w); par = (B, r, rho_, Aw)
    yw = traj(Vbg, n, m, P0, par, np.pi/2, want="wall"); rr_ = yw[1]/rw if yw[0] is not None else np.nan
    Nv, kv = [], []
    for a0 in al:
        yf, nb = traj(Vbg, n, m, P0, par, a0, rho_stop=np.log(rw) + 6*N_after)
        if yf is None: Nv.append(np.nan); kv.append(np.nan); continue
        v = np.array([yf[1], yf[3]]); v /= np.linalg.norm(v); kv.append((2/np.sqrt(3))*(v @ e_s)); Nv.append(yf[8])
    Nv = np.array(Nv); kv = np.array(kv); tag = f"  θ={thd} A_w={Aw:3.1f} ρ={rho_:4.2f} r={r:4.2f} β={beta:5.3f} (G12_duvar={g12w:+.2f})"
    if np.any(np.isnan(Nv)): p_(tag + ": çözüm tamamlanmadı"); return None
    ck = np.fft.rfft(Nv)/len(al); n1 = 2*ck[1].real; n2 = 2*ck[2].real
    N1 = -n1*np.sin(a0g) - 2*n2*np.sin(2*a0g); N2 = -n1*np.cos(a0g) - 4*n2*np.cos(2*a0g)
    with np.errstate(divide="ignore"): f = (5/6)*N2/N1**2
    p_(tag + f": n1={n1:+.5f} n2={n2:+.6f} f_NL(π/2)={(5/6)*4*n2/n1**2:+7.2f} pencere={np.mean(np.abs(f + 0.9) < 10.2):.3f} κ∈[{kv.min():+.3f},{kv.max():+.3f}] ort {np.median(kv):+.3f} ρ_d/ρ_0={rr_:.4f}")
    return n1
if __name__ == "__main__":
    t0 = time.time()
    p_("G11 =", G11); p_("G22 =", G22); p_("G12 =", G12); p_("K^{--} =", Kinv[1, 1], "  K^{+-} =", Kinv[0, 1], "  K^{++} =", Kinv[0, 0])
    # gizli terimin geçmişteki ölçeklenmesi: çekici boyunca (arka plan) A2² e^{-2ρ(x_+ - A_w)} G22 e^{-2√2P} / ρ
    Vbg, n, m, P0, Pw, rw = setup(28.9, 3.0)
    for rho_ in [0.2, 0.5]:
        sol_pts = []
        th = np.tanh(2*10.0/S6); c = n*np.array([1/S2, 1.5*th*2/S6]) + m*np.array([1/S2, -0.5*th*2/S6])
        for dn in [0.0, 0.5, 1.0, 2.0, 4.0]:     # duvardan dn e-kat önce: çekicide P = Pw + c_P dn, u ≈ c_u dn
            P = Pw + c[0]*dn; u = max(c[1]*dn, 1e-6); xp_ = np.exp(P/S2)*np.cosh(2*u/S6)**1.5
            ratio = np.exp(-2*S2*(P - Pw))*np.exp(-2*rho_*(xp_ - 3.0))*fG(P, u, rho_)[1]/fG(Pw, 1e-6, rho_)[1]/np.exp(-2*(0.5*(c@c))*dn)
            sol_pts.append(f"{dn:.1f}: {ratio:.2e}")
        p_(f"gizli terim/ρ (duvardaki değere göre), A_w=3, ρ={rho_}: " + "; ".join(sol_pts))
    for rho_ in [0.2, 0.5]:
        for Aw in [1.5, 3.0, 6.0]:
            for beta in [0.01, 0.02, 0.03]:
                scan(28.9, Aw, beta, 1.0, rho_)
        p_(f"[{time.time()-t0:.0f} s]")
    open("karma53_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
