# -*- coding: utf-8 -*-
"""ozdes58.py — Ağırlık korunumunun birinci mertebe denetimi, duvar ve dönüşüm boyunca.
Karmaşık eyerin küçük sanal kısmı, gerçek yörünge çevresindeki doğrusal pertürbasyon denklemlerini sağlar; birinci mertebede
Re S_E'nin değişmemesi, gerçek yörüngeler için  δS_L = [Σ π_i δq_i]  varyasyon özdeşliğine denktir (kısıt H = 0, parametre ln a).
Burada özdeşlik iki alanlı + iki aksiyonlu sistemde (karma53) sayısal denetlenir: başlangıç verisi (evre α0 ya da P0) ±δ kaydırılır,
S_L = ∫ a³(−3H² + K − V) dt = −2 ∫ a³ V dt, sınır terimi π_P = a³ Ṗ, π_u = a³ u̇, π_± = a³ p_± ile duvardan ve dönüşümden sonra karşılaştırılır."""
import numpy as np, os, runpy
from scipy.integrate import solve_ivp
here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "."
K = runpy.run_path(os.path.join(here, "karma53.py"), run_name="lib"); fK, fV, fG, S2, S6 = K["fK"], K["fV"], K["fG"], K["S2"], K["S6"]; out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
def run(Vbg, n, m, P0, par, ph0, nn1, u0=10.0):
    th = np.tanh(2*u0/S6); c = n*np.array([1/S2, 1.5*th*2/S6]) + m*np.array([1/S2, -0.5*th*2/S6]); eps = 0.5*(c @ c)
    H0 = -np.sqrt(-Vbg(P0, u0)[0]/(eps - 3)); y = [P0, H0*c[0], u0, H0*c[1], ph0, 0.0, 0.0, 0.0, 0.0, 0.0]; rr = par[2]
    def rhs(nn, y):
        P, Pd, u, ud, ym, yp, pm, pp, N, S = y; u = max(u, 1e-14); k = fK(P, u); Vb = Vbg(P, u); Vn = fV(P, u, ym - rr*yp, *par)
        Tax = 0.25*(k[0]*pp*pp + 2*k[1]*pp*pm + k[2]*pm*pm); rho = 0.5*Pd*Pd + 0.5*ud*ud + Tax + Vb[0] + Vn[0]; H = -np.sqrt(max(rho, 1e-300)/3)
        TP = 0.25*(k[3]*pp*pp + 2*k[4]*pp*pm + k[5]*pm*pm); Tu = 0.25*(k[6]*pp*pp + 2*k[7]*pp*pm + k[8]*pm*pm)
        f = [Pd, -3*H*Pd - TP - Vb[1] - Vn[1], ud, -3*H*ud - Tu - Vb[2] - Vn[2], 0.5*(k[1]*pp + k[2]*pm), 0.5*(k[0]*pp + k[1]*pm), -3*H*pm - Vn[3], -3*H*pp + rr*Vn[3], H, -2*np.exp(3*N)*(Vb[0] + Vn[0])]
        return [v/(-H) for v in f]
    def wall(nn, y): return y[2]
    wall.terminal = True; wall.direction = -1; n0 = 0.0; nb = 0; nw = None
    while True:
        sol = solve_ivp(rhs, [n0, nn1], y, events=[wall], rtol=1e-12, atol=1e-14, method="DOP853")
        if len(sol.t_events[0]) and nb < 15:
            y = list(sol.y_events[0][0]); y[2] = 1e-12; y[3] = -y[3]; n0 = sol.t_events[0][0]; nb += 1; nw = nw or n0
        else: return np.array(sol.y[:, -1]), nw, nb
def bt(yc, dq):
    a3 = np.exp(3*yc[8]); return a3*(yc[1]*dq[0] + yc[3]*dq[2] + yc[6]*dq[4] + yc[7]*dq[5])
for name, (thd, rho_, Aw, beta, r) in {"tipik": (28.9, 0.2, 2.5, 0.02, 1.0), "m52": (28.9, 1/6, 3.0, 0.03, 1.0)}.items():
    Vbg, n, m, P0, Pw, rw = K["setup"](thd, Aw); B = beta*rw*np.exp(2*S2*Pw)/abs(fG(Pw, 1e-14, rho_)[2]); par = (B, r, rho_, Aw)
    yc, nw, nb = run(Vbg, n, m, P0, par, np.pi/2, 60.0); p_(f"== {name}: duvar nn = {nw:.3f} (ölçek çarpanı e-katı)")
    for after in (-1.0, 0.5, 2.0, 4.0):
        nn1 = nw + after
        for a0 in (0.6, np.pi/2, 2.6, 4.2):
            d = 1e-5; yA, _, _ = run(Vbg, n, m, P0, par, a0 - d, nn1); yB, _, nbB = run(Vbg, n, m, P0, par, a0 + d, nn1); yC, _, _ = run(Vbg, n, m, P0, par, a0, nn1)
            dS = (yB[9] - yA[9])/(2*d); b = bt(yC, (yB - yA)/(2*d))
            p_(f"   duvardan {after:+.1f} e-kat, α0 = {a0:.2f} (yansıma {nbB}): dS_L/dα0 = {dS:+.6e};  sınır terimi = {b:+.6e};  fark/|terim| = {abs(dS - b)/max(abs(b), 1e-300):.1e};  S_L = {yC[9]:+.4e}")
        d = 1e-6; yA, _, _ = run(Vbg, n, m, P0 - d, par, np.pi/2, nn1); yB, _, _ = run(Vbg, n, m, P0 + d, par, np.pi/2, nn1); yC, _, _ = run(Vbg, n, m, P0, par, np.pi/2, nn1)
        th = np.tanh(2*10.0/S6); c = n*np.array([1/S2, 1.5*th*2/S6]) + m*np.array([1/S2, -0.5*th*2/S6]); H0 = -np.sqrt(-Vbg(P0, 10.0)[0]/(0.5*(c @ c) - 3))
        dS = (yB[9] - yA[9])/(2*d); b = bt(yC, (yB - yA)/(2*d)) - H0*c[0]*1.0
        p_(f"   duvardan {after:+.1f} e-kat, δP0: dS_L/dP0 = {dS:+.6e};  sınır terimleri = {b:+.6e};  fark/|terim| = {abs(dS - b)/abs(b):.1e}")
open(os.path.join(here, "ozdes58_cikti.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
