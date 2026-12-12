# -*- coding: utf-8 -*-
"""
yumusak48.py — Hipotez 2: "yumuşak duvar".  Duvarda açılan, kaydırma simetrisini kıran terim (donusum48'deki model)
        V_np = −B e^{−2√2P} e^{−x_-} cos α          (x_- = Re f_-;  α: aksiyon evresi)
yörüngeyi yansırken saptırır mı; saparsa LMT'nin düzgün çarpışma yönüne (duvardan sonra saf −ê_T, κ = 0) getirebilir mi?
Arka plan: sabit eğimli potansiyel V_bg = −s^{-n}, n = 1,9766, ölçekleme çekicisinden (θ = 0) duvara.
β: V_np genliğinin duvar anındaki toplam enerjiye oranı (pertürbe edilmemiş yörüngede);  A_w = e^{P_w/√2}.
Çıktı: κ(β, α_0);  κ = 0 veren β*;  o noktada dönüşüm verimi dN/dα ve f_NL.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
src = open("./donusum48.py", encoding="utf-8").read()
exec(src[:src.index("def run(")])
out = []
NP = 1.9766; EPS = NP*NP; CC = np.sqrt(2)*NP

def Vbg(P, u):
    w = 2*u/S6
    V = -np.exp(-NP*(P/S2 + 1.5*np.log(np.cosh(w))))
    return V, -(NP/S2)*V, -NP*1.5*np.tanh(w)*(2/S6)*V

def traj(P0, B, al0, u0=10.0, N_after=4.0, rho_stop=None, want="end"):
    V0 = Vbg(P0, u0)[0]; H0 = -np.sqrt(-V0/(EPS - 3))
    y = [P0, CC*H0*e_s[0], u0, CC*H0*e_s[1], al0, 0.0, 0.0]
    def dens(y):
        P, Pd, u, ud, al, pi, N = y
        return 0.5*Pd*Pd + 0.5*ud*ud + 0.5*Yfun(P, u)[0]*pi*pi + Vbg(P, u)[0] + (Vnp(P, u, al, B, 1.0)[0] if B else 0.0)
    def rhs(n, y):
        P, Pd, u, ud, al, pi, N = y
        Y, YP, Yu = Yfun(P, u)
        Vb, VbP, Vbu = Vbg(P, u)
        if B: Vn, VnP, Vnu, Val = Vnp(P, u, al, B, 1.0)
        else: Vn = VnP = Vnu = Val = 0.0
        rho = 0.5*Pd*Pd + 0.5*ud*ud + 0.5*Y*pi*pi + Vb + Vn
        H = -np.sqrt(max(rho, 1e-300)/3)
        f = [Pd, -3*H*Pd - 0.5*YP*pi*pi - VbP - VnP, ud, -3*H*ud - 0.5*Yu*pi*pi - Vbu - Vnu, Y*pi, -3*H*pi - Val, H]
        return [v/(-H) for v in f]
    def wall(n, y): return y[2]
    wall.terminal = True; wall.direction = -1
    def done(n, y): return np.log(max(dens(y), 1e-300)) - rho_stop
    done.terminal = True; done.direction = 1
    n0 = 0.0; nb = 0; first = None
    while True:
        ev = [wall] if rho_stop is None else [wall, done]
        sol = solve_ivp(rhs, [n0, n0 + 60], y, events=ev, rtol=1e-10, atol=1e-12, method="DOP853")
        if rho_stop is not None and len(sol.t_events[1]):
            yf = sol.y_events[1][0]; return yf, nb
        if len(sol.t_events[0]) and nb < 15:
            y = list(sol.y_events[0][0])
            if first is None:
                first = (y[:], dens(y))
                if want == "wall": return first
            y[2] = 1e-12; y[3] = -y[3]; n0 = sol.t_events[0][0]; nb += 1
        else:
            return None, nb

def setup(Aw):
    yw, rw = traj(0.0, 0.0, 0.0, want="wall")              # P0 = 0 başvuru yörüngesi
    P0 = S2*np.log(Aw) - yw[0]                             # ölçekleme: P0 kaydırılırsa P_w aynı kadar kayar
    yw, rw = traj(P0, 0.0, 0.0, want="wall")
    th_arr = 60 - np.degrees(np.arctan2(-yw[3], -yw[1]))
    return P0, yw[0], rw, th_arr
def final(P0, Pw, rw, beta, al0, N_after=4.0):
    B = beta*rw*np.exp(2*S2*Pw)
    yf, nb = traj(P0, B, al0, rho_stop=np.log(rw) + 6*N_after)
    if yf is None: return np.nan, np.nan, np.nan, nb, np.nan
    P, Pd, u, ud, al, pi, N = yf
    v = np.array([Pd, ud]); kin = 0.5*(Pd*Pd + ud*ud); v = v/np.linalg.norm(v)
    Oth = 0.5*Yfun(P, u)[0]*pi*pi/(kin + 0.5*Yfun(P, u)[0]*pi*pi)
    return (2/np.sqrt(3))*(v@e_s), N, Oth, nb, v@e_T

p_("(0) Başvuru: V_np = 0")
cfg = {}
for Aw in [10.0, 30.0]:
    P0, Pw, rw, th = setup(Aw); cfg[Aw] = (P0, Pw, rw)
    k0, N0, O0, nb, vt = final(P0, Pw, rw, 0.0, 0.0)
    p_(f"   A_w = {Aw:.0f}: duvara varış θ = {th:.3f}°;  çarpışma üssü κ = {k0:+.4f} (duvar teması {nb});  son yönün ê_T bileşeni {vt:+.4f}")

p_("\n(1) κ(β, α_0): duvardaki terim yörüngeyi düzgün çarpışma yönüne (κ = 0) döndürür mü?")
alphas = [0.0, np.pi/3, np.pi/2, 2*np.pi/3, np.pi]
for Aw in [10.0, 30.0]:
    P0, Pw, rw = cfg[Aw]
    p_(f"   A_w = {Aw:.0f}      β:   " + "".join(f"{b:>9.2f}" for b in [0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.8]))
    for a0 in alphas:
        line = f"      α_0 = {a0/np.pi:4.2f}π  κ:  "
        for bt in [0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.8]:
            k_, N_, O_, nb, vt = final(P0, Pw, rw, bt, a0)
            line += f"{k_:+9.3f}" if np.isfinite(k_) else "      —  "
        p_(line)

p_("\n(2) κ = 0 veren β* ve o noktadaki dönüşüm (N(α) türevleri sonlu farkla; f_NL = (5/6) N''/N'²)")
p_("     A_w    α_0       β*        κ(β*)      duvar teması   dN/dα      f_NL       aksiyon kinetik payı (son)")
found = []
for Aw in [10.0, 30.0]:
    P0, Pw, rw = cfg[Aw]
    for a0 in np.linspace(0.05*np.pi, 0.95*np.pi, 10):
        bs = np.linspace(0.01, 1.2, 60); ks = np.array([final(P0, Pw, rw, bt, a0)[0] for bt in bs])
        idx = [i for i in range(len(bs) - 1) if np.isfinite(ks[i]) and np.isfinite(ks[i+1]) and ks[i]*ks[i+1] < 0 and abs(ks[i] - ks[i+1]) < 0.3]
        if not idx: continue
        i = idx[0]
        try:
            bst = brentq(lambda bt: final(P0, Pw, rw, bt, a0)[0], bs[i], bs[i+1], xtol=1e-6)
        except Exception:
            continue
        k_, N_, O_, nb, vt = final(P0, Pw, rw, bst, a0)
        h = 0.02
        Np = final(P0, Pw, rw, bst, a0 + h)[1]; Nm = final(P0, Pw, rw, bst, a0 - h)[1]
        N1 = (Np - Nm)/(2*h); N2 = (Np - 2*N_ + Nm)/h**2
        fnl = (5/6)*N2/N1**2
        found.append((Aw, a0, bst, fnl, N1))
        p_(f"    {Aw:4.0f}   {a0/np.pi:4.2f}π   {bst:7.4f}   {k_:+.1e}       {nb}          {N1:+.4f}   {fnl:+8.2f}       {O_:.2e}")
if not found:
    p_("    κ = 0 kesişimi bulunamadı (taranan aralıkta).")
else:
    ok = [f for f in found if -11.1 < f[3] < 9.3]
    p_(f"    bulunan {len(found)} çözümden Planck 2σ aralığında (−11,1 < f_NL < 9,3) olanlar: {len(ok)}")
    for f in ok: p_(f"       A_w = {f[0]:.0f}, α_0 = {f[1]/np.pi:.2f}π, β* = {f[2]:.3f}: f_NL = {f[3]:+.2f}, dN/dα = {f[4]:+.4f} → genlik için a²A = {2.1e-9*4*np.pi**2/(18*f[4]**2):.1e}")
open("./yumusak48_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
