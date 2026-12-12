# -*- coding: utf-8 -*-
"""
donusum51.py — Varsayım "dönüşüm duvarda" ile H48 paketinin yeniden sınanması.
Paket: H48 yaratılışı + Varsayım D (UV'de CY donar) + eğik kenar çekicisi V_bg = −s^{−n} t^{−m} (n_s = 0,9682 ailesi)
       + duvarda aksiyon→eğrilik dönüşümü: V_np = −B e^{−2√2P} e^{−a x_-} cos(aϑ) (Makale 48 modeli, donusum48/yumusak48).
Sorular:
 (1) Dönüşüm terimi duvarda aksiyonu iterek dilatonu saptırır mı → κ_EFT küçük kalır mı (D'nin yükü)?
 (2) Dönüşüm verimi n_1 = ∂N/∂cos α_0 ve yerel f_NL (Planck: −0,9 ± 5,1).
 (3) Kuyruk: duvar anında ufuk içindeki kipler (k > k_duvar) dönüşmez (δN süper-ufuk), dolayısıyla PBH koşulu kalkar.
Karşılaştırma: θ = 0 (Makale 48 ana okuması) ile θ = 27° ve 28,9° kenar üyeleri.
"""
import numpy as np
from scipy.integrate import solve_ivp
src = open("donusum48.py", encoding="utf-8").read()
exec(src[:src.index("def run(")])          # S6, S2, e_s, e_T, Yfun, Vnp
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)

FAM = {0.0: (1.9766, 0.0), 27.0: (1.5708, 1.3863), 28.9: (1.5168, 1.4503)}

def make_bg(n, m):
    def Vbg(P, u):
        w = 2*u/S6; lcw = np.log(np.cosh(w)); th = np.tanh(w)
        lns = P/S2 + 1.5*lcw; lnt = P/S2 - 0.5*lcw
        V = -np.exp(-n*lns - m*lnt)
        dlns = np.array([1/S2, 1.5*th*2/S6]); dlnt = np.array([1/S2, -0.5*th*2/S6])
        g = -(n*dlns + m*dlnt)*V            # ∇V = V·∇ln|V| = V·(−n∇lns − m∇lnt)
        return V, g[0], g[1]
    return Vbg

def traj(Vbg, n, m, P0, B, al0, u0=10.0, rho_stop=None, want="end"):
    V0 = Vbg(P0, u0)[0]
    th = np.tanh(2*u0/S6)
    c = n*np.array([1/S2, 1.5*th*2/S6]) + m*np.array([1/S2, -0.5*th*2/S6]); eps = 0.5*(c @ c)
    H0 = -np.sqrt(-V0/(eps - 3))
    y = [P0, H0*c[0], u0, H0*c[1], al0, 0.0, 0.0]
    def dens(y):
        P, Pd, u, ud, al, pi, N = y
        return 0.5*Pd*Pd + 0.5*ud*ud + 0.5*Yfun(P, u)[0]*pi*pi + Vbg(P, u)[0] + (Vnp(P, u, al, B, 1.0)[0] if B else 0.0)
    def rhs(nn, y):
        P, Pd, u, ud, al, pi, N = y
        Y, YP, Yu = Yfun(P, u); Vb, VbP, Vbu = Vbg(P, u)
        if B: Vn, VnP, Vnu, Val = Vnp(P, u, al, B, 1.0)
        else: Vn = VnP = Vnu = Val = 0.0
        rho = 0.5*Pd*Pd + 0.5*ud*ud + 0.5*Y*pi*pi + Vb + Vn
        H = -np.sqrt(max(rho, 1e-300)/3)
        f = [Pd, -3*H*Pd - 0.5*YP*pi*pi - VbP - VnP, ud, -3*H*ud - 0.5*Yu*pi*pi - Vbu - Vnu, Y*pi, -3*H*pi - Val, H]
        return [v/(-H) for v in f]
    def wall(nn, y): return y[2]
    wall.terminal = True; wall.direction = -1
    def done(nn, y): return np.log(max(dens(y), 1e-300)) - rho_stop
    done.terminal = True; done.direction = 1
    n0 = 0.0; nb = 0; first = None
    while True:
        ev = [wall] if rho_stop is None else [wall, done]
        sol = solve_ivp(rhs, [n0, n0 + 80], y, events=ev, rtol=1e-10, atol=1e-12, method="DOP853")
        if rho_stop is not None and len(sol.t_events[1]): return sol.y_events[1][0], nb
        if len(sol.t_events[0]) and nb < 15:
            y = list(sol.y_events[0][0])
            if first is None:
                first = (y[:], dens(y))
                if want == "wall": return first
            y[2] = 1e-12; y[3] = -y[3]; n0 = sol.t_events[0][0]; nb += 1
        else:
            return None, nb

def setup(thd, Aw):
    n, m = FAM[thd]; Vbg = make_bg(n, m)
    yw, rw = traj(Vbg, n, m, 0.0, 0.0, 0.0, want="wall")
    P0 = S2*np.log(Aw) - yw[0]
    yw, rw = traj(Vbg, n, m, P0, 0.0, 0.0, want="wall")
    th_arr = 60 - np.degrees(np.arctan2(-yw[3], -yw[1]))
    return (Vbg, n, m, P0, yw[0], rw), th_arr
def final(cfg, beta, al0, N_after=4.0):
    Vbg, n, m, P0, Pw, rw = cfg
    B = beta*rw*np.exp(2*S2*Pw)
    yf, nb = traj(Vbg, n, m, P0, B, al0, rho_stop=np.log(rw) + 6*N_after)
    if yf is None: return np.nan, np.nan, nb
    P, Pd, u, ud, al, pi, N = yf
    v = np.array([Pd, ud]); v = v/np.linalg.norm(v)
    return (2/np.sqrt(3))*(v @ e_s), N, nb

al = np.linspace(0, 2*np.pi, 24, endpoint=False)
for thd in [0.0, 27.0, 28.9]:
    p_(f"\n===== θ_çekici = {thd}°  (n, m) = {FAM[thd]} =====")
    for Aw in [3.0, 10.0]:
        cfg, th_arr = setup(thd, Aw)
        k0, N0, nb0 = final(cfg, 0.0, 0.0)
        p_(f"  A_w = {Aw:.0f}: duvara varış θ = {th_arr:.3f}°, β = 0'da κ = {k0:+.4f} (temas {nb0})")
        p_("     β       n_1        n_2      f_NL(π/2)  f_NL(π/3)  f_NL(2π/3)   κ aralığı (α_0 üzerinden)    en çok temas")
        for beta in [0.003, 0.01, 0.03, 0.1]:
            rr = [final(cfg, beta, a0) for a0 in al]
            Nv = np.array([r[1] for r in rr]); kv = np.array([r[0] for r in rr]); nbm = max(r[2] for r in rr)
            if np.any(np.isnan(Nv)): p_(f"    {beta:6.3f}   (çözüm tamamlanmadı)"); continue
            ck = np.fft.rfft(Nv)/len(al); n1 = 2*ck[1].real; n2 = 2*ck[2].real
            def fnl(a0):
                N1 = -n1*np.sin(a0) - 2*n2*np.sin(2*a0); N2 = -n1*np.cos(a0) - 4*n2*np.cos(2*a0)
                return (5/6)*N2/N1**2
            p_(f"    {beta:6.3f}  {n1:+.5f}  {n2:+.6f}  {fnl(np.pi/2):+8.2f}  {fnl(np.pi/3):+8.2f}  {fnl(2*np.pi/3):+8.2f}     [{np.nanmin(kv):+.3f}, {np.nanmax(kv):+.3f}]   (ortanca {np.nanmedian(kv):+.3f})    {nbm}")
p_("\nPlanck 2018: f_NL(yerel) = −0,9 ± 5,1.  κ: duvardan 4 e-kat (a) sonra okunur (etkin kuram evresi; D yalnız ℓ₁₁ altını dondurur).")
open("donusum51_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")

# --- (Ek) f_NL'yi Planck aralığında tutan α₀ payları (yukarıdaki Fourier katsayılarından)
_rows = {("28.9", 3, 0.003): (0.00498, 0.000049), ("28.9", 3, 0.010): (0.01706, 0.000541), ("28.9", 3, 0.030): (0.06153, 0.003819),
         ("27", 3, 0.003): (0.00453, 0.000038), ("27", 3, 0.010): (0.01549, 0.000424), ("27", 3, 0.030): (0.05564, 0.003152),
         ("28.9", 10, 0.010): (0.00479, -0.000169), ("0", 3, 0.003): (0.00138, -0.000002)}
_a = np.linspace(0, 2*np.pi, 200001); _l = []
with np.errstate(divide="ignore", invalid="ignore"):
    for k, (n1, n2) in _rows.items():
        N1 = -n1*np.sin(_a) - 2*n2*np.sin(2*_a); N2 = -n1*np.cos(_a) - 4*n2*np.cos(2*_a); f = (5/6)*N2/N1**2
        _l.append(f"θ={k[0]:>4}° A_w={k[1]:2d} β={k[2]:.3f}: Planck 2σ'ya uyan α₀ payı = {((f > -11.1) & (f < 9.3)).mean():.3f}, 1σ = {((f > -6.0) & (f < 4.2)).mean():.3f}; |N'|=n₁ için P_α = {2.1e-9/n1**2:.1e}")
with open("donusum51_cikti.txt", "a", encoding="utf-8") as fh:
    fh.write("\n(Ek) f_NL için α₀ payları (N(α₀) Fourier katsayılarından; değerler yukarıdaki tablodan):\n" + "\n".join(_l) + "\n")
