# -*- coding: utf-8 -*-
"""
iki48b.py — Madde 6 (Makale 48 geliştirme): q = 175 iki alanlı (dilaton φ + yarıçap ρ = ln R) sınırsızlık eyeri.
Model (sabitkuantum48.py ile aynı): V = −A e^{−2√2φ−4ρ} + B e^{−3√2φ−qρ}, A = 1/(1−4/q), B = 4A/q;  vadi ρ* = δ√2 φ, δ = −1/(q−4).
Tam ölçekleme simetrisi (n_U = 3) ⇒ kapalı eyer = açık çözümün karmaşık görüntüsü:
    a_kapalı = i e^{−iθ0} a_açık(T),  T_c − T = (−t) e^{iθ0},  φ_kapalı = φ_açık + iφI,  ρ_kapalı = ρ_açık + iδ√2 φI.
Makale 48'de ρ_SP = η gerçek alınmıştı; ağır kipin çöküş yakınındaki iki bileşeni x^{γ±iΩ} (x = T_c − T) gerçek çözümde eşit genlikli,
döndürmede x^{γ−iΩ} bileşeni e^{+Ωθ0} kadar büyür. Burada η karmaşık (iki gerçek parametre) ve koşul c₋(η) = 0 (iki gerçek koşul): sınır değer problemi.
"""
import numpy as np
from scipy.integrate import solve_ivp
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
s2 = np.sqrt(2.0)
def make2(q, nU=3.0):
    dl = (2 - nU)/(q - 4); A = 1/(1 - 4/q); B = 4*A/q
    def V(ph, rh):
        v1 = -A*np.exp(-2*s2*ph - 4*rh); v2 = B*np.exp(-nU*s2*ph - q*rh)
        return v1 + v2, -(2*s2*v1 + nU*s2*v2), -(4*v1 + q*v2)
    def rhs(y):
        a, ad, ph, phd, rh, rhd = y
        v, vp, vr = V(ph, rh)
        return np.array([ad, -(a/3)*(phd*phd + rhd*rhd - v), phd, -3*ad/a*phd - vp, rhd, -3*ad/a*rhd - vr])
    def Vrr(ph, rh):                                  # ∂²V/∂ρ² = 16 v1 + q² v2
        return -16*A*np.exp(-2*s2*ph - 4*rh) + q*q*B*np.exp(-nU*s2*ph - q*rh)
    return V, rhs, dl, Vrr

def open_sol(q, eta, T1, xend=1e-9, nfit=3000):
    """Açık evren (Lorentz zamanı T), ρ_SP = η (karmaşık olabilir). T1'e kadar gerçek T, sonra T_c'ye doğru x = T_c − T ışını."""
    V, rhs, dl, Vrr = make2(q); n = 2 + 4*dl; cn = s2*n
    t0 = 1e-4; v, vp, vr = V(0.0, eta)
    y0 = np.array([t0 + v*t0**3/18, 1 + v*t0**2/6, -vp*t0**2/8, -vp*t0/4, eta - vr*t0**2/8, -vr*t0/4], dtype=complex)
    if T1 is None:                                   # sabitkuantum48'deki gibi: φ' = −40/c_n olayına kadar (çöküşe yakın)
        def small(t, y): return y[3].real + 40.0/cn
        small.terminal = True; small.direction = -1
        s1 = solve_ivp(lambda t, y: rhs(y), [t0, 50], y0, events=[small], rtol=1e-13, atol=1e-16, method="DOP853")
        T1 = s1.t[-1]
    else:
        s1 = solve_ivp(lambda t, y: rhs(y), [t0, T1], y0, rtol=1e-13, atol=1e-16, method="DOP853")
    y1 = s1.y[:, -1]
    Tc = T1 + 1.0/((cn/2)*(-y1[3]))
    for _ in range(80):
        x0 = Tc - T1; L = np.log(abs(x0)/xend)
        so = solve_ivp(lambda sg, y: x0*np.exp(-sg)*rhs(y), [0, L], y1, rtol=1e-13, atol=1e-16, method="DOP853", dense_output=True)
        ye = so.y[:, -1]; xe = x0*np.exp(-so.t[-1])        # integrasyonun gerçekten durduğu nokta
        Tn = (Tc - xe) + 1.0/((cn/2)*(-ye[3]))
        if abs(Tn - Tc) < 1e-14 and so.status == 0: break
        Tc = Tn
    return dict(Tc=Tc, x0=x0, L=L, so=so, rhs=rhs, dl=dl, n=n, Vrr=Vrr, V=V, T1=T1)

def heavy(r, x_lo=1e-8, x_hi=1e-3, npt=3000):
    """Ağır kip D = ρ − δ√2φ; düzgün kısım + c₊ x^{γ+iΩ} + c₋ x^{γ−iΩ}. γ, Ω yerel doğrusallaştırmadan (çekicide)."""
    x0, so, dl = r["x0"], r["so"], r["dl"]
    sg = np.linspace(np.log(abs(x0)/x_hi), np.log(abs(x0)/x_lo), npt); Y = so.sol(sg); x = x0*np.exp(-sg)
    eps_eff = r["n"]**2/(1 + 2*dl*dl); p = 1/eps_eff
    # m²x²/... : vadide V_ρρ/V oranı sabit; H = −p/x ⇒ ρ_xx + (3p/x)ρ_x + (V_ρρ/(?)) ρ = 0. V_ρρ·x² ölçeklemede sabit: sayısal al
    mx2 = (r["Vrr"](Y[2], Y[4])*x*x).real; m2 = np.median(mx2[-200:])
    disc = (1 - 3*p)**2 - 4*m2
    gam = (1 - 3*p)/2; Om = np.sqrt(-disc + 0j).real/2
    D = Y[4] - dl*s2*Y[2]; qq = x**(1 - 3*p)
    Bm = np.vstack([np.ones_like(x), qq, qq*qq, np.log(x)*0 + x**(2 - 2*p), x**(gam + 1j*Om), x**(gam - 1j*Om)]).T
    co, *_ = np.linalg.lstsq(Bm, D, rcond=None)
    res = np.abs(Bm @ co - D).max()
    return co[4], co[5], gam, Om, res, p

q = 175.0
V, rhs, dl, Vrr = make2(q); n = 2 + 4*dl; eps_eff = n*n/(1 + 2*dl*dl)
th0 = np.pi*eps_eff/(2*(eps_eff - 1)); phiI = -2*th0/(s2*n)
p_(f"q = {q:.0f}: n = {n:.6f}, δ = {dl:+.6f}, ε_etkin = {eps_eff:.5f}, θ0 = {np.degrees(th0):.3f}°, φI = {phiI:+.6f}")
r0 = open_sol(q, 0.0, None); T1 = r0["T1"]
cp, cm, gam, Om, res, p = heavy(r0)
p_(f"(1) Gerçek η = 0: T_1 = {T1:.8f} (φ' = −40/c_n), T_c = {r0['Tc']:.10f} (sabitkuantum48: 1,23641);  ağır kip: γ = {gam:.4f}, Ω = {Om:.4f} ⇒ döndürmede büyüme e^(Ωθ0) = {np.exp(Om*th0):.2e}")
p_(f"    c₊ = {cp:.3e}, c₋ = {cm:.3e} (gerçek çözümde |c₊| = |c₋|), uydurma artığı {res:.1e}")

# (2) Newton: karmaşık η, c₋(η) = 0
p_("\n(2) Sınır değer koşulu c₋(η) = 0, η karmaşık (Newton, sonlu fark Jacobi)")
eta = 0.0 + 0.0j
for it in range(8):
    r = open_sol(q, eta, T1); _, cm, *_ = heavy(r)
    h = 1e-6
    _, cmr, *_ = heavy(open_sol(q, eta + h, T1)); _, cmi, *_ = heavy(open_sol(q, eta + 1j*h, T1))
    J = np.array([[(cmr - cm).real/h, (cmi - cm).real/h], [(cmr - cm).imag/h, (cmi - cm).imag/h]])
    d = np.linalg.solve(J, -np.array([cm.real, cm.imag]))
    p_(f"    #{it}: η = {eta:.12f}, |c₋| = {abs(cm):.2e}")
    if abs(cm) < 1e-15: break
    eta = eta + d[0] + 1j*d[1]
r = open_sol(q, eta, T1); cp, cm, gam, Om, res, p = heavy(r)
p_(f"    çözüm: η = {eta.real:+.10f} {eta.imag:+.10f}i, |c₋| = {abs(cm):.1e}, c₊ = {cp:.3e}, T_c = {r['Tc']:.10f}")
p_(f"    kapalı eyerin güney kutbu: φ_SP = {phiI:+.6f}i,  ρ_SP = η + iδ√2φI = {eta.real:+.8f} {eta.imag + dl*s2*phiI:+.8f}i")

# (3) Kapalı eyer: T_c − T = x e^{iψ}, ψ: ışın yönünden θ0'a yay, sonra (−t) = x boyunca Lorentzçi kol
def closed_check(r, xr, label):
    so, x0, Tc = r["so"], r["x0"], r["Tc"]; rhs_ = r["rhs"]
    sg_r = np.log(abs(x0)/xr); y = so.sol(sg_r).astype(complex); psi0 = np.angle(x0)
    arc = solve_ivp(lambda th, yy: (-1j*xr*np.exp(1j*th))*rhs_(yy), [psi0, th0], y, rtol=1e-12, atol=1e-15, method="DOP853")
    y = arc.y[:, -1]
    rad = solve_ivp(lambda sg, yy: (xr*np.exp(-sg)*np.exp(1j*th0))*rhs_(yy), [0, np.log(xr/1e-7)], y, rtol=1e-12, atol=1e-15,
                    method="DOP853", dense_output=True)
    line = f"    {label}, x = {xr}:"
    vals = []
    for tt in [xr, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7]:
        if tt > xr: continue
        yy = rad.sol(np.log(xr/tt)); ac = 1j*np.exp(-1j*th0)*yy[0]
        ia = ac.imag/ac.real; iph = (yy[2] + 1j*phiI).imag; irh = (yy[4] + 1j*dl*s2*phiI).imag
        vals.append((tt, ia, iph, irh))
        line += f" [−t={tt:.0e}: Im a/Re a={ia:+.1e}, Im φ={iph:+.1e}, Im ρ={irh:+.1e}]"
    p_(line); return vals
p_(f"\n(3) Kapalı eyer (simetri görüntüsü) üzerinde sanal kısımlar; tek alan ε = 4 karşılaştırması: −t = 1e-3'te Im a/Re a ≈ −0,055, sönme (−t)^((ε−3)/(ε−1)·p…)")
closed_check(r0, 0.02, "η = 0 (Makale 48)")
closed_check(r0, 0.002, "η = 0 (Makale 48)")
v1 = closed_check(r, 0.02, "η ayarlı (c₋ = 0)")
v2 = closed_check(r, 0.002, "η ayarlı (c₋ = 0)")
v3 = closed_check(r, 0.0002, "η ayarlı (c₋ = 0)")
tt = np.array([v[0] for v in v2]); ia = np.abs([v[1] for v in v2]); iph = np.abs([v[2] for v in v2])
m = tt <= 1e-4
if m.sum() >= 2:
    p_(f"    sönme üssü (η ayarlı, x = 0,002): |Im a/Re a| ∝ (−t)^{np.polyfit(np.log(tt[m]), np.log(ia[m]), 1)[0]:.3f}, |Im φ| ∝ (−t)^{np.polyfit(np.log(tt[m]), np.log(iph[m]), 1)[0]:.3f}")
p_("    dönüş yarıçapına bağımsızlık: aynı −t'de x = 0,02 / 0,002 / 0,0002 değerleri yukarıda karşılaştırılabilir.")
open("/home/claude/m48/kod/iki48b_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
