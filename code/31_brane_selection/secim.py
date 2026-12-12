"""Makale 31 / Paper 31 — brane carpismasinda sektor secimi (hipotez).
Brane carpismasi: moduli-uzayi (Steinhardt-Turok tipi) oyuncak modeli.
Einstein cercevesi: a_E, radyon phi (potansiyelsiz, carpisma yakininda), isinim R/a^4.
Brane olcek carpanlari: a+ = a cosh u, a- = -a sinh u, u = phi/sqrt(6)  (u<0).
a-/a+ = -tanh u = exp(-k L)  (bukulme carpani)
"""
import numpy as np
import json
from scipy.integrate import solve_ivp
OUT = {}

# ---------- 1) Arka plan: analitik ve sayisal ----------
def arka_plan(R, uf, ymax=1e6):
    K = np.sqrt(1.5); b = 2*K**2/3; c4 = 4*R/3          # b = 1
    def g(y):
        s = np.sqrt(b + c4*y)
        return np.sqrt((s - np.sqrt(b))/(s + np.sqrt(b)))
    # sayisal: dphi/dy = K/(y*sqrt(b+c4 y))
    y0 = 1e-8
    phi0 = np.sqrt(6)*(uf + np.log(g(y0)))
    sol = solve_ivp(lambda y, p: [K/(y*np.sqrt(b+c4*y))], [y0, ymax], [phi0],
                    rtol=1e-11, atol=1e-13, dense_output=True)
    y = np.array([y0, 1e-4, 1e-2, 1.0, 1e2, ymax])
    u = sol.sol(y)[0]/np.sqrt(6)
    ap, am = np.sqrt(y)*np.cosh(u), -np.sqrt(y)*np.sinh(u)
    A = np.exp(-uf)*np.sqrt(b/c4)
    r = c4/(4*np.sqrt(b)); c = np.exp(2*uf)*r
    return dict(y=y, ap=ap/A, am=am/A, oran_son=ap[-1]/am[-1],
                analitik=(r+c)/(r-c), r=r, c=c, warp=am[-1]/ap[-1])

print("1) Arka plan dogrulamasi")
for R, uf in [(0.1, -0.35), (1.0, -0.8), (0.01, -1.5)]:
    d = arka_plan(R, uf)
    OUT.setdefault('arka_plan', []).append(dict(R=R, uf=uf, sayisal=d['oran_son'], analitik=d['analitik'], warp=d['warp']))
    print(f"  R={R} u_f={uf}: a+/a- son = {d['oran_son']:.6f}  analitik (r+c)/(r-c) = {d['analitik']:.6f}"
          f"  e^-kL = {d['warp']:.4f} = tanh|u_f| = {np.tanh(-uf):.4f}")

# ---------- 2) Carpisma aninda parcacik uretimi (Bogoliubov) ----------
# brane olcek carpani: gelis egimi s_in, cikis egimi s_out, yumusatma genisligi w
def beta2(k, s_in, s_out, w=1e-3, T=None):
    m, d = (s_out + s_in)/2, (s_out - s_in)/2
    a   = lambda t: 1 + m*t + d*(np.sqrt(t*t + w*w) - w)
    app = lambda t: d*w*w/(t*t + w*w)**1.5
    T = T or 400*w   # a''=0 disarida: duz dalga kesin
    def f(t, v):  # v = [Re, Im, Re', Im']
        V = k*k - app(t)/a(t)
        return [v[2], v[3], -V*v[0], -V*v[1]]
    v0 = np.exp(1j*k*T)/np.sqrt(2*k); dv0 = -1j*k*v0      # t=-T: e^{-ik t}
    s = solve_ivp(f, [-T, T], [v0.real, v0.imag, dv0.real, dv0.imag],
                  rtol=1e-10, atol=1e-13, max_step=min(w, 1/k)/8)
    v = s.y[0, -1] + 1j*s.y[1, -1]; dv = s.y[2, -1] + 1j*s.y[3, -1]
    # v = alpha e^{-ikt}/sqrt(2k) + beta e^{ikt}/sqrt(2k)
    bet = np.sqrt(k/2)*(v + dv/(1j*k))*np.exp(-1j*k*T)
    return abs(bet)**2

print("\n2) Bogoliubov: |beta|^2 * 4k^2 / Delta^2  (ince-duvar limiti 1 olmali)")
for (si, so) in [(-1.0, 3.0), (1.0, -0.5)]:
    D = so - si
    for k in [1.0, 10.0, 100.0]:
        print(f"  egim {si:+.1f}->{so:+.1f}  k={k:6.1f}: {beta2(k, si, so)*4*k*k/D**2:.4f}")

# ---------- 3) Asimetri: hangi brane daha cok isinim alir? ----------
# gelis: a+ = A(1 - c tau), a- = A(1 + c tau)   (yalnizca kinetik, bos braneler)
# cikis: a+ = A(1 + (r+g c) tau), a- = A(1 + (r - g c) tau)  (g: esneklik, c_out = g c)
# sicramalar: D+ = r + (1+g) c,  D- = r - (1+g) c ; uretim ~ D^2
print("\n3) Ayna/biz isinim enerjisi orani  N-/N+ = ((q-(1+g))/(q+(1+g)))^2 ,  q = r/c")
print("   (Einstein cercevesinde isinim enerjisi korunur -> bu oran Delta N_eff'i belirler)")
qs = np.linspace(0.2, 6, 2000)
for g in [1.0, 0.5, 0.2]:
    oran = ((qs-(1+g))/(qs+(1+g)))**2
    ok = (oran < 0.045) & (qs > g)           # CMB siniri ve radyonun donmasi (u_f<0)
    lo, hi = qs[ok].min(), qs[ok].max()
    warp = lambda q: (q-g)/(q+g)             # e^{-kL_f} = tanh|u_f| = (r-c_out)/(r+c_out)
    OUT.setdefault('pencere', []).append(dict(g=g, q_min=lo, q_max=hi, q_iptal=1+g, warp_min=warp(lo), warp_max=warp(hi)))
    print(f"  g={g}: izinli q = r/c  [{lo:.2f}, {hi:.2f}],  tam iptal q={1+g:.2f};"
          f"  son bukulme e^-kL = {warp(lo):.2f}..{warp(hi):.2f}  (kL = {-np.log(warp(hi)):.2f}..{-np.log(warp(lo)):.2f})")

# sayisal capraz kontrol: yumusak kink ile enerji orani
print("\n   Sayisal kontrol (g=1, k=1..200 enerji integrali):")
ks = np.geomspace(1, 300, 14)
for q in [0.5, 1.5, 2.0, 2.5, 4.0]:
    c = 1.0; r = q*c
    Ep = np.trapezoid([k**3*beta2(k, -c, r+c) for k in ks], ks)
    Em = np.trapezoid([k**3*beta2(k, +c, r-c) for k in ks], ks)
    OUT.setdefault('sayisal_kontrol', []).append(dict(q=q, sayisal=Em/Ep, analitik=((q-2)/(q+2))**2))
    print(f"  q={q}: N-/N+ sayisal = {Em/Ep:.4f}   analitik = {((q-2)/(q+2))**2:.4f}")

# ---------- 4) Madde: bukulme parcacik kutlesini olcekler ----------
print("\n4) Maddeye etkisi: Einstein cercevesinde kutle ~ m * a_i  ->  ayna parcacigi e^-kL kat hafif")
for q in [1.5, 2.0, 2.5]:
    w = (q-1)/(q+1); Nr = ((q-2)/(q+2))**2
    OUT.setdefault('madde', []).append(dict(q=q, warp=w, n_oran=5.36/w, N_oran=Nr, eta_oran=(5.36/w)/Nr**0.75 if Nr > 0 else None))
    print(f"  q={q}: e^-kL = {w:.3f}; ayna maddesi 5.4 kat olmak icin gereken n'/n = {5.36/w:.1f}"
          f"  (bu arada ayna isinimi N-/N+ = {((q-2)/(q+2))**2:.4f})")

json.dump(OUT, open('secim.json', 'w'), indent=1)
print(json.dumps(OUT['madde'], indent=1))
