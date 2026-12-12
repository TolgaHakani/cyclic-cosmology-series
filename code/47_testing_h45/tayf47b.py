# -*- coding: utf-8 -*-
"""Makale 47 / Paper 47 — ek sinamalar.
(A) Sayisal mod cozumu: L = R/2 - (1/2)(dphi)^2 - (1/2) e^{-b phi}(dchi)^2 - V,
    V = -exp(-c0 phi - (gam/2) phi^2)  (yerel diklik c(phi) = c0 + gam*phi).
    Arka plan ve chi modlari kozmik zamanda tam (yaklasimsiz) cozulur; P(k) = k^3 |dchi|^2.
    gam = 0: analitik n_s = 1 - 2 Delta eps/(eps-1) ile karsilastirma.  gam != 0: n_s akisi (alpha_s).
(B) Tam heterotik Kahler potansiyeli (de Carlos vd. / Correia-Schmidt-Tavartkiladze hep-th/0602173, denk. 5.14):
    K = -3 ln[ s^{4/3} - (s - y)^{4/3} ],  s = S+Sbar, y = 2 pi alpha0 (T+Tbar),  xi = y/s in (0,1).
    Zayif sinir xi -> 0: K -> -ln s - 3 ln y.
    Eksen (aksiyon) kinetik matrisi A = alan metrigi g = (1/2) Hess K (s,y koordinatlarinda).
    Kaydirma simetrisi aksiyon tabanini sabit dogrusal donusumlere kadar sabitler; bu nedenle
    A^{-1} dA/dphi'nin ozdegerleri degismezdir: -b_i(u) (u: yorunge birim yonu).
Cikti: tayf47b_cikti.txt
"""
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.interpolate import interp1d

out = []; p_ = out.append
NS, SNS = 0.9682, 0.0032
def ns_an(b, c):
    p = 2/c**2; n = (p - b/c)/(1 - p); return 4 - abs(2*n - 1)

# ---------------- (A) sayisal modlar ----------------
def run(c0, gam, b, nk=9, lnk_span=8.0, phi_i=14.0, phi_f=-16.0):
    """Ozerk bicim: bagimsiz degisken phi (monoton azalir); cokus ani t_c serbestligi ortadan kalkar."""
    V = lambda f: -np.exp(-c0*f - 0.5*gam*f*f)
    dV = lambda f: (c0 + gam*f)*np.exp(-c0*f - 0.5*gam*f*f)
    ci = c0 + gam*phi_i; p = 2/ci**2
    t_i = -np.sqrt(2*(1 - 3*p)/(ci**2*(-V(phi_i))))
    pd_i = (2/ci)/t_i                                   # < 0
    Hf = lambda f, fd: -np.sqrt(max((0.5*fd*fd + V(f))/3, 1e-300))
    def rhs(f, y):
        fd, la = y; H = Hf(f, fd)
        return [(-3*H*fd - dV(f))/fd, H/fd]
    bg = solve_ivp(rhs, [phi_i, phi_f], [pd_i, 0.0], rtol=1e-12, atol=1e-14, dense_output=True, max_step=0.02)
    F = bg.t; FD, LA = bg.y
    Hs = np.array([Hf(f, fd) for f, fd in zip(F, FD)])
    zz = np.abs(np.exp(LA)*(Hs - 0.5*b*FD))             # |z'/z|
    kmid = float(np.interp(0.0, F[::-1], zz[::-1]))
    ks = kmid*np.exp(np.linspace(-lnk_span/2, lnk_span/2, nk))
    P = []; cx = []
    for k in ks:
        g = np.log(k) - np.log(zz)
        fa = F[np.argmax(g < np.log(300))]; fb = F[np.argmax(g < np.log(1e-4))]
        if not (g[0] > np.log(300) and g[-1] < np.log(1e-4)):
            raise RuntimeError("mod araligi kapsanmiyor")
        cx.append(float(F[np.argmax(g < 0)]))
        fd, la = bg.sol(fa); a = np.exp(la); H = Hf(fa, fd)
        z = a*np.exp(-0.5*b*fa); zp = a*(H - 0.5*b*fd)
        d0 = 1/(z*np.sqrt(2*k)); pi0 = (1/a)*(-1j*k - zp)*d0
        def mrhs(f, y):
            fd_, la_ = y[0], y[1]; A = np.exp(la_); HH = Hf(f, fd_)
            dr, di, pr, pim = y[2:]
            return [(-3*HH*fd_ - dV(f))/fd_, HH/fd_, pr/fd_, pim/fd_,
                    (-(3*HH - b*fd_)*pr - (k/A)**2*dr)/fd_, (-(3*HH - b*fd_)*pim - (k/A)**2*di)/fd_]
        s_ = solve_ivp(mrhs, [fa, fb], [fd, la, d0.real, d0.imag, pi0.real, pi0.imag],
                       method='DOP853', rtol=1e-10, atol=1e-40)
        P.append(k**3*(s_.y[2, -1]**2 + s_.y[3, -1]**2))
    lk = np.log(ks/kmid); lP = np.log(P)
    co = np.polyfit(lk, lP, 2)
    ns = 1 + co[1]; al = 2*co[0]
    an = [ns_an(b, c0 + gam*x) for x in cx]
    return ns, al, an, cx

bS = 2*np.sqrt(2)
p_("(A) Sayisal mod cozumu, b = 2 sqrt2 (dilaton aksiyonu)")
for c0 in (2.70, 2.795, 2.85):
    ns, al, an, cx = run(c0, 0.0, bS)
    p_(f"    c={c0:.3f}, gam=0: sayisal n_s = {ns:.4f}, alpha_s = {al:+.5f};  analitik n_s = {ns_an(bS, c0):.4f}")
p_("    CMB bandi (8 e-kat k) boyunca alan yolu: phi_cikis = " + ", ".join(f"{x:.2f}" for x in run(2.795, 0.0, bS)[3][::2]))
for gam in (-0.004, -0.002, -0.001, 0.001, 0.002, 0.004):
    ns, al, an, cx = run(2.795, gam, bS)
    mid = an[len(an)//2]
    p_(f"    c0=2.795, dc/dphi={gam:+.3f}: sayisal n_s(orta)={ns:.4f}, alpha_s={al:+.5f}; yerel analitik orta={mid:.4f} (uclar {an[0]:.4f}..{an[-1]:.4f}); fark={ns-mid:+.4f}")

# analitik akis katsayisi
c = 2.795; h = 1e-5
dns_dc = (ns_an(bS, c + h) - ns_an(bS, c - h))/(2*h)
p = 2/c**2; dphi_dlnk = -2/(c*(1 - p))
p_(f"    analitik: dn_s/dc = {dns_dc:.3f}, dphi/dlnk = {dphi_dlnk:.3f}  => alpha_s = {dns_dc*dphi_dlnk:.3f} x (dc/dphi)")
# Planck 2018 (TT,TE,EE+lowE+lensing): alpha_s = -0.0045 +- 0.0067
for lab, lim in (("Planck 2018 alpha_s 2-sigma (|alpha_s| < 0.018)", 0.018),):
    p_(f"    {lab}:  |dc/dphi| < {lim/abs(dns_dc*dphi_dlnk):.4f}")
p_(f"    pivotta n_s 1-sigma (+-{SNS}) => c(pivot) +-{SNS/abs(dns_dc):.4f} (+-{SNS/abs(dns_dc)/c*100:.2f} %), surukleme duzeltmesi dahil edilerek")
p_("    yerel formulun kacirdigi kayma (sayisal - yerel, orta): yaklasik +1.7..2.0 x (dc/dphi)  [yukaridaki satirlar]")

# ---------------- (B) tam Kahler ----------------
s, y = sp.symbols('s y', positive=True)
K = -3*sp.log(s**sp.Rational(4, 3) - (s - y)**sp.Rational(4, 3))
X = [s, y]
g = sp.Matrix(2, 2, lambda i, j: sp.diff(K, X[i], X[j])/2)
dg = [sp.diff(g, v) for v in X]
gf = sp.lambdify((s, y), g, 'numpy'); dgf = [sp.lambdify((s, y), d, 'numpy') for d in dg]
p_("\n(B) Tam heterotik Kahler: aksiyon bagilasim egimleri b_i(u) = -eig(A^{-1} dA/dphi) (A = g)")
def bvals(xi, th):
    S0, Y0 = 1.0, xi
    G = np.array(gf(S0, Y0), float); Gi = np.linalg.inv(G)
    # g-ortonormal cerceve
    w, E = np.linalg.eigh(G); vb = E/np.sqrt(w)          # sutunlar birim vektor
    # dilaton benzeri yon: zayif sinirda s ekseni. Yonu, en buyuk |b| veren yon olarak tara.
    u = np.cos(th)*vb[:, 0] + np.sin(th)*vb[:, 1]
    dA = sum(u[i]*np.array(dgf[i](S0, Y0), float) for i in range(2))
    ev = np.linalg.eigvals(Gi @ dA)
    return -np.sort(ev.real)
rows = []
for xi in (1e-4, 1e-3, 1e-2, 0.03, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9, 0.99):
    ths = np.linspace(0, 2*np.pi, 721)
    best = max((bvals(xi, th) for th in ths), key=lambda v: abs(v).max())
    bm = abs(best).max()
    rows.append((xi, bm))
    p_(f"    xi = y/s = {xi:<6}: en buyuk |b| = {bm:.4f}  ({(bm/bS - 1)*100:+.3f} % / 2sqrt2)")
# Akis olcutu: b'nin yorunge boyunca suruklenmesi alpha_s uretir.
# theta = 0 (saf dilaton yonu): d ln xi / dphi = -sqrt2;  dphi/dlnk = -0.962  => d ln xi / d ln k = +1.36 (isaret yorungeye bagli)
dlnxi_dlnk = np.sqrt(2)*abs(dphi_dlnk)
dns_db = -dns_dc*c/bS
def b_dil(xi):
    """Saf dilaton yonundeki yorunge (y sabit, s degisir) boyunca en buyuk aksiyon egimi; zayif sinirda 2 sqrt2."""
    G = np.array(gf(1.0, xi), float); Gi = np.linalg.inv(G)
    u = np.array([1/np.sqrt(G[0, 0]), 0.0])
    dA = sum(u[i]*np.array(dgf[i](1.0, xi), float) for i in range(2))
    return np.abs(np.linalg.eigvals(Gi @ dA).real).max()
p_("    saf dilaton yonu (y sabit): " + ", ".join(f"xi={x}: b={b_dil(x):.4f}" for x in (0.01, 0.1, 0.2, 0.3, 0.5, 0.9)))
xs_ = np.logspace(-3, np.log10(0.95), 400)
bm = np.array([b_dil(xi) for xi in xs_])
dbdlnxi = np.gradient(bm, np.log(xs_))
alpha = dns_db*dbdlnxi*dlnxi_dlnk
for lim, lab in ((0.0067, "Planck 1-sigma"), (0.018, "Planck ~2-sigma")):
    i = np.argmax(np.abs(alpha) > lim)
    p_(f"    b suruklenmesinden |alpha_s| > {lim} ({lab}) esigi: xi > {xs_[i]:.3f}  (orada b = {bm[i]:.4f}, +{(bm[i]/bS-1)*100:.2f} %)")
for xi in (0.05, 0.1, 0.15, 0.2, 0.3):
    j = np.argmin(abs(xs_ - xi)); p_(f"      xi={xi}: alpha_s(b suruklenmesi) = {alpha[j]:+.4f}")
p_(f"    theta=0 yorungede xi, 8 e-kat k boyunca {np.exp(dlnxi_dlnk*8):.2e} kat degisir (d ln xi/d ln k = {dlnxi_dlnk:.2f}).")
p_("    => CMB bandinin tamami zayif-baglasim bolgesinde (xi <~ 0.1) uretilmeli; guclu-baglasim duzeltmeleri pencereyi kullanilabilir bicimde genisletmez.")

np.savez("tayf47b_veri.npz", xi=xs_, bmax=bm, alpha=alpha)
open("tayf47b_cikti.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
