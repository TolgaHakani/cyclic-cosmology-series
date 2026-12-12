"""
Makale 4: Modüle edilmiş yarı-de Sitter arka planda kütlesiz spektatör alanın güç spektrumu.
Arka plan: karanlık enerji baskın, w = -1 + eps sin^2(omega x + phi), x = ln a.
  ln H(x) = ln H0 - (3 eps/4) x + (3 eps/(8 omega)) [sin(2 omega x + 2 phi) - sin 2 phi]   (kesin, Makale 2 Denk. f)
Mod denklemi (x zaman değişkeni): s'' + (3 - eps_H) s' + (k/(aH))^2 s = 0,  eps_H = -d ln H/dx.
Bunch-Davies başlangıcı: k/(aH) = Kin'de s = e^{-ik eta}/(a sqrt(2k)), s' = s(-ik/(aH) - 1).
P(k) = k^3 |s|^2 / (2 pi^2), k/(aH) = Kend'de.
"""
import numpy as np
from scipy.integrate import solve_ivp

def lnH(x, eps, om, ph):
    return -0.75*eps*x + 3*eps/(8*om)*(np.sin(2*om*x+2*ph) - np.sin(2*ph))
def epsH(x, eps, om, ph):
    return 1.5*eps*np.sin(om*x+ph)**2

def spektrum(lnk, eps, om, ph, Kin=300.0, Kend=1e-3, rtol=1e-8):
    """lnk: ln k dizisi (H0=1, a=1 at x=0 birimleri). Döndürür: ln P(k) (2 pi^2 çarpanı hariç: ln k^3|s|^2)."""
    out = np.empty(len(lnk))
    for i, L in enumerate(lnk):
        # x_in: k/(aH)=Kin -> L - x - lnH(x) = ln Kin ; yaklaşık çöz (lnH yavaş)
        f = lambda x, t: L - x - lnH(x, eps, om, ph) - np.log(t)
        xi = L - np.log(Kin); xe = L - np.log(Kend)
        for _ in range(30): xi = L - np.log(Kin) - lnH(xi, eps, om, ph)
        for _ in range(30): xe = L - np.log(Kend) - lnH(xe, eps, om, ph)
        k = np.exp(L)
        aHi = np.exp(xi + lnH(xi, eps, om, ph))
        # eta(x_i): sabit bir faz; |s|^2 için önemsiz
        s0 = 1/(np.exp(xi)*np.sqrt(2*k)) + 0j
        ds0 = s0*(-1j*k/aHi - 1)
        def rhs(x, y):
            s = y[0] + 1j*y[1]; ds = y[2] + 1j*y[3]
            q = k/np.exp(x + lnH(x, eps, om, ph))
            dds = -(3 - epsH(x, eps, om, ph))*ds - q*q*s
            return [ds.real, ds.imag, dds.real, dds.imag]
        sol = solve_ivp(rhs, (xi, xe), [s0.real, s0.imag, ds0.real, ds0.imag], method='DOP853', rtol=rtol, atol=1e-14*abs(s0))
        s = sol.y[0, -1] + 1j*sol.y[1, -1]
        out[i] = 3*L + 2*np.log(abs(s))
    return out

def uydur(lnk, lnP, om_guess):
    """ln P = c0 + c1 lnk + A cos(w lnk + p): w taraması + doğrusal en küçük kareler."""
    best = None
    for w in np.linspace(0.5*om_guess, 1.5*om_guess, 801):
        X = np.c_[np.ones_like(lnk), lnk, np.cos(w*lnk), np.sin(w*lnk)]
        c, *_ = np.linalg.lstsq(X, lnP, rcond=None)
        r = np.sum((X@c - lnP)**2)
        if best is None or r < best[0]: best = (r, w, c)
    r, w, c = best
    return dict(w=w, A=np.hypot(c[2], c[3]), tilt=c[1], rms=np.sqrt(r/len(lnk)))
