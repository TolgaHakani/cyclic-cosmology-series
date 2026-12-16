# Paper 65: one absorption with a mobile brane phase, written in the reduced variable Delta = alpha - nu.
# Model of Papers 62-64 (V_0 = 1, a_i = 0.02, mu = 1/omega^2, f_alpha^2 = 1/18) with a kinetic term (1/2) f_nu^2 (d nu/dt)^2,
# f_nu = r f_alpha. The potential depends on Delta only, so Q = a^3 f_alpha^2 (d alpha/dt + r^2 d nu/dt) is conserved. Both
# phases start at rest (Q = 0), hence, with s = r^2/(1+r^2),
#     alpha - alpha_0 = s (Delta - Delta_0),   d alpha/dt = s d Delta/dt,   d nu/dt = -(1-s) d Delta/dt,
#     kinetic energy of the two phases = (1/2) s f_alpha^2 (d Delta/dt)^2,
#     Delta'' + 3 H Delta' = -V_Delta/(s f_alpha^2).
# A fixed brane phase is s = 1 (r = None). Integrating Delta itself keeps full precision arbitrarily close to the unstable
# phase Delta_0 = 0, which the difference alpha - nu of two stored numbers cannot do.
#
# Together with the history the script integrates its first variation U = d(state)/d Delta_0 (tangent equation; the
# Jacobian-vector product of the right-hand side is taken with a complex step, which has no cancellation error). The
# release (ln a = ln a_p) and the absorption (y = 0) are events of the state, so the variation is corrected there by
# -(d state/dt) x (variation of the event function)/(its time derivative).
#
# Three matchings at the absorption, where the brane and its phase nu disappear:
#   M0  the kinetic energy of nu is dropped (energy not conserved; what izo65.py, dizi65.py, pencere65.py did)
#   M1  the kinetic energy of nu goes to radiation; the velocity of the axion is continuous
#   M2  the whole shift charge Q goes to the axion (Q = 0: the axion stops); all remaining kinetic energy goes to radiation
# Output per matching: L = ln X, dL/dDelta_0, drift alpha_f - alpha_0, J = d alpha_f/d alpha_0 at fixed nu_0.
import numpy as np
from scipy.integrate import solve_ivp
AS = 3.0; F2 = 1/(2*AS**2); N1 = 0.0615; NP = -N1; LO, HI, F0 = -11.1, 9.3, -2.7; AI = 0.02; A0 = np.pi/2
EPS = 1e-30
def sfac(r): return 1.0 if r is None else r*r/(1+r*r)
def kappa(eta, r): return eta/(sfac(r)*F2)
def rhs(u, held, eta, mu, var, s):
    lna, y, yd, D, Dd = u; a = np.exp(lna); c = np.cos(D); sn = np.sin(D)
    if held: v, dv = 1.0, 0.0
    else:    v, dv = y, 1.0
    if var == "A": V = (1+eta*c)*v; Vy = (1+eta*c)*dv; VD = -eta*sn*v
    else:          w = 4*y*(1-y); V = v + eta*w*c; Vy = dv + eta*4*(1-2*y)*c; VD = -eta*w*sn
    H = np.sqrt((a**-4 + 0.5*mu*yd*yd + 0.5*s*F2*Dd*Dd + V)/3)
    if held: return np.array([H, 0*H, 0*H, Dd, -3*H*Dd - VD/(s*F2)])
    return np.array([H, yd, -3*H*yd - Vy/mu, Dd, -3*H*Dd - VD/(s*F2)])
def aug(t, w, held, eta, mu, var, s):
    u = w[:5]; v = w[5:]; sc = EPS/max(1.0, np.abs(v).max())
    f = rhs(u + 1j*sc*v, held, eta, mu, var, s)
    return np.concatenate([f.real, f.imag/sc])
def gz(z2):
    """arcsinh(z)/z as a function of z^2 (valid for complex z^2 near the positive real axis)."""
    if abs(z2) < 1e-6: return 1 - z2/6 + 3*z2*z2/40
    z = np.sqrt(z2); return np.arcsinh(z)/z
def match(u, mu, s, r, D0):
    """Returns for M0, M1, M2: (ln X, drift alpha_f - alpha_0). u may be complex."""
    lna, y, yd, D, Dd = u; a = np.exp(lna); Ky = 0.5*mu*yd*yd
    ald = s*Dd; Ka = 0.5*F2*ald*ald; Kn = 0.0 if r is None else 0.5*r*r*F2*((1-s)*Dd)**2
    res = []
    for m in (0, 1, 2):
        X = 1 + a**4*(Ky + (Kn if m >= 1 else 0.0) + (Ka if m == 2 else 0.0))
        if m == 2: tail = 0.0*Dd
        else:      tail = ald*np.sqrt(3)*a*a/np.sqrt(X)*gz(Ka*a**4/X)
        res.append((np.log(X), s*(D - D0) + tail))
    return res
def event(D0, eta, a_p, om, var, r, tangent=True):
    """One history. Returns dict with per-matching arrays L, dL, drift, J and Delta_c, U_c = dDelta_c/dDelta_0,
    dU = d(dDelta_c/dt)/dDelta_0, the energy shares at the absorption, and a_c."""
    mu = 1.0/om**2; s = sfac(r)
    kw = dict(method="DOP853", rtol=1e-11, atol=1e-13)
    w0 = np.array([np.log(AI), 1.0, 0.0, D0, 0.0, 0.0, 0.0, 0.0, 1.0 if tangent else 0.0, 0.0])
    ev = lambda t, w: w[0] - np.log(a_p); ev.terminal = True
    s1 = solve_ivp(lambda t, w: aug(t, w, True, eta, mu, var, s), [0, 1e4], w0, events=ev, **kw)
    w = s1.y[:, -1].copy(); f = rhs(w[:5], True, eta, mu, var, s); w[5:] -= f*w[5]/f[0]; w[0] = np.log(a_p)
    ev2 = lambda t, w: w[1]; ev2.terminal = True; ev2.direction = -1
    s2 = solve_ivp(lambda t, w: aug(t, w, False, eta, mu, var, s), [0, 1e4], w, events=ev2, **kw)
    if not (s1.success and s2.success and len(s2.t_events[0]) == 1): raise RuntimeError("integration did not end at the absorption")
    w = s2.y[:, -1].copy(); f = rhs(w[:5], False, eta, mu, var, s); w[5:] -= f*w[6]/f[1]; w[1] = 0.0
    u = w[:5]; v = w[5:]; sc = EPS/max(1.0, np.abs(v).max())
    mc = match(u + 1j*sc*v, mu, s, r, D0)
    L = np.array([m[0].real for m in mc]); dL = np.array([m[0].imag/sc for m in mc])
    dr = np.array([m[1].real for m in mc]); J = np.array([1 - s + m[1].imag/sc for m in mc])   # d(drift)/dDelta_0 = s(U-1)+dtail
    a = np.exp(u[0]); rho = 3*f[0]**2
    Kn = 0.0 if r is None else 0.5*r*r*F2*((1-s)*u[4])**2; Ka = 0.5*F2*(s*u[4])**2
    return dict(L=L, dL=dL, drift=dr, J=J, Dc=u[3], Uc=v[3], dU=v[4], Ddc=u[4], ac=a, t1=s1.t[-1], t2=s2.t[-1],
                share_nu=Kn/rho, share_al=Ka/rho, share_y=0.5*mu*u[2]**2/rho)
def tests(D0, eta, a_p, om, var, r, hrel=0.05, hmax=2e-3):
    """T, f_NL, J, F_iso (alpha_0 = pi/2) for the three matchings. dL/dDelta_0 is exact (tangent); the second derivative
    is a five-point difference of it with step h = min(hmax, hrel |Delta_0|) (at Delta_0 = 0 pass hmax explicitly)."""
    h = min(hmax, hrel*abs(D0)) if D0 != 0 else hmax
    e0 = event(D0, eta, a_p, om, var, r)
    R = [event(D0 + k*h, eta, a_p, om, var, r)["dL"] for k in (-2, -1, 1, 2)]
    L2 = (R[0] - 8*R[1] + 8*R[2] - R[3])/(12*h)
    T = 1 + e0["dL"]/(4*NP); f = (F0 + 5*L2/(24*NP**2))/T**2
    af = A0 + e0["drift"]; Fi = np.abs(T/e0["J"]*np.tan(af/2))
    return dict(T=T, f=f, J=e0["J"], Fiso=Fi, drift=e0["drift"], L=e0["L"], L2=L2, e=e0)
