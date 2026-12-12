"""H31 / B1: secimin yonu alan turune bagli mi?
Kesin arka plan (b=1, A=1, c=1/4, g=1 kendiliginden: K korunur):
  tau<0 (bos, kinetik):  a+ = 1 + |tau|/4 ,  a- = 1 - |tau|/4
  tau>0 (isinimli):      y = tau + q tau^2/4 ,  u = u_f + 0.5 ln[(sqrt(1+q y)-1)/(sqrt(1+q y)+1)],  e^{2u_f} = 1/q
                         a+ = sqrt(y) cosh u ,  a- = -sqrt(y) sinh u
Alanlar (konformal zaman, chi = a*phi):
  skaler: chi'' + [k^2 + m^2 a^2 + (6 xi - 1) a''/a] chi = 0 ; tau=0'da chi' sicramasi (1-6xi)*Delta(a'/a)*chi
  Dirac : i u' = H u , H = [[m a, k],[k, -m a]]
Cikti: N-/N+ (sayi ve enerji agirlikli) ve oncu mertebe ongorusu ((q-2)/(q+2))^2."""
import json, numpy as np
from scipy.integrate import solve_ivp

# Kesin cozum sadelesiyor: sqrt(1+q y) = 1 + q tau/2, dolayisiyla
#   a+- = [(s+1) +- (s-1)/q]/2 = 1 + (q +- 1) tau/4   (carpismadan sonra tam dogrusal, a'' = 0)
def a_fun(sg, tau, q):
    if tau < 0:
        return 1 + sg*(-tau)/4, -sg/4, 0.0
    return 1 + (q + sg)*tau/4, (q + sg)/4, 0.0

# kontrol: kapali bicim ile dogrudan formulun karsilastirmasi
for q in (1.5, 4.0):
    for tau in (0.3, 2.0):
        yv = tau + q*tau**2/4; sv = np.sqrt(1 + q*yv); uv = -np.log(q)/2 + 0.5*np.log((sv-1)/(sv+1))
        assert abs(np.sqrt(yv)*np.cosh(uv) - a_fun(+1, tau, q)[0]) < 1e-12
        assert abs(-np.sqrt(yv)*np.sinh(uv) - a_fun(-1, tau, q)[0]) < 1e-12
print('kesin cozum = dogrusal profil: dogrulandi')

T0, T1 = -2.0, 3.0

def skaler(k, m, xi, sg, q):
    def rhs(tau, v):
        a, ap, app = a_fun(sg, tau, q)
        W = k*k + m*m*a*a + (6*xi - 1)*app/a
        return [v[2], v[3], -W*v[0], -W*v[1]]
    a0 = a_fun(sg, T0, q)[0]; w0 = np.sqrt(k*k + m*m*a0*a0)
    chi = 1/np.sqrt(2*w0) + 0j; dchi = -1j*w0*chi
    ms = min(0.5/np.sqrt(k*k + m*m*4), 0.02)
    s1 = solve_ivp(rhs, [T0, -1e-12], [chi.real, chi.imag, dchi.real, dchi.imag], rtol=1e-9, atol=1e-12, max_step=ms)
    v = s1.y[:, -1].copy()
    am = a_fun(sg, -1e-9, q); apl = a_fun(sg, 1e-9, q)
    D = apl[1]/apl[0] - am[1]/am[0]                       # a'/a sicramasi
    v[2] += (1 - 6*xi)*D*v[0]; v[3] += (1 - 6*xi)*D*v[1]
    s2 = solve_ivp(rhs, [1e-12, T1], v, rtol=1e-9, atol=1e-12, max_step=ms)
    c = s2.y[0, -1] + 1j*s2.y[1, -1]; dc = s2.y[2, -1] + 1j*s2.y[3, -1]
    a1 = a_fun(sg, T1, q)[0]; w1 = np.sqrt(k*k + m*m*a1*a1)
    return abs(w1*c - 1j*dc)**2/(2*w1), w1

def dirac(k, m, sg, q):
    def H(tau):
        a = a_fun(sg, tau, q)[0]
        return np.array([[m*a, k], [k, -m*a]])
    def rhs(tau, v):
        z = v[:2] + 1j*v[2:]; dz = -1j*H(tau) @ z
        return np.concatenate([dz.real, dz.imag])
    ev, V = np.linalg.eigh(H(T0)); z0 = V[:, 1]               # pozitif frekans
    ms = min(0.5/np.sqrt(k*k + m*m*4), 0.02)
    sol = solve_ivp(rhs, [T0, T1], np.concatenate([z0.real, z0.imag]), rtol=1e-9, atol=1e-12, max_step=ms)
    z = sol.y[:2, -1] + 1j*sol.y[2:, -1]
    ev, V = np.linalg.eigh(H(T1))
    return abs(np.vdot(V[:, 0], z))**2, ev[1]

alanlar = {
    'minimal kutlesiz (xi=0, m=0)':        lambda k, sg, q: skaler(k, 0.0, 0.0, sg, q),
    'minimal kutleli (xi=0, m=2)':         lambda k, sg, q: skaler(k, 2.0, 0.0, sg, q),
    'konformal kutleli (xi=1/6, m=2)':     lambda k, sg, q: skaler(k, 2.0, 1/6, sg, q),
    'Higgs benzeri (xi=10, m=2)':          lambda k, sg, q: skaler(k, 2.0, 10.0, sg, q),
    'Dirac fermiyonu (m=2)':               lambda k, sg, q: dirac(k, 2.0, sg, q),
}
ks = np.geomspace(0.5, 60, 16)
OUT = {}
def ana():
  pass
for q in ((1.5, 2.5, 4.0) if __name__ == "__main__" else ()):
    on = ((q - 2)/(q + 2))**2
    print(f'\nq = {q}:  oncu mertebe ongoru N-/N+ = {on:.4f}')
    for ad, f in alanlar.items():
        R = {}
        for sg in (+1, -1):
            b2 = np.array([f(k, sg, q) for k in ks]); bb, ww = b2[:, 0], b2[:, 1]
            R[sg] = (np.trapezoid(ks**2*bb, ks), np.trapezoid(ks**2*bb*ww, ks))
        rn, re = R[-1][0]/R[+1][0], R[-1][1]/R[+1][1]
        OUT.setdefault(str(q), {})[ad] = dict(sayi=rn, enerji=re, ongoru=on)
        print(f'  {ad:34s} N-/N+ sayi = {rn:.4f}  enerji = {re:.4f}   {"+ kazanir" if re < 1 else "- KAZANIR"}')
if __name__ == '__main__': json.dump(OUT, open('b1_alanlar.json', 'w'), indent=1)
