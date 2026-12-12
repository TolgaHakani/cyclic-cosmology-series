# Iki braneli AdS5'te etkin Lambda: tam statik cozum (dS dilimleme), pertürbatif degil.
# Metrik: ds^2 = dy^2 + A(y)^2 ds^2_dS4(H),  A = H l sinh((y0-y)/l);  Einstein: A'^2 = A^2/l^2 + H^2 (sayisal sinanir)
# Birlesim: + brane (y=0): coth(y0/l) = s+ = sigma+/sigma_RS ; - brane (y=L): coth((y0-L)/l) = s- = -sigma-/sigma_RS
# Vakum enerjileri: sigma+ = sigma_RS + rho+,  sigma- = -sigma_RS + rho-   (rho^ = rho/sigma_RS)
import numpy as np, json
from scipy.optimize import brentq
l = 1.0
def cozum(rp, rm):
    sp, sm = 1 + rp, 1 - rm
    if sp <= 1: return None
    y0 = brentq(lambda y: 1/np.tanh(y/l) - sp, 1e-9, 200)          # + brane birlesimi (sayisal)
    H = 1/(l*np.sinh(y0/l))                                          # A(0)=1: bizim branemizdeki Hubble
    if sm <= sp: return dict(H=H, statik=False, L=None, w=None)      # statik cift yok
    d = brentq(lambda y: 1/np.tanh(y/l) - sm, 1e-12, y0)             # - brane birlesimi
    L = y0 - d; A = lambda y: H*l*np.sinh((y0-y)/l)
    ys = np.linspace(0, L, 7); Ap = -H*np.cosh((y0-ys)/l)
    einstein_hata = np.max(np.abs(Ap**2 - (A(ys)**2/l**2 + H**2)))
    return dict(H=H, statik=True, L=L, w=A(L), einstein_hata=einstein_hata)
print("1) H bizim branede: tam cozum vs kapali bicim  (H l)^2 = 2 rho+ + rho+^2  [= RS Friedmann: H^2 = (k^2/3) rho (1 + rho/2 sigma)]")
for rp in (1e-6, 1e-3, 0.1):
    for rm in (-2*rp, -10*rp, -0.5):
        r = cozum(rp, rm)
        print(f"   rho+={rp:.0e} rho-={rm:+.1e}: (Hl)^2={r['H']**2:.6e}  formul={2*rp+rp**2:.6e}  statik={r['statik']}  L={r['L'] if r['L'] is None else round(r['L'],4)}  w={r['w'] if r['w'] is None else round(r['w'],4)}  Einstein hatasi={r.get('einstein_hata',0):.1e}")
print("\n2) Ayna vakumunun etkisi: rho+ sabit (1e-3), rho- taranir")
for rm in (-0.5, -0.01, -0.002, -0.0011, -0.001, -0.0009, 0.0, 0.01):
    r = cozum(1e-3, rm)
    print(f"   rho-={rm:+.4f}: (Hl)^2={r['H']**2:.6e}  statik={r['statik']}  L={'-' if r['L'] is None else f'{r['L']:.4f}'}  w={'-' if r['w'] is None else f'{r['w']:.4f}'}")
print("\n3) Enerji paritesi rho- = -rho+ : s- = s+ -> L = 0 (braneler cakisir), H yine yalniz rho+'dan")
for rp in (1e-6, 1e-3, 0.1):
    r = cozum(rp, -rp*(1+1e-9)); print(f"   rho+={rp:.0e}: L={r['L']:.2e}, w={r['w']:.6f}, (Hl)^2={r['H']**2:.3e}")
