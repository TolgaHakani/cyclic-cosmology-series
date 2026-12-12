"""Paper 43 - Hawking points in the series' reciprocal gluing (Paper 22).

1. Causal radius of a spot from a point source on the crossover surface:
   theta_max = eta_dec / (eta_0 - eta_dec) (Planck 2018, radiation + Lambda);
   acoustic radius r_s / (eta_0 - eta_dec).
2. Identical aeons, comoving coordinates continuous: the previous aeon's final
   black holes have the comoving density of today's bound haloes (Sheth-Tormen
   at the asymptotic growth factor). Count on the last-scattering shell and
   overlap per spot.
3. Energy: a point carrying M a_w (comoving energy) gives delta = M a_w /
   (rho_r0 V_ball). Meissner-Penrose normalisation a_w ~ a_LS; bounds from
   Delta N_eff and from the Poisson sea (dT/T rms < few 1e-5).
4. Brightest point against the sea for weights ~ M^p, sea truncated at the
   heaviest halo present; significance against total noise (sea <= kappa CMB).
"""
import numpy as np
from scipy.integrate import quad, simpson

h, Om, Ob, ns, s8, Tcmb, Neff = 0.674, 0.315, 0.0493, 0.965, 0.811, 2.7255, 3.044
c = 299792.458; H0 = 100*h; DH = c/H0
Og = 2.469e-5/h**2; Or = Og*(1+0.2271*Neff); OL = 1-Om-Or
rho_c = 2.775e11*h**2; rho_m = Om*rho_c; rho_r = Or*rho_c
aLS = 1/1090.9


def eta(a1):
    return DH*quad(lambda a: 1/(a*a*np.sqrt(Or/a**4+Om/a**3+OL)), 0, a1, limit=200)[0]


def T_EH(k):
    th = Tcmb/2.7; omh2 = Om*h*h; obh2 = Ob*h*h; fb = Ob/Om
    s = 44.5*np.log(9.83/omh2)/np.sqrt(1+10*obh2**0.75)
    aG = 1-0.328*np.log(431*omh2)*fb+0.38*np.log(22.3*omh2)*fb**2
    G = Om*h*(aG+(1-aG)/(1+(0.43*k*s)**4)); q = (k/h)*th**2/G
    L = np.log(2*np.e+1.8*q); C = 14.2+731/(1+62.5*q)
    return L/(L+C*q*q)


def mass_function():
    k = np.logspace(-4, 2, 4000); P0 = k**ns*T_EH(k)**2
    def sig(R, P):
        x = k*R; W = 3*(np.sin(x)-x*np.cos(x))/x**3
        return np.sqrt(simpson(P*W*W*k*k/(2*np.pi**2), x=k))
    P = (s8/sig(8/h, P0))**2*P0
    Ha = lambda a: np.sqrt(Om/a**3+1-Om)
    D = lambda a: Ha(a)*quad(lambda x: 1/(x*Ha(x))**3, 0, a)[0]
    ginf = np.sqrt(1-Om)*quad(lambda x: 1/(x*Ha(x))**3, 0, np.inf)[0]/D(1.0)
    lnM = np.linspace(np.log(1e10), np.log(1e17), 300); M = np.exp(lnM)
    s = np.array([sig((3*m/(4*np.pi*rho_m))**(1/3), P) for m in M])*ginf
    nu = 1.686/s; a_, p_, A_ = 0.707, 0.3, 0.3222
    f = A_*np.sqrt(2*a_/np.pi)*(1+(a_*nu*nu)**(-p_))*nu*np.exp(-a_*nu*nu/2)
    dn = rho_m/M*f*np.abs(np.gradient(np.log(s), lnM))
    return lnM, M, dn, ginf


if __name__ == "__main__":
    ed, e0 = eta(aLS), eta(1.0); D_ = e0-ed
    cs = lambda a: 1/np.sqrt(3*(1+3*Ob*a/(4*Og)))
    rs = DH*quad(lambda a: cs(a)/(a*a*np.sqrt(Or/a**4+Om/a**3+OL)), 0, aLS, limit=200)[0]
    print(f"1. eta_dec={ed:.1f} Mpc, D_LS={D_:.0f} Mpc: theta_max={ed/D_:.4f} rad, acoustic {rs/D_:.4f} rad,"
          f" matter-only estimate sqrt(a_LS)={np.sqrt(aLS):.4f} rad")
    lnM, M, dn, ginf = mass_function()
    ncum = np.array([simpson(dn[i:], x=lnM[i:]) for i in range(len(M))])
    Vb = 4/3*np.pi*ed**3; Vsh = 4*np.pi*D_**2*2*ed
    print(f"2. growth D_inf/D_0={ginf:.3f}")
    for Mc in (1e12, 1e14):
        sel = M >= Mc; n = simpson(dn[sel], x=lnM[sel]); rhoB = simpson(dn[sel]*M[sel], x=lnM[sel])
        E2 = simpson(dn[sel]*M[sel]**2, x=lnM[sel])
        eps = rhoB*aLS/rho_r; sea = np.sqrt(Vb*E2)*aLS/(rho_r*Vb)/4
        print(f"   haloes >{Mc:.0e}: n={n:.1e}/Mpc3, on shell {n*Vsh:.1e}, overlap/spot {n*Vb:.0f};"
              f" Meissner-Penrose weight: energy/CMB={eps:.2f}, sea dT/T={sea:.1e}")
    print(f"   one 1e15 Msun spot at a_w=a_LS: dT/T={1e15*aLS/(rho_r*Vb)/4:.1e}")
    m = M/1e14
    print("4. brightest point / sea and significance (truncated sea)")
    for Rb, lab in [(ed, "light cone"), (rs, "acoustic")]:
        Vb_ = 4/3*np.pi*Rb**3; Vs_ = 4*np.pi*D_**2*Rb
        Mmax = np.interp(1.0, (ncum*Vs_)[::-1], m[::-1]); sel = m <= Mmax
        thr = np.sqrt(2*np.log(4/(Rb/D_)**2))
        row = []
        for p in (1, 2, 3, 4):
            R = Mmax**p/np.sqrt(Vb_*simpson(dn[sel]*m[sel]**(2*p), x=lnM[sel]))
            row.append(f"p={p}: {R:.1f} ({R*0.1/np.sqrt(1.01):.2f}-{R*0.2/np.sqrt(1.04):.2f} sigma)")
        print(f"   {lab} (threshold {thr:.2f} sigma, M_max={Mmax*1e14:.1e}): " + "; ".join(row))
