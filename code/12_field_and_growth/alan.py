"""Kanonik skaler alan yeniden inşası / canonical scalar-field reconstruction of ghost-free log-periodic dark energy.
(dphi/dx)^2 = 3 M_P^2 (1+w) Omega_DE(x),  V = (1-w) rho_DE / 2.  Units: M_P = 1, rho in 3 M_P^2 H0^2.
delta > 0 smooths the cusps: w = -1 + eps sin^2(omega x + phi) + delta."""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); 
import veri_uyumu as V
from scipy.integrate import cumulative_trapezoid

def reconstruct(theta, delta=0.0, xmin=-np.log(1101), xmax=3.0, n=400001):
    h, omb, omc, eps, om, ph = theta
    Om = (omb + omc) / h**2; Or = V.OMG_R / h**2; Od = 1 - Om - Or
    x = np.linspace(xmin, xmax, n)
    w = -1 + eps * np.sin(om * x + ph)**2 + delta
    # rho_DE / rho_DE0 = exp(-3 int_0^x (1+w))
    I = cumulative_trapezoid(1 + w, x, initial=0); I -= np.interp(0.0, x, I)
    rde = Od * np.exp(-3 * I)
    E2 = Or * np.exp(-4 * x) + Om * np.exp(-3 * x) + rde
    Ode = rde / E2
    dphi = np.sqrt(np.maximum(3 * (1 + w) * Ode, 0))
    phi = cumulative_trapezoid(dphi, x, initial=0); phi -= np.interp(0.0, x, phi)
    Vp = 0.5 * (1 - w) * rde        # in units of 3 H0^2 M_P^2
    return x, phi, Vp, w, Ode

if __name__ == '__main__':
    TH = (0.6705, 0.02229, 0.1151, 0.115, 3.87, 2.544)
    for lab, th in [('fit', TH), ('eps0.6', (0.6705, 0.02229, 0.1151, 0.6, 1.0, 0.7))]:
        x, phi, Vp, w, Ode = reconstruct(th)
        i0 = np.argmin(abs(x)); iz2 = np.argmin(abs(x + np.log(3)))
        print(lab, 'field excursion z=1100->0: %.4f M_P, z=2->0: %.4f M_P, next 1 e-fold: %.4f' % (
            phi[i0] - phi[0], phi[i0] - phi[iz2], np.interp(1.0, x, phi)))
        # cusp check: slope jump at a w=-1 point after today
        eps, om, ph = th[3:]
        xs = (np.pi * np.arange(-10, 10) - ph) / om; xs = xs[(xs > 0.05) & (xs < 2.5)]
        if len(xs):
            xk = xs[0]; dx = 1e-3
            dV = np.gradient(Vp, x); dp = np.gradient(phi, x)
            sl = lambda xx: np.interp(xx, x, dV) / np.interp(xx, x, dp)
            H2 = np.interp(xk, x, Vp / (0.5 * (1 - w)) / Ode)    # E^2 (rho_DE/Ode)
            pred = np.sqrt(3 * eps * np.interp(xk, x, Ode)) * om * H2   # in units 3H0^2 M_P (dV/dphi with V in 3H0^2)
            print('   cusp at x=%.3f: V\'(-)=%.4f V\'(+)=%.4f, predicted |V\'|=%.4f (units 3 H0^2 M_P)' % (
                xk, sl(xk - dx), sl(xk + dx), pred / 3))
