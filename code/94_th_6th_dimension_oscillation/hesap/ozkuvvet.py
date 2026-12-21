"""Single-mode self-restoring force in the restricted Einstein–sigma action.

Run python ozkuvvet.py beside dinamik.py. Units b=c=M6=1. The local
continuation of the linear modes uses exponentiated diagonal metric fields
and f=chi+xi*Q. There is no elastic source, dynamical external scale or
nonlinear lapse/shift completion here. A stationary point of this action
is not asserted to solve the full six-dimensional equations.
"""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import csv
from pathlib import Path

import numpy as np
from numpy import pi, sqrt, exp, cos
from numpy.polynomial.polynomial import polyval, polydiv
from scipy.optimize import brentq
from scipy.special import roots_legendre

from dinamik import bg, mode, solve

HERE = Path(__file__).resolve().parent
ALPHA = 0.001


def write(name, rows):
    with (HERE / ("oz" + name + ".csv")).open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


class Projection:
    def __init__(self, N=34, n=128, delta=.025, eps=.2):
        self.N, self.n, self.d, self.ep = N, n, delta, eps
        self.eigen, self.vec = solve(N, delta, eps)
        assert abs(self.eigen[0].imag) < 1e-10
        self.z, weights = roots_legendre(n)
        h, R, W, A, D, F, _, Fp, K = bg(self.z, delta, eps)
        self.R, self.W, self.A, self.D, self.F, self.Fp, self.K = R, W, A, D, F, Fp, K
        weight = weights*R*W**2/h
        self.w = weight/weight.sum()
        # Light mode Q: sampled maximum absolute log-metric profile = 1.
        # Positive Q lengthens the meridian near the reference geometry.
        mesh = np.linspace(-1+1e-11, 1-1e-11, 1001)[:, None]
        x = self.vec[:, 0].real
        f = mode(mesh, N, delta, eps, x)
        x = x*np.sign(f[3].mean()) / max(np.max(abs(f[k])) for k in (0, 3, 5))
        self.H = self.profile(x)
        self.K0 = self.norm2(self.H)

    def profile(self, x):
        return np.array(mode(self.z[:, None], self.N, self.d, self.ep, x))

    def norm2(self, H):
        p, _, _, u, _, v, _, _, xi, _ = H
        return self.w @ (4*p*p + (u-v)**2/2 + self.F*xi**2)

    def potential(self, H):
        """Return restricted static potential and displaced target F.

        H contains the total displacements, including the amplitude.
        a,b,c are logarithmic derivatives of the warp, meridional and
        azimuthal factors. C''/C avoids the pole cancellation in c'+c².
        """
        p, p1, p2, u, u1, v, v1, v2, xi, xp = H
        f = np.arccos(self.z) + xi
        _, r, _, _, _, ff, vf, _, _ = bg(cos(f), self.d, self.ep)
        a = self.A+p1
        ap = self.A*(self.D-self.A)+p2
        b, c = u1, self.D+v1
        Cpp_over_C = -self.K + 2*self.D*v1 + v1**2 + v2
        half_R6 = exp(-2*u)*(-Cpp_over_C+b*c-4*(ap+(c-b)*a)-10*a*a)
        sigma = ff/2*(exp(-2*u)*(1+xp)**2 + exp(-2*v)*(r/self.R)**2) + vf
        return self.w @ (self.W**2*exp(2*p)*(sigma-half_R6)), ff

    def action(self, Q):
        U, ff = self.potential(Q*self.H)
        xi = self.H[8]
        G = self.K0 + self.w @ ((ff-self.F)*xi**2)
        return U, G

    def series(self, radius=.033, samples=60, degree=4):
        """Taylor coefficients (not derivatives), by Cauchy quadrature."""
        theta = 2*pi*np.arange(samples)/samples
        vals = [self.action(z) for z in radius*exp(1j*theta)]
        fft = np.fft.fft(vals, axis=0).real[:degree+1].T
        return fft / samples / radius**np.arange(degree+1)

    def coefficients(self):
        U, G = self.series()
        # q(Q)=integral sqrt(G) dQ = sqrt(G0)*(Q+c1 Q²+c2 Q³+...).
        c1 = G[1]/(4*G[0])
        c2 = G[2]/(6*G[0])-G[1]**2/(24*G[0]**2)
        m2 = 2*U[2]/G[0]
        g3 = 3*(U[3]-2*c1*U[2])/G[0]**1.5
        g4 = 4*(U[4]-3*c1*U[3]+(5*c1**2-2*c2)*U[2])/G[0]**2
        A2 = G[0]*ALPHA**2
        shift = (3*g4/(8*m2)-5*(g3/m2)**2/12)*A2
        err = abs(m2-self.eigen[0].real)
        assert max(abs(U[0]), abs(U[1]), err) < 1e-8
        return dict(N=self.N, n=self.n, delta=self.d, eps=self.ep, alpha=ALPHA,
                    K0=G[0], U0=U[0], U1=U[1], m2=m2, err_m2=err,
                    g3=g3, g4=g4, R=g4*A2/m2, leading_shift=shift)

    def returns(self, alpha, degree=15, radius=.049, ntheta=64):
        """Zero crossing with Qdot=alpha*m. Factor both roots of E-U."""
        U, G = self.series(radius, 64, degree)
        U[:2] = 0  # exact background and stationarity, after checking both
        E = U[2]*alpha**2
        def residual(q):
            return polyval(q, U)-E
        x = brentq(residual, -2*alpha, 0, xtol=1e-18)
        y = brentq(residual, 0, 2*alpha, xtol=1e-18)
        P = -U.copy()
        P[0] += E
        B, rem = polydiv(P, [-x*y, x+y, -1.])
        t, w = roots_legendre(ntheta)
        q = (x+y)/2+(y-x)/2*cos((t+1)*pi/2)
        assert np.min(polyval(q, B)) > 0
        T = pi*(w @ sqrt(polyval(q, G)/(2*polyval(q, B))))
        T0 = 2*pi/sqrt(2*U[2]/G[0])
        return dict(N=self.N, n=self.n, degree=degree, radius=radius,
                    ntheta=ntheta, alpha=alpha, energy=E, Qminus=x, Qplus=y,
                    T=T, T0=T0, shift=T0/T-1, max_rem=max(abs(rem)))

    def heavy(self, count):
        """Driven heavy response at zero and twice the light frequency.

        With orthonormal linear modes C=U_,00i and L=G_00,i=G_0i,0.
        No freely oscillating heavy components are included. Each term
        is invariant under a reversal of the heavy eigenvector sign.
        """
        theta = 2*pi*np.arange(12)/12
        circle = .022*exp(1j*theta)
        def cubic(H):
            return np.real(np.mean([self.potential(H*z)[0]/z**3 for z in circle]))
        X = self.H/sqrt(self.K0)
        m2 = self.eigen[0].real
        shift0 = self.coefficients()["leading_shift"]
        total = 0.
        rows = []
        for i in range(1, count+1):
            Y = self.profile(self.vec[:, i].real)
            Y /= sqrt(self.norm2(Y))
            M2 = self.eigen[i].real
            assert M2 > 4*m2 and abs(self.eigen[i].imag) < 1e-9
            C = cubic(X+Y)-cubic(X-Y)-2*cubic(Y)
            L = self.w @ (self.Fp*X[8]**2*Y[8])
            shift = -self.K0*ALPHA**2*((C-m2*L)**2/(8*m2*M2)
                                      +(C-3*m2*L)**2/(16*m2*(M2-4*m2)))
            total += shift
            rows.append(dict(N=self.N, n=self.n, alpha=ALPHA, i=i,
                             M2=M2, abs_C=abs(C), abs_L=abs(L), CL=C*L,
                             shift_i=shift, shift_heavy=total, shift_all=shift0+total))
        return rows


def scan():
    # Each pair defines its own F, V and target metric. A grid test only.
    mesh = np.linspace(-.999999999, .999999999, 1501)
    rows = []
    for d in [-.08, -.05, -.025, -.01, 0, .025, .05, .08, .10, .12, .14]:
        for ep in [.02, .05, .1, .15, .2, .225, .25, .275, .3, .325, .35, .375, .4]:
            fmin = min(bg(mesh, d, ep)[5])
            if fmin < .02:
                continue
            rows.append(dict(**Projection(22, 128, d, ep).coefficients(), Fmin_grid=fmin))
    return rows


def main():
    ref = Projection()
    print(ref.coefficients())
    write("yakinsama", [Projection(N).coefficients() for N in (18, 26, 34, 40)])
    returns = [ref.returns(a, degree, radius, nt)
               for a in (.01, .002, .001, .0005, .00025, .000125)
               for degree, radius, nt in [(11, .04, 40), (15, .049, 64)]]
    write("donus", returns)
    heavy = Projection(30, 128).heavy(15) + Projection(38, 200).heavy(25)
    write("agir", heavy)
    print(heavy[-1])
    rows = scan()
    write("tarama", rows)
    extrema = []
    for key in ("R", "leading_shift"):
        for op in (min, max):
            r = op(rows, key=lambda row: row[key])
            print(key, op.__name__, r[key])
            high = Projection(42, 128, r["delta"], r["eps"]).coefficients()
            extrema.append(dict(field=key, bound=op.__name__, **high))
    write("uclar", extrema)
    print("Models:", len(rows))


if __name__ == "__main__":
    main()

