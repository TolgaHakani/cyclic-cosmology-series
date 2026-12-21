"""Makale 94. Kapalı dış uzayın bağlı skaler kiplerinde dönem matrisi.

Çalıştırma: python -B hizlitarama.py
Hesap yalnız indirgenmiş 4B doğrusal sistem içindir. Her dalda arka plan
yeniden ayarlanır. Çıktıda R, doğal dördüncü derece katsayısına EK terimdir.
0i kısıtını dinamik olarak evrilt, başlangıç ve sonda 00 kısıtını kullan.
Birleşik denetim için birlesik.fl 00 kısıtını her adımda cebirsel çözer.
"""
import os
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
import csv
import numpy as np
from scipy.integrate import solve_ivp
import birlesik as b

THRESHOLD = 1e-7
TOL = 1e-11
BETA = 1/32
ELL_MAX = 5000
CASES = [(10., 0.), (10., .105), (800., 0.)]


def block(par, ell, beta=BETA, tol=TOL):
    T, bg4, K = par
    k = ell * (ell + 2) * K
    ct = 24 * beta
    # Each column is scaled by an amplitude or frequency; undo on output.
    scale = np.stack([np.full(k.size, b.Amp), b.Amp * np.sqrt(k + b.lam),
                      np.ones(k.size), np.sqrt(k)])
    start = np.zeros((5, 4, k.size))
    start[np.arange(4), np.arange(4)] = scale

    def driver(t, arr, constraint=False):
        a,H,q,v,V,r,D,Dp,j = bg4(t)
        Q,Y,S,B,P = arr.reshape(5,4,-1)
        f = k / a**2
        shear = 2 * ct * r / (3 * f)
        Z = (v*Q + r*B/(3*f)) / 2
        if constraint:
            return (-v*Y-D*Q+(r/3-v*v*shear)*S-6*H*Z)/(2*(k-3*K)/a**2+r-v*v)
        Phi = P - shear*S
        Pt = Z - H*Phi
        Ft = Pt - shear*(B+(H+j*v)*S)
        Yt = -3*H*Y-(f+Dp)*Q+v*(Ft+3*Pt)-2*Phi*D-j*r*(P-S/3)
        Bt = -(4*H+j*v)*B + f*(Phi-2*P+j*Q) + (2*k/3-4*ct*(k-3*K)/3)*S/a**2
        return np.stack([Y,Yt,B,Bt,Pt]).ravel()

    start[-1] = driver(0.,start,True)
    sol = solve_ivp(driver, (0,T), start.ravel(), method="DOP853", rtol=tol,
                    atol=tol*2e-6, t_eval=[T])
    if not sol.success:
        raise RuntimeError(sol.message)
    end = sol.y[:, -1].reshape(5,4,-1)
    err = np.max(np.abs(end[-1] - driver(T,end,True)),axis=0)
    mat = (end[:4]/scale[:,None,:]).transpose(2,0,1)
    multipliers = np.linalg.eigvals(mat)
    return np.max(np.abs(multipliers),axis=1), np.abs(np.linalg.det(mat)-1), err


def write(name, header, rows):
    with open(name+".csv", "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(header.split())
        writer.writerows(rows)


def main():
    full, checks, summary = [], [], []
    ell = np.arange(2, ELL_MAX+1)
    for kr, extra in CASES:
        par = b.shoot(b.bb,b.cc+extra*b.lam/b.Amp**2,kr=kr,detail=False)
        T, bg4, K = par
        sampled = [block(par,L) for L in np.array_split(ell, 5)]
        growth, det, mismatch = (np.concatenate(x) for x in zip(*sampled))
        unstable = growth > 1 + THRESHOLD
        modes = ell[unstable]
        print("K/mu", kr, "Radd", extra, "T", T, "unstable", modes,
              "maximum", growth.max(), "det",det.max(),"00",mismatch.max(),flush=True)
        for i, l in enumerate(ell):
            full.append([kr,extra,l,growth[i],int(unstable[i]),det[i],mismatch[i]])
        # Test every growing mode; include stable neighbors and a high mode.
        subset = np.union1d(modes,[2,3,20,21,59,60,531,1091,ELL_MAX])
        differences = []
        for l in subset:
            g = growth[l-2]
            alt, _ = b.fl(par,int(l),beta=BETA,indep=False,tol=2e-12)
            differences.append(abs(g-alt))
            checks.append([kr,extra,l,g,alt,abs(g-alt),int(g>1+THRESHOLD)])
            if (alt > 1 + THRESHOLD) != (g > 1 + THRESHOLD):
                raise ArithmeticError(("classification",kr,extra,l,g,alt))
        summary.append([kr,extra,BETA,T,len(ell),THRESHOLD,len(modes),
                        int(ell[np.argmax(growth)]) if len(modes) else "",
                        growth.max(),det.max(),mismatch.max(),len(subset),max(differences)])
        print("crosschecked",len(subset),"max difference",max(differences),flush=True)
    write("hizlitara", "K_over_mu Radd ell max_abs_lambda growth abs_det_minus_1 max_abs_00_endpoint",full)
    write("hizlitara_kontrol","K_over_mu Radd ell lambda_0i lambda_00 diff growth",checks)
    write("hizlitara_ozet","K_over_mu Radd beta T count threshold growing peak_ell max_abs_lambda max_det_error max_00_endpoint n_checked max_lambda_diff",summary)


if __name__ == "__main__":
    main()

