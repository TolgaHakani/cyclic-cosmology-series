"""Conditional intersample radius bound for paper 96. Reuses states, no time integration.
Run: python enclosure.py /path/to/H96_Dokuzuncu_Hesap [output_directory]
Compile force.so as specified by IX first. Uses Python 3, NumPy and SciPy.
All quantities use physical t, except reported tau and scaled endpoint errors.
The endpoint boxes and lower bounds on b and G are hypotheses, not verified bounds.
Floating-point evaluation is not outward rounded. No claim of solution existence
with arbitrary prescribed endpoints, or of exact inclusion of any numerical orbit.
"""
from pathlib import Path
import csv
import os
import sys

sys.dont_write_bytecode = True
for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[key] = '1'
import numpy as np
from scipy.optimize import minimize_scalar

B_MIN = -1.0
MU = 0.9
R_STAR = 0.25
UPDATES = 3
ERRORS = (0., 1.e-7, 1.e-6, 1.e-5, 1.e-4)


def average(v):
    return (v[:-1]+v[1:])/2


def save(dest, rows):
    with dest.open('w', encoding='utf8', newline='') as fp:
        writer = csv.DictWriter(fp, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def check(condition, message):
    if not np.all(condition):
        raise ValueError(message)


def metric_and_source(model, y, tau, z, peak_s):
    """Diagnostic only. Evaluate G and the independent source expressions at all nodes."""
    eig = np.empty(len(y))
    source = np.empty(len(y))
    asym = 0.
    area, slope, cf = np.empty((3,len(y)))
    for j, state in enumerate(y):
        props = model.props(state)
        G, r, p = props[3], props[7], props[9]
        asym = max(asym, np.max(abs(G-G.T)))
        eig[j] = np.linalg.eigvalsh((G+G.T)/2)[0]
        source[j] = p-r/6
        area[j], slope[j] = props[4]/model.area, props[5]
        cf[j] = abs(3*(props[10]**2+p)-props[0]-props[6]/2-r-props[8])/(3*model.kap)
    np.testing.assert_allclose(source, model.kap*(np.exp(-2*y[:,0])-np.exp(z)), atol=1.e-16, rtol=1.e-10)
    j0 = eig.argmin()
    G0 = model.props(y[j0])[3]
    eigenvalues, vectors = np.linalg.eigh((G0+G0.T)/2)
    np.testing.assert_allclose(G0@vectors[:,0], eig[j0]*vectors[:,0], atol=5.e-13, rtol=0)
    check(asym < 1.e-12 and eig.min() > MU and y[:, 0].min() > B_MIN, 'Sample diagnostics')
    sub = np.unique(np.r_[np.arange(0,len(y),16),np.linalg.norm(y[:,:33],axis=1).argmax(),peak_s])
    return dict(n=len(y),n_subset=len(sub),min_G_subset=eig[sub].min(),
                min_area=area.min(),max_area=area.max(), min_slope=slope.min(), max_CF_over_3kappa=cf.max(), min_b=y[:,0].min(), tau_min_b=tau[y[:,0].argmin()],
                min_G_eigenvalue=eig.min(), tau_min_G=tau[j0], max_G_asymmetry=asym,
                T_plus=model.T, kappa=model.kap, norm_g=np.linalg.norm(model.g)), source


def check_maximum(R, e, B2, upper):
    """Independent scalar maximization on the tightest and the largest bounds."""
    indices = np.unique(np.r_[np.argsort(abs(upper-R_STAR))[:16], np.argmax(upper),
                              np.arange(0, len(upper), 512)])
    errors = []
    for j in indices:
        def negative(u):
            return -((1-u)*R[j]+u*R[j+1]+e+np.sqrt(u*(1-u)*B2[j]))
        fit = minimize_scalar(negative, bounds=(0., 1.), method='bounded', options={'xatol': 1e-14})
        check(fit.success, 'Scalar optimization failed')
        errors.append(abs(upper[j]+fit.fun))
    check(max(errors)<1.e-10, 'Closed-form extremizer mismatch')
    return max(errors)


def compute(model, y, tau, z, source):
    x, H = y[:, :33], y[:, 33]
    R = np.linalg.norm(x, axis=1)
    dX = np.linalg.norm(np.diff(x, axis=0),axis=1)
    maxR = np.maximum(R[:-1], R[1:])
    maxF = np.maximum(source[:-1], source[1:])
    ab = average(x[:, 0])
    az = average(z)
    cg = np.hypot(1., np.linalg.norm(model.g))
    h = model.T/16
    rows, unresolved = [], []
    for e in ERRORS:
        # ||true x_j - stored x_j|| <= e, T_plus |true H_j - stored H_j| <= e.
        eH = e/model.T
        C = np.full(len(dX), model.kap*np.exp(-2*B_MIN))
        for n in range(UPDATES+1):
            M = np.maximum(H[:-1], -H[1:])+eH+h*np.maximum(C, 0.)
            L2 = h*(h*M**2+2*(h*C-np.diff(H)+2*eH)/MU)
            D = np.maximum(0.,dX-2*e)
            B2 = L2-D**2
            check((M>=0)&(B2>=0)&(C+1.e-14>=maxF), 'Inconsistent endpoint inequalities')
            upper = average(R)+e+np.sqrt(np.diff(R)**2+B2)/2
            check(upper+1.e-14>=maxR, 'Bound below a recorded endpoint')
            # Also check the exact analytic maximizing fraction on every interval.
            u = (1+np.diff(R)/np.sqrt(np.diff(R)**2+B2))/2
            at_peak = (1-u)*R[:-1]+u*R[1:]+e+np.sqrt(u*(1-u)*B2)
            np.testing.assert_allclose(upper, at_peak, atol=2.e-15, rtol=0)
            if n:
                check(upper<=prev+1.e-14, 'Increasing after a tightening step')
            prev = upper
            opt_error = check_maximum(R, e, B2, upper) if n==UPDATES else ''
            rows.append(dict(endpoint_epsilon=e, b_floor=B_MIN, metric_floor=MU, updates=n,
                             intervals=len(C), max_radius_bound=upper.max(),
                             tau_left_largest=tau[upper.argmax()], above_or_equal_025=int(sum(upper>=R_STAR)),
                             recorded_endpoint_ge025=int(sum(maxR>=R_STAR)),
                             inside_both_recorded_but_unresolved=int(sum((maxR<R_STAR)&(upper>=R_STAR))),
                             excluded=int(sum(upper<R_STAR)), min_L2_minus_D2=B2.min(),
                             max_scalar_check_error=opt_error))
            if n==UPDATES and e in (0.,1.e-6):
                for j in np.flatnonzero((maxR<R_STAR)&(upper>=R_STAR)):
                    unresolved.append(dict(endpoint_epsilon=e,j=j,tau_left=tau[j],tau_right=tau[j+1],
                                           R_left=R[j],R_right=R[j+1],conditional_upper=upper[j]))
            # The updated C may be negative. Only M uses its positive part.
            C = np.minimum(C, model.kap*(np.exp(-2*ab+2*e+h*M)-
                           np.exp(az-cg*(e+np.sqrt(L2)/2))))
    return rows, unresolved


def main():
    ix = Path(sys.argv[1]).resolve()
    dest = Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).resolve().parent
    sys.path.insert(0, str(ix/'h96e_motion'))
    from calc import Ground
    model = Ground(s=.5, k=32, N=150, n=384)
    base = ix/'h96f_32'
    with np.load(base/'results/k32.npz', allow_pickle=False) as archive:
        y, tau = archive['Y'], archive['t']
    np.testing.assert_allclose(tau, np.arange(19201)/16, atol=1e-10, rtol=0)
    check(y.shape==(19201,66), 'Unexpected state dimensions')
    with np.load(base/'audit/k32.npz', allow_pickle=False) as audit:
        np.testing.assert_allclose(np.linalg.norm(y[:,:33],axis=1),audit['R'],rtol=1e-12)
        np.testing.assert_allclose(2*model.T*np.sum(y[:,:33]*y[:,33:],axis=1),audit['dR2'],atol=1e-12)
        np.testing.assert_allclose(model.w,audit['w'],rtol=1e-8)
        peak_s = audit['S'].argmax()
    z = y[:,1:33]@model.g-y[:,0]
    diagnostics, source = metric_and_source(model, y, tau, z, peak_s)
    with (base/'summary.csv').open() as fp:
        [row] = [r for r in csv.DictReader(fp) if r['name']=='k32']
    np.testing.assert_allclose(diagnostics['min_G_subset'],float(row['min_G']),rtol=1.e-9)
    print(diagnostics,flush=True)
    rows, unresolved = compute(model, y, tau, z, source)
    dest.mkdir(exist_ok=True, parents=True)
    save(dest/'sampled_metric.csv',[diagnostics])
    save(dest/'enclosure.csv',rows)
    save(dest/'enclosure_unresolved.csv',unresolved)
    for row in rows:
        if row['updates']==UPDATES:
            print(row['endpoint_epsilon'],row['max_radius_bound'],row['above_or_equal_025'])


if __name__=='__main__':
    main()
