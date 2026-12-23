"""python3 -B momentum.py /path/to/H96_Dokuzuncu_Hesap
Requires NumPy, SciPy and g++. Read-only IX input. No evolution.
G(n,d_ell), T(n,d_ell) are coordinate components. A positive physical
energy flux in the direction of increasing ell is -T(n,e^{-u}d_ell).
Stress tensors are in units of M6^4. The weights are the reference
W^2 R d ell weights used by the effective model, not the moving volume.
"""
from pathlib import Path
import csv
import shutil
import subprocess
import sys
import tempfile

ix = Path(sys.argv[1]).resolve()
out = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
tmp = tempfile.TemporaryDirectory(dir=out)
base = Path(tmp.name)
for name in ("h96_inner", "h96_flow", "h96b_cycle", "h96d_balance"):
    (base/name).mkdir()
    for src in (ix/name).glob("*.py"):
        shutil.copyfile(src, base/name/src.name)
ref = "h96b_cycle/family_12_120.csv"
shutil.copyfile(ix/ref, base/ref)
subprocess.run(["g++", "-O3", "-std=c++17", "-fPIC", "-shared",
                ix/"h96_flow/force.cpp", "-o", base/"h96_flow/force.so"], check=True)
sys.path.insert(0, str(base/"h96d_balance"))
from balance import Ground, np
from ellipsoid import geom

def evaluate(m, q, v, H):
    # Columns are timestamps. Primes use the fixed reference arc length.
    p, dp, _, u, _, _, dnu, _, X, dX = m.H @ q.T
    pt, dpt, _, ut, _, nut, dnut, _, Xt, _ = m.H @ v.T
    J, Jchi = m.L[:, None], m.Lchi[:, None]
    f = np.arccos(m.z)[:, None] + X/J
    df = (1 + dX - X*Jchi/J**2)/J
    ft = Xt/J
    target = geom(np.cos(f), 8., .2)
    Ff, Jf = target[4], target[7]
    lapse = m.W[:, None]*np.exp(p)
    alpha, d = m.A[:, None] + dp, m.D[:, None] + dnu

    # Positive extrinsic curvature convention k=(1/2) Lie_n h.
    kx, ku, ka = (H+pt)/lapse, ut/lapse, nut/lapse
    dkx, dka = dpt/lapse-alpha*kx, dnut/lapse-alpha*ka
    Gnl = -3*dkx-dka+3*alpha*(ku-kx)+d*(ku-ka)
    sigma = Ff*Jf**2*df*ft
    residual = lapse*Gnl - sigma
    # Cross-check with the expanded equation and the exact linear
    # momentum identity for the original profiles at Q=0.
    expanded = -3*dpt-dnut+(3*ut+nut)*alpha+(ut-nut)*d-sigma
    reduced = (3*ut+nut)*dp+(ut-nut)*dnu + m.F[:, None]*Xt - sigma
    err = np.maximum(np.max(abs(residual-expanded), axis=0),
                     np.max(abs(residual-reduced), axis=0))
    assert err.max() < 2.e-13 and np.min(df)>0
    physical = -np.exp(-u)*residual/lapse
    return residual, sigma, physical, err

def measure(tag, degree, nodes):
    b = Ground(s=.5, k=32, N=degree, n=nodes)
    m = b.f.m
    with np.load(ix/"h96f_32"/"audit"/(tag+".npz"), allow_pickle=False) as z:
        Y, t = z["Y24"], z["t"][::384]
        expected = z["S"][::384]*z["N0"]
    assert Y.shape == (51,66)
    np.testing.assert_allclose(t, 24*np.arange(51), atol=1.e-8, rtol=0)
    Ncheck = np.linalg.norm(np.c_[Y[:,:33]@b.inv.T*b.w, Y[:,33:]@b.inv.T],axis=1)
    np.testing.assert_allclose(Ncheck, expected, rtol=1.e-8, atol=1.e-13)
    assert abs(Y[0,34:]).max()<1.e-15 and np.linalg.norm(Y[0,1:33]-b.project(.004)[1][1:33])<1.e-8
    Q, v, H = Y[:,1:33]+b.q, Y[:,34:], Y[:,33]
    A, B, Jflux, err = evaluate(m, Q, v, H)
    # Algebraic controls only. These test profiles need not solve Friedmann.
    zero_v = np.max(abs(evaluate(m, Q, 0*v, H)[0]),axis=0)
    zero_Q = np.max(abs(evaluate(m, 0*Q, v, H)[0]),axis=0)
    assert max(zero_v.max(),zero_Q.max()) < 2.e-13
    raw_CF = np.array([b.constraint(y) for y in Y])
    assert np.max(abs(raw_CF))/(3*b.kap)<1.e-9
    rms = lambda a: np.sqrt(m.w @ (a*a))
    a, b_sig, j = rms(A), rms(B), rms(Jflux)
    rows = [dict(run=tag,degree=degree,nodes=nodes,tau=24*i,
                 abs_CF_over_3kap=abs(raw_CF[i])/(3*b.kap),
                 rms_NCM=a[i],rms_sigma=b_sig[i],max_abs_NCM=max(abs(A[:,i])),
                 rms_required_orthonormal_flux=j[i],max_abs_required_orthonormal_flux=max(abs(Jflux[:,i])),
                 identity_abs_error=err[i],zero_v_abs_error=zero_v[i],zero_Q_abs_error=zero_Q[i])
            for i in range(len(t))]
    i = a.argmax()
    summary = dict(run=tag,degree=degree,nodes=nodes,count=len(t),peak_tau=24*i,
                   peak_rms_NCM=a[i],peak_sample_ratio=a[i]/b_sig[i],
                   global_rms_ratio=np.linalg.norm(a)/np.linalg.norm(b_sig),
                   peak_sample_rms_orthonormal_flux=j[i],
                   peak_sample_abs_CF_over_3kap=abs(raw_CF[i])/(3*b.kap),
                   max_identity_error=max(err),max_zero_v_error=max(zero_v),max_zero_Q_error=max(zero_Q))
    print(summary, flush=True)
    return rows, summary

records, summaries = [], []
for arg in [("k32",150,384),("k32fine",196,512)]:
    rows, summary = measure(*arg)
    records.extend(rows)
    summaries.append(summary)
for filename, rows in [("momentum.csv",records),("momentum_summary.csv",summaries)]:
    with (out/filename).open("w",newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
tmp.cleanup()
