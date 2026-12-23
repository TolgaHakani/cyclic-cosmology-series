"""python3 -B scale.py /path/to/H96_Dokuzuncu_Hesap
NumPy, SciPy, g++. Read-only IX input. Keep H and all configurations
fixed on each slice. Correct scalar velocity for zero added meridional
flux, then scale metric and corrected scalar rates together. No evolution.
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

def scale(tag, degree, nodes):
    b = Ground(s=.5, k=32, N=degree, n=nodes)
    m = b.f.m
    with np.load(ix/"h96f_32"/"audit"/(tag+".npz"), allow_pickle=False) as z:
        Y, t = z["Y24"], z["t"][::384]
    assert Y.shape == (51,66)
    np.testing.assert_allclose(t, 24*np.arange(51), atol=1.e-8, rtol=0)
    assert np.max(abs(Y[0]-b.project(.004)[1])) < 1.e-8
    Q, v, H = Y[:,1:33]+b.q, Y[:,34:], Y[:,33]
    p, dp, _, u, _, _, dnu, _, X, dX = m.H @ Q.T
    pt, dpt, _, ut, _, nut, dnut, _, Xt, _ = m.H @ v.T
    J, Jchi = m.L[:, None], m.Lchi[:, None]
    f = np.arccos(m.z)[:, None] + X/J
    df = (1 + dX - X*Jchi/J**2)/J
    ft = Xt/J
    target = geom(np.cos(f),8.,.2)
    B = target[4]*target[7]**2
    A = B*df
    alpha, d = m.A[:,None]+dp, m.D[:,None]+dnu
    lapse = m.W[:,None]*np.exp(p)
    assert A.min()>0 and B.min()>0 and df.min()>0
    # Zero additional meridional flux. All geometric and spatial data fixed.
    geom_rhs = -3*dpt-dnut+(3*ut+nut)*alpha+(ut-nut)*d
    original = geom_rhs-A*ft
    df_t = original/A
    repaired = ft+df_t
    CF = np.array([b.constraint(y) for y in Y])
    Jv = np.array([b.props(y)[6] for y in Y])
    DE = m.w @ (B*df_t*(ft+.5*df_t))
    Hnew2 = H**2 + (DE-CF)/3
    numerator = Jv + 2*CF
    denominator = Jv + 2*DE
    assert np.max(abs(v[0]))==0 and abs(CF[0])<1.e-14
    # Direct kinetic integral and the reference bilinear correction I-G(0).
    profiles = m.H
    P, S, X0 = profiles[0], .5*(profiles[3]-profiles[5]), profiles[8]
    G0 = 4*P.T@(m.w[:,None]*P) + 2*S.T@(m.w[:,None]*S) + X0.T@((m.w*m.F)[:,None]*X0)
    corr = np.eye(32)-G0
    def kinetic(pt0, st0, ft0, B0):
        return m.w @ (4*pt0**2 + 2*st0**2 + B0*ft0**2)
    rows = []
    for i in range(1,len(t)):
        row = dict(run=tag,degree=degree,nodes=nodes,tau=24*i,H=H[i],CF=CF[i],
                   Jv=Jv[i],delta_E=DE[i],Hnew2=Hnew2[i],numerator=numerator[i],
                   denominator=denominator[i],possible=int(denominator[i]>0 and numerator[i]>=0),
                   scale="",rel_metric_rate_change="",rel_scalar_rate_change="",
                   rel_total_rate_change="",rms_NCM="",max_abs_CM="",max_abs_NCM="",
                   scaled_CF="",abs_CF_over_3kap="",kinetic_check="")
        rows.append(row)
        if not row["possible"]:
            continue
        s = np.sqrt(numerator[i]/denominator[i])
        # Reconstruct, rather than implicitly cancel, the two updated equations.
        vv, ftd = s*v[i], s*repaired[:,i]
        pd, dpd, _, ud, _, nud, dnud, _, _, _ = profiles @ vv
        sigmad = .5*(ud-nud)
        N, a, d0 = lapse[:,i], alpha[:,i], d[:,i]
        kx, ku, ka = (H[i]+pd)/N, ud/N, nud/N
        dkx, dka = dpd/N-a*kx, dnud/N-a*ka
        Gnl = -3*dkx-dka+3*a*(ku-kx)+d0*(ku-ka)
        CM = Gnl-A[:,i]*ftd/N
        Jafter = kinetic(pd,sigmad,ftd,B[:,i]) + vv@corr@vv
        U = b.f.evaluate(Q[i],vv)[0]
        loga = Y[i,0]+np.log(b.a)
        r, L = b.D*np.exp(b.g@Q[i]-loga), b.La*np.exp(b.l@Q[i])
        CFafter = 3*(H[i]**2+b.K*np.exp(-2*loga))-U-.5*Jafter-r-L
        sig0 = .5*(ut[:,i]-nut[:,i])
        Jbase = kinetic(pt[:,i],sig0,ft[:,i],B[:,i])
        Jchange = kinetic(pd-pt[:,i],sigmad-sig0,ftd-ft[:,i],B[:,i])
        referr = abs(Jbase + v[i]@corr@v[i]-Jv[i])
        assert referr<1.e-16 and abs(CFafter)<1.e-14 and max(abs(CM))<1.e-13
        sigma = lambda x: np.sqrt(m.w@(B[:,i]*x*x))
        row.update(scale=s,rel_metric_rate_change=abs(s-1),
                   rel_scalar_rate_change=sigma(ftd-ft[:,i])/sigma(ft[:,i]),
                   rel_total_rate_change=np.sqrt(Jchange/Jbase),rms_NCM=np.sqrt(m.w@((N*CM)**2)),
                   max_abs_CM=max(abs(CM)),max_abs_NCM=max(abs(N*CM)),scaled_CF=CFafter,
                   abs_CF_over_3kap=abs(CFafter)/(3*b.kap),kinetic_check=referr)
    print(tag,"infeasible τ",[r["tau"] for r in rows if not r["possible"]])
    print("H-only infeasible",[(r["tau"],r["Hnew2"]) for r in rows if r["Hnew2"]<0])
    for key in ("scale","rel_scalar_rate_change","rel_total_rate_change","max_abs_CM",
                "max_abs_NCM","abs_CF_over_3kap","kinetic_check"):
        pairs = [(r[key],r["tau"]) for r in rows if r["possible"]]
        print(key,min(pairs),max(pairs))
    print(rows[48])
    return rows

rows = scale("k32",150,384)+scale("k32fine",196,512)
with (out/"scale.csv").open("w",newline="") as fp:
    w = csv.DictWriter(fp, fieldnames=rows[0], lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
tmp.cleanup()
