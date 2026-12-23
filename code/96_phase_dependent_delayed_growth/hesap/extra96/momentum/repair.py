"""python3 -B repair.py /path/to/H96_Dokuzuncu_Hesap
NumPy, SciPy, g++. Read-only IX input. Slice-only scalar velocity repair.
The reference weighted norm uses W^2 R d ell. E_sigma is the original
action's scalar time-kinetic contribution. Any numerical reference metric
subtraction is left unchanged. The new scalar velocities are independent
of the retained-mode ansatz and are never integrated.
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

def repair(tag, degree, nodes):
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
    # Cross-check with unsimplified mixed extrinsic curvatures.
    kx, ku, ka = (H+pt)/lapse, ut/lapse, nut/lapse
    dkx, dka = dpt/lapse-alpha*kx, dnut/lapse-alpha*ka
    Gnl = -3*dkx-dka+3*alpha*(ku-kx)+d*(ku-ka)
    post = Gnl-A*repaired/lapse
    assert np.max(abs(post))<1.e-13
    # No remapping of the mode velocities, H, the lapse or source densities.
    rms = lambda x: np.sqrt(m.w @ (x*x))
    base_norm = rms(ft*np.sqrt(B))
    target_norm = rms(repaired*np.sqrt(B))
    delta_norm = rms(df_t*np.sqrt(B))
    delta_plain = rms(df_t)
    DE = m.w @ (B*df_t*(ft+.5*df_t))
    np.testing.assert_allclose(DE,.5*(target_norm**2-base_norm**2),rtol=1.e-11,atol=1.e-20)
    cf0 = np.array([b.constraint(y) for y in Y])
    after = cf0 - DE
    # For any velocity u obeying the scalar contribution required by CF=0:
    # ||A (repaired-u)||_w >= min(A/sqrt(B))*abs(||repaired||_B - ||u||_B).
    r2 = base_norm**2 + 2*cf0
    mcoef = np.min(A/np.sqrt(B),axis=0)
    lower = mcoef * np.abs(target_norm-np.sqrt(np.maximum(r2,0.)))
    rows = []
    for i in range(len(t)):
        row = dict(run=tag,degree=degree,nodes=nodes,tau=24*i,
              min_fprime=np.min(df[:,i]),min_A=np.min(A[:,i]),min_A_over_sqrtB=mcoef[i],
              pre_rms_NCM=rms(original[:,i]),post_rms_NCM=rms(lapse[:,i]*post[:,i]),
              post_max_abs_CM=np.max(abs(post[:,i])),post_max_abs_NCM=np.max(abs(lapse[:,i]*post[:,i])),
              rms_delta_fdot=delta_plain[i],rms_fdot=rms(ft[:,i]),sigma_delta_fdot=delta_norm[i],
              sigma_fdot=base_norm[i],sigma_repaired_fdot=target_norm[i],
              rel_sigma_delta_fdot=delta_norm[i]/base_norm[i] if base_norm[i]>0 else "",
              delta_E=DE[i],pre_CF=cf0[i],post_CF=after[i],delta_E_over_3kap=DE[i]/(3*b.kap),
              post_abs_CF_over_3kap=abs(after[i])/(3*b.kap),target_sigma_norm_sq=r2[i],
              min_rms_NCM_lower_bound=lower[i] if r2[i]>=0 else "")
        # Joint adjustment only at the chosen slice. Re-evaluate the unsimplified
        # momentum equation with Hnew, and the averaged equation term by term.
        row.update(H=H[i], Hnew="", joint_CF="",joint_abs_CF_over_3kap="", joint_max_abs_CM="")
        if row["tau"]==1176:
            radicand = H[i]**2 + (DE[i]-cf0[i])/3
            assert radicand > 0
            Hnew = np.copysign(np.sqrt(radicand), H[i])
            kx_new = (Hnew+pt[:,i])/lapse[:,i]
            dkx_new = dpt[:,i]/lapse[:,i]-alpha[:,i]*kx_new
            Gnew = (-3*dkx_new-dka[:,i]+3*alpha[:,i]*(ku[:,i]-kx_new)
                    +d[:,i]*(ku[:,i]-ka[:,i]))
            CMnew = Gnew-A[:,i]*repaired[:,i]/lapse[:,i]
            U, _, _, _, _, _, kin, r, L, pcurv, _, _ = b.props(Y[i])
            CFnew = 3*(Hnew**2+pcurv)-U-.5*kin-DE[i]-r-L
            assert abs(CFnew)<1.e-14 and max(abs(CMnew))<1.e-13
            row.update(Hnew=Hnew, joint_CF=CFnew, joint_abs_CF_over_3kap=abs(CFnew)/(3*b.kap),
                       joint_max_abs_CM=max(abs(CMnew)))
        rows.append(row)
    print(tag,"min(A)",A.min(),"max |CM|",abs(post).max(),"max |NCM|",abs(lapse*post).max(),
          "peak |DE|",abs(DE).max(),"at",24*abs(DE).argmax())
    print(rows[49])
    return rows

rows = repair("k32",150,384)+repair("k32fine",196,512)
with (out/"repair.csv").open("w",newline="") as fp:
    w = csv.DictWriter(fp, fieldnames=rows[0], lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
tmp.cleanup()
