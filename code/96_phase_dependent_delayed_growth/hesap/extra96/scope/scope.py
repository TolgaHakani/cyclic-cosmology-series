"""python3 scope.py /path/to/H96_Dokuzuncu_Hesap
Evaluate the omitted internal equations on existing samples. No time integration.
Requires NumPy, SciPy, g++. Rebuilds the IX force in a temporary directory.
"""
import csv
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ix = Path(sys.argv[1]).resolve()
out = Path(__file__).resolve().parent
data = ix / "h96f_32"
sys.dont_write_bytecode = True
tmp = tempfile.TemporaryDirectory(dir=out)
base = Path(tmp.name)
for name in ("h96_inner", "h96_flow", "h96b_cycle", "h96d_balance"):
    (base / name).mkdir()
    for src in (ix / name).glob("*.py"):
        shutil.copyfile(src, base / name / src.name)
ref = "h96b_cycle/family_12_120.csv"
shutil.copyfile(ix / ref, base / ref)
subprocess.run(["g++", "-O3", "-std=c++17", "-fPIC", "-shared",
                ix / "h96_flow/force.cpp", "-o", base / "h96_flow/force.so"], check=True)
sys.path.insert(0, str(base / "h96d_balance"))
from balance import Closed, Flow, Ground, np, solve_ivp

norm = np.linalg.norm

def measure(N, n, tag, dense=False):
    b = Ground(s=.5, k=32, N=N, n=n)
    c = Closed(Flow(k=64, N=N, n=n), 2, .01)
    # Only use Closed to get the two source vectors. Keep all scalar
    # parameters, backgrounds and physical time units of the saved 32-mode run.
    diff = max(np.max(abs(x-y)) for x, y in [
        (b.f.h, c.f.h[:, :, :32]), (b.g, c.g[:32]), (b.l, c.l[:32]),
        (b.f.data, c.f.data), (b.f.m.lam, c.f.m.lam[:32])])
    assert diff < 1.e-9
    with (data / "results" / (tag+".csv")).open() as fp:
        meta = next(csv.DictReader(fp))
    with np.load(data / "audit" / (tag+".npz")) as z:
        Y = z["Y24"]
        np.testing.assert_allclose(z["t"][::384], np.arange(51)*24., atol=1.e-8, rtol=0)
    if dense:
        with np.load(data / "results" / (tag+".npz")) as z:
            np.testing.assert_allclose(z["t"], np.arange(19201)/16., atol=1.e-8, rtol=0)
            np.testing.assert_allclose(z["Y"][::384], Y, atol=1.e-13, rtol=0)
            Y = z["Y"]
    np.testing.assert_allclose([b.K, b.T], [float(meta[j]) for j in ("K","T")], rtol=1.e-9)
    amp = b.inv @ Y[0, :33]
    np.testing.assert_allclose([amp[3], norm(b.w*amp)], [float(meta[j]) for j in ("eps","S0")], rtol=1.e-8)
    assert np.sign(amp[0]) == (-1)**int(float(meta["sl"])) and not np.any(abs(Y[0,33:])>1.e-14)

    def one(y):
        a, H = b.a*np.exp(y[0]), y[33]
        q, v = np.zeros(64), np.zeros(64)
        q[:32], v[:32] = b.q+y[1:33], y[34:]
        acc = b.rhs(0., y)[34:]   # physical time derivative, not a finite difference
        U, d, gamma, G, _, _ = c.f.evaluate(q, v)
        r, L = b.D*np.exp(c.g@q)/a, b.La*np.exp(c.l@q)
        CF = 3*(H*H+b.K/a**2)-U-.5*v@G@v-r-L
        inertia = G[:, :32] @ (acc+3*H*v[:32])
        res = inertia + gamma + d + r*c.g + L*c.l
        # The omitted accelerations at this state are the last 32 components
        # of -G^{-1}res, including all low/high metric couplings.
        dv = -np.linalg.solve(G, res)
        return (norm(inertia[:32]), norm(res[:32]), norm(res[32:48]), norm(res[48:]),
                norm(res[32:]), norm(dv[32:]), norm(acc), abs(CF)/(3*b.kap))

    eq = one(np.zeros(66))
    low, test, r1, r2, high, dv, acc, cf = np.array([one(y) for y in Y]).T
    assert test.max() < 1.e-13 and cf.max() < 1.e-9
    if dense:
        np.savez_compressed(out/'residual_series.npz',t=np.arange(len(low))/16,low=low,high=high,lower=r1,upper=r2)
    rms = lambda x: norm(x)/np.sqrt(len(Y))
    return dict(run=tag, N=N, n=n, count=len(Y), step_T=1/16 if dense else 24,
                K=b.K, xi=meta["eps"], phase_pi=meta["sl"], basis_max_diff=diff,
                metric0_max_err=c.f.m.normerr, max_scaled_CF=max(cf), max_retained=max(test),
                eq_omitted=eq[4], start_omitted=high[0], start_omitted_acc=dv[0],
                rms_inertia=rms(low), rms_omitted=rms(high), max_omitted=max(high),
                rel_32_47=norm(r1)/norm(low), rel_48_63=norm(r2)/norm(low),
                rel_32_63=norm(high)/norm(low), rel_omitted_acc=norm(dv)/norm(acc))

if __name__ == "__main__":
    rows = []
    for args in [(150,384,"k32",True), (150,384,"k32"), (196,512,"k32fine"),
                 (150,384,"k32matched")]:
        rows.append(measure(*args))
        print(rows[-1], flush=True)
    with (out/"scope.csv").open("w", newline="") as fp:
        writer = csv.DictWriter(fp, rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    tmp.cleanup()
