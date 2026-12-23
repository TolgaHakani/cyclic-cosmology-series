"""Check density balances on the IX k32 trajectory and a two-period restart.

Run python3 energy_balance.py /path/to/H96_Dokuzuncu_Hesap
Requires NumPy, SciPy, and IX's h96_flow/force.so. The extracted IX tree
is read only. Output CSV files are written next to this script.
"""
from pathlib import Path
import argparse
import csv
import sys

sys.dont_write_bytecode = True
out = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("ix", type=Path, help="root of extracted calculation IX")
root = parser.parse_args().ix.resolve()
sys.path.insert(0, str(root / "h96d_balance"))
from balance import Ground, solve_ivp, np

def save(filename, rows):
    with (out / filename).open("w", newline="", encoding="utf8") as fp:
        writer = csv.DictWriter(fp, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

b = Ground(s=0.5, k=32, N=150, n=384)
results = root / "h96f_32" / "results"
with (results / "k32.csv").open() as fp:
    ref = next(csv.DictReader(fp))
with np.load(results / "k32.npz", allow_pickle=False) as data:
    Y, tau = data["Y"], data["t"]
assert Y.shape == (19201, 66)
assert np.max(abs(tau - np.arange(19201)/16)) < 1.e-10
assert abs(b.T / float(ref["T"]) - 1.) < 1.e-8
assert abs(b.K / float(ref["K"]) - 1.) < 1.e-8
assert np.max(abs(b.project(.004)[1] - Y[0])) < 1.e-8
T = float(ref["T"])  # physical time per unit of saved tau

def read_state(y):
    # y = (ln(a/a_*), Q-Q_*, H, v). No Friedmann substitution for E or rho.
    U, _, _, _, _, _, J, r, L, p, H, v = b.props(y)
    E = U + 0.5*J
    densities = [E, E+r+L, 3*H**2, 3*p, r, L]
    powers = [-3*H*J, -r*(b.g@v), -L*(b.l@v), -H*r, 6*H*p]
    return densities + powers

def read_series(states):
    return np.asarray([read_state(y) for y in states])

names = ("E", "rho", "3H2", "3K_a2", "r", "L")
terms = ("W_H", "W_r", "W_L", "W_a", "W_K")
def check(values, start, rate, n, kind):
    # Simpson panels in t. Compare accumulated changes at common whole periods.
    assert rate % n == 0 and n % 2 == 0 and (len(values)-1) % rate == 0
    p = values[::rate//n, 6:]
    panels = (p[0:-2:2] + 4*p[1::2] + p[2::2])*(T/(3*n))
    work = np.vstack([np.zeros(5), panels.cumsum(axis=0)])[::n//2]
    WH, Wr, WL, Wa, WK = work.T
    predicted = np.column_stack([WH+Wr+WL, WH+Wa, WH+Wa+WK, -WK, Wa-Wr, -WL])
    delta = values[::rate, :6] - values[0, :6]
    residual = delta - predicted
    row = dict(series=kind, tau0=start, tau1=start+len(work)-1, samples_per_T=n)
    row.update(zip(terms, work[-1]))
    for j, name in enumerate(names):
        row["delta_"+name] = delta[-1, j]
        row["integral_"+name] = predicted[-1, j]
        row["end_res_"+name] = residual[-1, j]
        row["max_abs_res_"+name] = np.max(abs(residual[:, j]))
    return row

values = read_series(Y)
rows = [check(values, 0, 16, n, "archive") for n in (2, 4, 8, 16)]
x = Y[:, :33] @ b.inv.T
v = Y[:, 33:] @ b.inv.T
N = np.sqrt(np.sum((x*b.w)**2+v**2, axis=1))
S = N/N[0]
peak = S.argmax()
assert abs(S[peak] - float(ref["smax"])) < 1.e-6
assert abs(tau[peak] - float(ref["tpeak"])) < 1.e-8

# Local refinement around the largest S sample. No constraint projection.
start = int(np.floor(tau[peak]))
i0 = 16*start
rate = 128
sol = solve_ivp(b.rhs, (0., 2*T), Y[i0], method="DOP853",
                t_eval=np.linspace(0., 2*T, 2*rate+1), rtol=2.e-12, atol=8.e-16)
assert sol.success and sol.y.shape == (66, 2*rate+1)
local = read_series(sol.y.T)
common = sol.y.T[::rate//16]
restart_diff = np.max(abs(common - Y[i0:i0+33]))
for n in (4, 8, 16, 32, 64, 128):
    rows.append(check(local, start, rate, n, "restart"))

CF = values[:, 2] + values[:, 3] - values[:, 1]
info = dict(T_plus=T, kappa=b.kap, K=b.K, samples=len(Y),
            max_abs_CF_over_3kappa=np.max(abs(CF))/(3*b.kap),
            omega_max_over_omega_plus=b.w.max()/b.w[b.pos],
            N0=N[0], S_peak=S[peak], tau_S_peak=tau[peak],
            E0=values[0, 0], rho0=values[0, 1],
            E_ratio_at_S_peak=values[peak, 0]/values[0, 0],
            rho_ratio_at_S_peak=values[peak, 1]/values[0, 1],
            tau_E_peak=tau[values[:, 0].argmax()],
            max_E_over_E0=values[:, 0].max()/values[0, 0],
            restart_max_abs_state_difference=restart_diff)
assert info["max_abs_CF_over_3kappa"] < 1.e-9
assert restart_diff < 1.e-8
for name in names:
    assert rows[3]["max_abs_res_"+name] < rows[2]["max_abs_res_"+name]
    assert rows[-1]["max_abs_res_"+name] < rows[-4]["max_abs_res_"+name]
save("balance.csv", rows)
save("diagnostics.csv", [info])
for row in rows:
    print(row["series"], row["samples_per_T"],
          *("%.5e" % row["max_abs_res_"+name] for name in names))
print(info)
