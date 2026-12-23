"""python3 short64.py /path/to/H96_Dokuzuncu_Hesap
Requires scope.py in this directory. Four independent 24 T+ runs.
Each starts with zero added modes and the archived 32-profile state.
"""
import csv
from concurrent.futures import ThreadPoolExecutor
from scope import Ground, Flow, Closed, np, solve_ivp, norm, data, out, tmp

b = Ground(s=.5, k=32, N=150, n=384)
c = Closed(Flow(k=64, N=150, n=384), 2, .01)
for x, y in [(b.f.h, c.f.h[:,:,:32]), (b.g, c.g[:32]), (b.l, c.l[:32])]:
    np.testing.assert_allclose(x, y, atol=1.e-12, rtol=0)
dur = 24
with np.load(data / "results/k32.npz") as z:
    times = z["t"]
    archive = z["Y"]
np.testing.assert_allclose(times, np.arange(19201)/16, rtol=0, atol=1.e-9)
# Coordinates are (ln a, Q, H, v) in original physical units.
offset = np.r_[np.log(b.a), b.q]
def fields(y):
    q,H,v = y[1:65],y[65],y[66:]
    U,d,gamma,G,_,_ = c.f.evaluate(q,v)
    r = b.D*np.exp(c.g@q-y[0])
    L = b.La*np.exp(c.l@q)
    p = b.K*np.exp(-2*y[0])
    kinetic = v@G@v
    return U, d+gamma+r*c.g+L*c.l, G, r, L, p, kinetic
def rhs(t,y):
    U,f,G,r,L,p,kin = fields(y)
    dy = np.empty_like(y)
    dy[:65] = y[65:]
    dy[65] = p - kin/2 - r/6
    dy[66:] = -3*y[65]*y[66:] - np.linalg.solve(G,f)
    return dy
def constraint(y):
    U,f,G,r,L,p,kin = fields(y)
    return (3*(y[65]**2+p)-kin/2-U-r-L)/(3*b.kap)
def N(Y):
    a = Y[:,:33] @ b.inv.T * b.w
    u = Y[:,33:] @ b.inv.T
    return np.sqrt((a*a+u*u).sum(axis=1))
N0 = N(archive[:1])[0]
assert abs(N0-0.00158394038046271)<1.e-12
def run(task):
    start, rtol = task
    i = slice(16*start, 16*(start+dur)+1)
    t, ref = times[i], archive[i]
    y0 = np.zeros(130)
    y0[:33] = offset + ref[0,:33]
    y0[65:98] = ref[0,33:]
    assert abs(constraint(y0))<1.e-11
    atol = rtol*.004*.001
    # Autonomous equations: integrate in local time, label by the reference clock.
    local = (t-t[0])*b.T
    s = solve_ivp(rhs, (0,local[-1]), y0, method="DOP853", t_eval=local, rtol=rtol, atol=atol)
    assert s.success and len(s.t)==len(t)
    Y = s.y.T
    Z = np.c_[Y[:,:33]-offset, Y[:,65:98]]
    S, Sref = N(Z)/N0, N(ref)/N0
    def first_above_two(x):
        return t[np.flatnonzero(x>2)[0]] if np.any(x>2) else ""
    high_q, high_v = norm(Y[:,33:65],axis=1), norm(Y[:,98:],axis=1)
    cf = np.array([constraint(y) for y in Y])
    assert np.max(abs(cf))<1.e-9
    row = dict(start_tau=start, end_tau=start+dur, rtol=rtol, atol=atol, n=len(t), T=b.T, K=b.K, N0=N0,
               f_evals=s.nfev, initial_scaled_CF=cf[0], max_abs_CF_3kap=max(abs(cf)),
               max_S32=max(Sref), max_S64_projected=max(S), max_abs_dS=max(abs(S-Sref)),
               max_norm_dZ_rel=max(N(Z-ref))/N0, max_high_Q=max(high_q), max_high_v=max(high_v),
               first_in_window_S32_gt2=first_above_two(Sref), first_in_window_S64proj_gt2=first_above_two(S))
    print(row,flush=True)
    return row, S, Y
starts = (504,624,1152,0)
with ThreadPoolExecutor(3) as ex:
    results = list(ex.map(run, [(a,tol) for tol in (2.e-9,5.e-10) for a in starts]))
rows = []
for j,(row,S,Y) in enumerate(results):
    finer = results[len(starts) + j % len(starts)]
    assert row["start_tau"]==finer[0]["start_tau"]
    row.update(max_abs_dS_vs_fine=max(abs(S-finer[1])),
               max_norm_dQhigh_vs_fine=max(norm((Y-finer[2])[:,33:65],axis=1)),
               max_norm_dvhigh_vs_fine=max(norm((Y-finer[2])[:,98:],axis=1)))
    rows.append(row)
rows.sort(key=lambda r: (r["start_tau"],-r["rtol"]))
with (base_csv := out/"short64.new.csv").open("w",newline="") as fp:
    writer = csv.DictWriter(fp, rows[0].keys(),lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
base_csv.replace(out/"short64.csv")
tmp.cleanup()
