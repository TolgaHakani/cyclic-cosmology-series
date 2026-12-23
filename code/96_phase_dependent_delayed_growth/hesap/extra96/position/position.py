"""Reproduce the position test from archived calculation IX. Python 3, numpy, scipy.
Usage: python position.py /path/to/H96_Dokuzuncu_Hesap [output_directory]
All times and time derivatives in interpolation tests use tau=t/T_+.
An empty CSV field denotes an inapplicable quantity or no selected samples.
"""
import csv
from pathlib import Path
import argparse
import numpy as np
from scipy.interpolate import CubicHermiteSpline

R_STAR = 0.25
H = 1 / 16
RUNS = ('k32', 'k32tight', 'k32fine', 'k32matched', 'z0_03900', 'z0_03910',
        'z0_03920', 'z1_04220', 'z1_04230', 'z1_04240')


def write_table(dest, rows):
    with dest.open('w', newline='', encoding='utf-8') as f:
        wr = csv.DictWriter(f, fieldnames=rows[0], lineterminator='\n')
        wr.writeheader()
        wr.writerows(rows)


def modal(y, u, w, n0):
    # Stored rows are (x,dx/dt). The velocity share uses physical time t.
    p, dp = np.split(np.linalg.solve(u, np.vstack(np.split(y, 2, axis=1)).T).T, 2)
    vel = np.sum(dp**2, axis=1)
    n2 = np.sum((p * w)**2, axis=1) + vel
    return np.sqrt(n2)/n0, vel/n2


def summarize(src, name):
    with (src/'results'/(name + '.csv')).open(encoding='utf-8') as f:
        [meta] = csv.DictReader(f)
    with np.load(src/'audit'/(name+'.npz'), allow_pickle=False) as a:
        t, r, s, u, w, n0, y24, ts = (a[key] for key in
                                      ('t', 'R', 'S', 'U', 'w', 'N0', 'Y24', 'ts'))
    if int(meta['k']) != 32 or int(meta['stop']) or int(meta['cross']) != len(ts):
        raise ValueError(name)
    np.testing.assert_allclose(t, H*np.arange(16*int(float(meta['end']))+1), atol=1e-10, rtol=0)
    np.testing.assert_allclose([n0, r.max(), s.max()], [float(meta[key]) for key in
                                                       ('S0', 'rmax', 'smax')], rtol=1e-9)
    np.testing.assert_allclose(np.linalg.norm(y24[:, :33], axis=1), r[::384], atol=1e-11)
    np.testing.assert_allclose(modal(y24, u, w, n0)[0], s[::384], rtol=1e-9)
    c = np.linalg.norm(u/w, 2)
    if np.max(r-c*n0*s) > 1e-11:
        raise ValueError('Operator bound violated in ' + name)
    out = r > R_STAR
    i = 0.5*r**2
    d = 0.5*R_STAR**2 - i
    lower, start = None, None
    if np.all(d > 0):
        # For any C^2 curve through the samples that touches or crosses the
        # surface, sup(-I'') must reach this value somewhere on the record.
        required = 2*(np.sqrt(d[:-1])+np.sqrt(d[1:]))**2/H**2
        lower = required.min()
        start = t[required.argmin()]
    return dict(run=name, phase_over_pi=meta['sl'], xi=meta['eps'], N0=float(n0),
                operator_norm=c, S_required=R_STAR/(c*n0), samples=len(t),
                S_gt2=int(sum(s>2)), S_gt6=int(sum(s>6)), outside=int(sum(out)),
                outside_S_gt2=int(sum(out & (s>2))), outside_S_gt6=int(sum(out & (s>6))),
                Smin_out=s[out].min() if out.any() else None,
                Smax_out=s[out].max() if out.any() else None, Smax_in=s[~out].max(),
                Rmax=r.max(), R_at_Smax=r[s.argmax()], S_at_Rmax=s[r.argmax()],
                solver_crossings=len(ts), required_sup_minus_Ipp_for_hidden_contact=lower,
                critical_interval_start=start, max_negative_second_difference_over_h2=-np.diff(i,2).min()/H**2)


def main_run(src):
    with np.load(src/'audit/k32.npz', allow_pickle=False) as a:
        r, s, u, w, n0, dr2, ts = (a[key] for key in ('R','S','U','w','N0','dR2','ts'))
    with np.load(src/'results/k32.npz', allow_pickle=False) as a:
        y, t, events, states = (a[key] for key in ('Y','t','events','states'))
    score, frac = modal(y, u, w, n0)
    x, dx = np.split(y, 2, axis=1)
    np.testing.assert_allclose(score, s, rtol=1e-10)
    np.testing.assert_allclose(np.linalg.norm(x, axis=1), r, atol=1e-11)
    np.testing.assert_allclose(ts, events, atol=1e-10)
    np.testing.assert_allclose(np.linalg.norm(states[:, :33], axis=1), R_STAR, atol=1e-10, rtol=0)
    T = 2*np.pi/w[3]
    dI = T*np.sum(x*dx, axis=1)
    np.testing.assert_allclose(dI, dr2/2, atol=1e-11)
    selected = {'first_S_gt2': np.flatnonzero(s>2)[0], 'max_R': r.argmax(),
                'max_S': s.argmax(), 'min_R_given_S_gt6': np.where(s>6, r, np.inf).argmin()}
    points = [dict(sample=k, tau=t[j], R=r[j], S=s[j], velocity_share_N2=frac[j])
              for k, j in selected.items()]
    interp = []
    for step in (1, 2, 4, 8, 16):
        tt = t[::step]
        diff = (r[::step]**2 - R_STAR**2)/2
        if np.any(diff == 0):
            raise ValueError('A sampled point lies exactly on the boundary')
        j = np.flatnonzero(diff[1:]*diff[:-1] < 0)
        lin = tt[j]-np.diff(tt)[j]*diff[j]/np.diff(diff)[j]
        herm = CubicHermiteSpline(tt, diff, dI[::step], extrapolate=False).roots(extrapolate=False)
        for method, roots in [('linear_I', lin), ('cubic_Hermite_I', herm)]:
            err = np.max(np.abs(roots-events)) if len(roots) == len(events) else None
            interp.append(dict(step_tau=H*step, method=method, roots=len(roots),
                               solver_crossings=len(events), max_abs_tau_difference=err))
    return points, interp


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('ix', type=Path)
    parser.add_argument('output', type=Path, nargs='?', default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    src = args.ix
    for candidate in (src, src/'h96f_32', src/'H96_Dokuzuncu_Hesap/h96f_32'):
        if (candidate/'audit/k32.npz').is_file():
            src = candidate
            break
    rows = [summarize(src, name) for name in RUNS]
    points, interp = main_run(src)
    if len(set((r['outside'], r['S_gt2'], r['outside_S_gt2']) for r in rows[:3])) != 1:
        raise ValueError('Different sample counts in resolution checks')
    args.output.mkdir(parents=True, exist_ok=True)
    write_table(args.output/'position_runs.csv', rows)
    write_table(args.output/'position_samples.csv', points)
    write_table(args.output/'position_interpolation.csv', interp)
    print('Checked 10 trajectories, full k32 modal decomposition and 5 sampling intervals.')


if __name__ == '__main__':
    main()
