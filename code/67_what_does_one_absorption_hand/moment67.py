# Sample moments of the 48-set scan (dizi67_i_tarama.pkl), to be compared with the moment laws for M2
import pickle, numpy as np, collections
ap, res = pickle.load(open(__file__.replace("moment67.py", "dizi67_i_tarama.pkl"), "rb"))
g = collections.defaultdict(list)
for (var, n, a_p, eta, r, match, kind, par), out in res:
    g[(n, r, match)].append(out)
print("Sample moments over 48 sets (variant A, eta = 0.0185, omega = 30); se = standard error of the mean")
print("   n   r      match  mean J    se       mean J^2   median J  rms(T-1)  median|T-1|  mean lnX   sd lnX")
for (n, r, match), v in g.items():
    v = np.array(v, float); X, T, f, J = v[:, 0], v[:, 1], v[:, 2], v[:, 3]
    print("  %2d   %-6s M%d    %8.5f %8.5f  %9.5f  %8.5f  %8.5f  %8.5f   %8.5f  %7.5f" % (
        n, "fixed" if r is None else "%g" % r, match, J.mean(), J.std(ddof=1)/np.sqrt(len(J)), (J*J).mean(),
        np.median(J), np.sqrt(((T-1)**2).mean()), np.median(abs(T-1)), np.log(X).mean(), np.log(X).std(ddof=1)))
