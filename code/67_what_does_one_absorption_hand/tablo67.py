# Paper 67: formats the tables of the paper from the outputs (no new computation).
# Usage: python3 tablo67.py en|tr [directory for the .tex rows]; "tr" gives decimal commas.
import pickle, numpy as np, collections, sys, os, re
B_ = os.path.dirname(os.path.abspath(__file__)); TR = len(sys.argv) > 1 and sys.argv[1] == "tr"
def c(s): return re.sub(r"(\d)\.(\d)", r"\1{,}\2", s) if TR else s
def sci(x, d=2):
    if not np.isfinite(x): return r"$\infty$"
    m, e = ("%.*e" % (d, x)).split("e"); return r"$%s\times10^{%d}$" % (m, int(e))
def num(x, d=4): return sci(x) if (abs(x) >= 1e2 or 0 < abs(x) < 1e-3) else "%.*f" % (d, x)
ap, res = pickle.load(open(os.path.join(B_, "dizi67_i_tarama.pkl"), "rb")); g = collections.defaultdict(list)
for (var, n, a_p, eta, r, match, kind, par), o in res: g[(n, r, match)].append(o)
rl = lambda r: (r"$\infty$" if r is None else "%g" % r)
O = {"scan": [], "mom": []}; S = {}
for (n, r, m), v in g.items():
    v = np.array(v, float); T, f, J, F = v[:, 1], v[:, 2], v[:, 3], v[:, 5]; ok = (abs(T-1) < 0.1) & (f > -11.1) & (f < 9.3)
    S[(n, r, m)] = (J.mean(), J.std(ddof=1), np.sqrt(((T-1)**2).mean()), J.std(ddof=1)/np.sqrt(len(J)))
    mn = lambda x: ("$-$%.3f" % -x) if x < 0 else "%.3f" % x
    O["scan"].append(c(r"%d & %s & M%d & %.4f & %s--%s & %.4f & %.3f--%.3f & %.3f--%.3f & %d \\" % (n, rl(r), m, np.median(J), mn(J.min()), mn(J.max()), np.median(abs(T-1)), T.min(), T.max(), F.min(), F.max(), ok.sum())))
rows = {}
for ln in open(os.path.join(B_, "sonlu67_cikti.txt")):
    q = ln.split()
    if len(q) > 15 and q[3] == "2400": rows[(float(q[0]), int(q[1]))] = [float(x) for x in q[4:]]
for r in (1.0, 0.3, 0.1, 0.03):
    for n in (1, 4, 7, 13):
        D18, j1, j2, j2h, l2, Jn, rT, VD, sVD, VL, sVL, VDd, clip, vm = rows[(r, n)]; s = S[(n, r, 2)]
        Jn = (1 + j2)**n - 1; rT = np.sqrt(l2*sum((1 + j2)**k for k in range(n)))/(4*0.0615)
        O["mom"].append(c(r"%g & %d & %s & %s & %.4f & %s & %.4f & %s & %s \\" % (r, n, num(j2, 5) if j2 < 1e3 else sci(j2), num(np.sqrt(Jn), 4), s[1], num(rT, 4), s[2], num(VD, 5), num(sVL, 4))))
for k, v in O.items():
    t = "\n".join(v) + "\n"; print("%% ---- %s" % k); print(t)
    if len(sys.argv) > 2: open(os.path.join(sys.argv[2], "tab_%s_%s.tex" % (k, "tr" if TR else "en")), "w").write(t)
