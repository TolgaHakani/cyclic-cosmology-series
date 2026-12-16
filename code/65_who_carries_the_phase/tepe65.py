# Paper 65: the unstable phase Delta_0 = 0 (variant A, omega = 30, release at a_p = 2.87, eta = 0.0185).
# U_c = d Delta_c/d Delta_0 from the tangent equation on the history that sits exactly on the maximum, and
# J = d alpha_f/d alpha_0 for the three matchings; identities J(M2) = 1 - s + s U_c and
# J(M0) = J(M1) = 1 - s + s U_c + s (dU/dt)_c sqrt(3) a_c^2/sqrt(X). Cross-checks: the fixed brane (s = 1), the first
# script izo65.py at a regular phase, and a five-point difference of the drift with a small step where it is reachable.
import numpy as np, sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import olay65 as o
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
rl = lambda r: "fixed" if r is None else "%g" % r
if __name__ == "__main__":
    eta, ap, om = 0.0185, 2.87, 30.0
    p_("Unstable phase Delta_0 = 0, variant A, eta = 0.0185, omega = 30, a_p = 2.87")
    p_("   r       s          kappa      U_c           J(M0)         J(M1)         J(M2)         1-s+sU_c      J(M0) identity   a_c       sec")
    for r in (None, 3.0, 1.0, 0.3, 0.1, 0.03):
        t = time.time(); e = o.event(0.0, eta, ap, om, "A", r); s = o.sfac(r)
        X = np.exp(e["L"][0]); idn = 1 - s + s*e["Uc"] + s*e["dU"]*np.sqrt(3)*e["ac"]**2/np.sqrt(X)
        p_("   %-6s  %.6f   %8.3f   %.6e  %.6e  %.6e  %.6e  %.6e  %.6e     %.5f   %.1f" % (rl(r), s, o.kappa(eta, r), e["Uc"], e["J"][0], e["J"][1], e["J"][2], 1-s+s*e["Uc"], idn, e["ac"], time.time()-t))
    p_()
    p_("Check against a five-point difference of the drift in Delta_0 (step h), matching M0")
    for r, h in ((None, 1e-4), (0.3, 1e-5), (0.1, 1e-8)):
        D = [o.event(k*h, eta, ap, om, "A", r, tangent=False)["drift"][0] for k in (-2, -1, 1, 2)]
        p_("   r = %-6s h = %.0e   J(difference) = %.6e" % (rl(r), h, 1 + (D[0] - 8*D[1] + 8*D[2] - D[3])/(12*h)))
    p_()
    p_("Check at regular phases against izo65.py (matching M0; T, f_NL, J, drift)")
    import izo65 as z
    for r in (None, 0.3, 0.1):
        for db in (np.pi/8, np.pi/2, 7*np.pi/8):
            a = z.point(("A", ap, om, eta, db, r)); b = o.tests(db, eta, ap, om, "A", r)
            p_("   r = %-6s Delta_0/pi = %.3f   old: %.6f %+.5f %.6f %+.6f   new: %.6f %+.5f %.6f %+.6f" % (rl(r), db/np.pi, a[2], a[3], a[4], a[6], b["T"][0], b["f"][0], b["J"][0], b["drift"][0]))
    open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
