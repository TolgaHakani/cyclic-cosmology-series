# Paper 67: the weighted-sum law of Paper 64 for matching M1 with a mobile brane phase, and the sum law of matching M2.
# One event in the linear regime, entry velocity v in the event's own units (brane phase at rest at the start):
#     alpha_out = alpha_in + B v + eta d sin(Delta),   v_out = C v + eta P sin(Delta),   drift after the last event = tau v_out
#     J - 1 = eta sum_i w_i cos(Delta_i),   w_i = d + P [tau C^m + B (1 - C^m)/(1 - C)],   m = number of later events.
# Under M2 the exit velocity vanishes identically (P = 0, C = 0), so w_i = d and k_D = n d.
import numpy as np, sys, os, pickle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dizi67 as d_
A0 = d_.A0; out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
def consts(var, a_p, r, match, eta=2e-5, hv=1e-3):
    ev = lambda v, nu, e: [x[0] for x in d_.event(A0, v, nu, (0.0, 0.0), e, a_p, var, r, match)[0]]      # lnX, alpha_c, v_next, tail
    lp, lm = ev(+hv, 0.0, 0.0), ev(-hv, 0.0, 0.0)
    B = (lp[1] - lm[1])/(2*hv); C = (lp[2] - lm[2])/(2*hv); tau = (lp[3] - lm[3])/(lp[2] - lm[2]) if abs(lp[2] - lm[2]) > 1e-30 else 0.0
    sp, sm = ev(0.0, A0 - np.pi/2, eta), ev(0.0, A0 + np.pi/2, eta)
    return B, C, tau, (sp[1] - sm[1])/(2*eta), (sp[2] - sm[2])/(2*eta)
def weights(c, n):
    B, C, tau, d, P = c; m = np.arange(n-1, -1, -1.0); return d + P*(tau*C**m + B*(1 - C**m)/(1 - C))
if __name__ == "__main__":
    ap, _ = pickle.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "dizi67_i_tarama.pkl"), "rb")); e = 2e-5
    p_("Weighted-sum law against complete coherent sequences (eta = 2e-5, omega = 30); k_D = (J-1)/eta at Delta = 0")
    p_("  var   r      match   n       B          C          tau         d            P         w_first    w_last  |  k_D law    k_D full   ratio    n k_D1    k_D/(n k_D1)")
    for var in "AB":
        for r in (None, 1.0, 0.3, 0.1):
            for m in ((1,) if r is None else (1, 2)):
                for n in d_.NS:
                    c = consts(var, ap[n], r, m); w = weights(c, n)
                    kD = (d_.run((var, n, ap[n], e, r, m, "c", 0.0))[1][3] - 1)/e
                    p_("  %s    %-6s  M%d     %2d   %.3e  %.3e  %.3e  %10.5f  %12.5f  %9.4f  %9.4f |  %10.6f  %10.6f  %.5f  %10.6f  %.5f" % (
                        var, d_.rl(r), m, n, c[0], c[1], c[2], c[3], c[4], w[0], w[-1], w.sum(), kD, kD/w.sum(), n*w[-1], kD/(n*w[-1])))
    open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
