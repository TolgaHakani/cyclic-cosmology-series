# Paper 64: the weighted-sum law. One event in the linear regime, state (alpha, v) with v the entry velocity in the
# event's own units:   alpha_out = alpha_in + B v_in + eta d sin(Delta),   v_out = C v_in + eta P sin(Delta),
# asymptotic drift after the last absorption = tau v_out.  Then, for n events with brane phases Delta_i,
#   alpha_f - alpha_0 = eta sum_i w_i sin(Delta_i),   J - 1 = eta sum_i w_i cos(Delta_i),   T - 1 = eta kT1 sum_i sin(Delta_i),
#   w_i = d + P [ tau C^m + B (1 - C^m)/(1 - C) ],  m = n - i  (number of later events).
# B, C, tau, d, P and kT1 are measured from ONE event; the law is tested against the full sequences of dizi64.py.
import numpy as np, sys, os, ast
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dizi63 as d_
A0 = np.pi/2; OM = 30.0; N1 = d_.N1; NP = d_.NP; B_ = os.path.dirname(os.path.abspath(__file__))
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
def consts(var, a_p, om=OM, eta=2e-5):
    ev = lambda al, v, nu, e: d_.event(al, v, nu, e, a_p, om, var)
    hv = 1e-3
    lp = ev(A0, +hv, 0.0, 0.0); lm = ev(A0, -hv, 0.0, 0.0)
    Bc = (lp[1] - lm[1])/(2*hv); C = (lp[2] - lm[2])/(2*hv); tau = (lp[4] - lm[4])/(lp[2] - lm[2])
    sp = ev(A0, 0.0, A0 - np.pi/2, eta); sm = ev(A0, 0.0, A0 + np.pi/2, eta)       # sin(Delta) = +1, -1
    dd = (sp[1] - sm[1])/(2*eta); P = (sp[2] - sm[2])/(2*eta); kT1 = ((sp[0] - sm[0])/(2*eta))/(4*NP) * 0   # placeholder, see below
    # kT1: T - 1 = L_alpha/(4N'), L_alpha = d lnX / d alpha_0 = eta * (d lnX/d(eta sin D)) * cos D ... measured directly:
    h = 2e-3; R = [ev(A0 + k*h, 0.0, A0 - np.pi/2, eta)[0] for k in (-2, -1, 1, 2)]
    kT1 = ((R[0] - 8*R[1] + 8*R[2] - R[3])/(12*h))/(4*NP)/eta
    return Bc, C, tau, dd, P, kT1
def weights(c, n):
    Bc, C, tau, dd, P, kT1 = c; m = np.arange(n-1, -1, -1.0)
    return dd + P*(tau*C**m + Bc*(1 - C**m)/(1 - C))
def load(tag):
    z = np.load(os.path.join(B_, "dizi64_%s_tarama.npz" % tag)); return [(ast.literal_eval(k), v) for k, v in zip(z["key"], z["val"])]
if __name__ == "__main__":
    Cs = load("c"); Is = load("i"); NS = (1, 2, 4, 7, 13, 25, 49); AP = {1: 2.87}
    for k, v in Cs:
        if k[3] == 2e-5 and k[1] > 1: AP[k[1]] = k[2]
    p_("1. One-event constants (omega = 30) and the weighted-sum law against the full sequences (coherent, eta = 2e-5)")
    p_("   w_first = weight of the first event (most memory), w_last = d + P tau = one-event kD1; additivity holds when B = tau (1 - C)")
    p_("  var   n      B          C         tau        d          P       B/(tau(1-C))   w_first   w_last  |  kD law     kD full   ratio  |  n kT1    kT full")
    K = {}
    for var in "AB":
        for n in NS:
            c = consts(var, AP[n]); K[(var, n)] = c; w = weights(c, n)
            r0 = [v for k, v in Cs if k[:4] == (var, n, AP[n], 2e-5) and k[5] == 0.0][0]; r1 = [v for k, v in Cs if k[:4] == (var, n, AP[n], 2e-5) and k[5] != 0.0][0]
            kD = (r0[3]-1)/2e-5; kT = (r1[1]-1)/2e-5
            p_("  %s    %2d   %9.5f  %8.5f  %9.5f  %9.5f  %9.5f    %7.4f     %8.4f  %8.4f |  %8.3f  %8.3f  %6.4f |  %7.3f  %7.3f" % (var, n, c[0], c[1], c[2], c[3], c[4], c[0]/(c[2]*(1-c[1])), w[0], w[-1], w.sum(), kD, w.sum()/kD, n*c[5], kT))
    p_()
    p_("2. Independent phases: the law draw by draw against the full integration (48 draws of dizi64.py, eta = 2e-4)")
    p_("   x = (J-1)/eta, y = (T-1)/eta, z = (F_iso-1)/eta; law: x = sum w cos D, y = kT1 sum sin D, z = y - x + sum w sin D")
    p_("  var   n   max|x_law - x|   rms x    max|y_law - y|   rms y    max|z_law - z|   rms z  |  rms z law (exact)  rms z full")
    for var in "AB":
        for n in NS[1:]:
            c = K[(var, n)]; w = weights(c, n); S = sorted([(k[5], v) for k, v in Is if k[:2] == (var, n) and k[3] == 2e-4])
            X = []; 
            for seed, v in S:
                rng = np.random.default_rng(1000*n + seed); D = A0 - (A0 - rng.uniform(0, 2*np.pi, n))
                xl = (w*np.cos(D)).sum(); yl = c[5]*np.sin(D).sum(); zl = yl - xl + (w*np.sin(D)).sum()
                X.append((xl, (v[3]-1)/2e-4, yl, (v[1]-1)/2e-4, zl, (v[6]-1)/2e-4))
            X = np.array(X); rz = np.sqrt(0.5*((c[5] + w)**2 + w**2).sum())
            p_("  %s    %2d     %8.4f    %7.3f     %8.4f    %7.3f     %8.4f    %7.3f |     %7.3f         %7.3f" % (var, n, abs(X[:, 0]-X[:, 1]).max(), np.sqrt((X[:, 1]**2).mean()), abs(X[:, 2]-X[:, 3]).max(), np.sqrt((X[:, 3]**2).mean()), abs(X[:, 4]-X[:, 5]).max(), np.sqrt((X[:, 5]**2).mean()), rz, np.sqrt((X[:, 5]**2).mean())))
    p_()
    p_("3. Exact rms from the law (uniform independent phases): rms(J-1)/eta = sqrt(sum w^2/2), rms(T-1)/eta = kT1 sqrt(n/2),")
    p_("   rms(F_iso-1)/eta = sqrt(sum[(kT1+w)^2 + w^2]/2); and the modulation at which rms(F_iso - 1) = 0.1")
    p_("  var   n    rms J     rms T    rms F_iso   eta(rms F = 0.1)")
    for var in "AB":
        for n in NS:
            c = K[(var, n)]; w = weights(c, n); rF = np.sqrt(0.5*((c[5]+w)**2 + w**2).sum())
            p_("  %s    %2d   %7.3f   %7.3f   %7.3f      %.5f" % (var, n, np.sqrt(0.5*(w**2).sum()), abs(c[5])*np.sqrt(n/2), rF, 0.1/rF))
    open(os.path.join(B_, "agirlik64_cikti.txt"), "w").write("\n".join(out) + "\n")
