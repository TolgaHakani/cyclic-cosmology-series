# Paper 67: which pairs carry the finite-amplitude second moments of ONE event (M2, variant A, eta = 0.0185)?
# For a separation h > 0 the pair (u, u+h) straddles the unstable phase u = 0 when -h < u < 0. C_D(h) and C_l(h) of
# sonlu67.py are split into the straddling part and the rest, and averaged over h_0 ~ N(0, 2 sigma^2).
import numpy as np, sys, os, pickle
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sonlu67 as s_
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
def split(m, h):
    p = s_.panels([0.0, -h]); a = p[(p >= -h) & (p <= 0)]; fD = lambda u: (m.D(u + h) - m.D(u))**2; fl = lambda u: (m.l(u + h) - m.l(u))**2
    return s_.quad(fD, p)/(2*np.pi), s_.quad(fD, a)/(2*np.pi), s_.quad(fl, p)/(2*np.pi), s_.quad(fl, a)/(2*np.pi)
if __name__ == "__main__":
    ap, _ = pickle.load(open(os.path.join(s_.B_, "dizi67_i_tarama.pkl"), "rb")); pool = Pool(os.cpu_count())
    hs = np.exp(np.linspace(np.log(1e-7), np.log(0.2), 73)); h0 = np.abs(np.random.default_rng(67).normal(0, np.sqrt(2)*s_.SIG, 2_000_000)); s2 = (h0*h0).mean()/2
    av = lambda C: np.exp(np.interp(np.log(np.clip(h0, hs[0], hs[-1])), np.log(hs), np.log(C))).mean()
    p_("One event, M2, variant A, eta = 0.0185: share of the pairs that straddle the unstable phase in V_D and V_L (sigma_alpha = 7.45e-4)")
    p_("    r      a_p       V_D          straddling share    V_L          straddling share")
    for r in (0.03, 0.1):
        m = s_.Map(ap[1], r, 2400, pool); C = np.array([split(m, h) for h in hs]); VD, VDs, VL, VLs = [av(C[:, k]) for k in range(4)]
        p_("   %-5g  %.4f   %.6e   %.4f              %.6e   %.4f" % (r, ap[1], VD/(2*s2), VDs/VD, VL/(32*s_.NP**2*s2), VLs/VL))
    open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
