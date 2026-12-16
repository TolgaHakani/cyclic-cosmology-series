# Paper 67: under M2 a sequence is the composition of one-event maps of the relative phase. Check against the full
# integration of dizi67.py (which carries the velocity and its variation through every hand-over):
#   alpha_{i+1} = alpha_i + D(alpha_i - nu_i),  J = prod (1 + D'(alpha_i - nu_i)),  L' = sum l'(alpha_i - nu_i) prod_{k<i} j_k
import numpy as np, sys, os, pickle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dizi67 as d_, sonlu67 as s_
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
ap, _ = pickle.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "dizi67_i_tarama.pkl"), "rb"))
p_("Composition of one-event maps against the full sequence integration (variant A, eta = 0.0185, M2)")
p_("    n    r     seed      J (maps)       J (full)       T (maps)       T (full)     alpha_f - alpha_0 (maps, full)")
for n, r, seed in ((13, 0.1, 13000), (13, 0.03, 13001), (7, 0.1, 7005), (4, 0.3, 4010), (13, 1.0, 13020)):
    nus = d_.A0 - np.random.default_rng(seed).uniform(0, 2*np.pi, n); al = d_.A0; J = 1.0; dL = 0.0
    for nu in nus:
        u = (al - nu + np.pi) % (2*np.pi) - np.pi; sg = np.sign(u); D, l, v, dD, dl = s_.one((abs(u), ap[n], r))
        dL += sg*dl*J; J *= 1 + dD; al += sg*D
    L, dLf, af, Jf, Dc, vm = d_.sequence(d_.A0, list(nus), 0.0185, ap[n], "A", r, 2)
    p_("   %2d   %-4g  %5d   %.8f   %.8f    %.8f   %.8f    %+.8f  %+.8f" % (n, r, seed, J, Jf, 1 + dL/(4*d_.NP), 1 + dLf/(4*d_.NP), al - d_.A0, af - d_.A0))
open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
