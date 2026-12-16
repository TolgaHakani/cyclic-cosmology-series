# Paper 67: step convergence of the finite-difference f_NL in tests() for two sets with extreme values
# (h = 2e-3 was the step of the first version of the scan, dizi67_v1.py)
import numpy as np, pickle
from dizi67 import tests, A0
ap, _ = pickle.load(open(__file__.replace("adim67.py", "dizi67_i_tarama.pkl"), "rb")); out = []
out.append("A, M2, r = 0.03, eta = 0.0185, omega = 30: f_NL, T, J against the difference step h"); print(out[0])
for n, seed in ((1, 1022), (13, 13001)):
    nus = A0 - np.random.default_rng(seed).uniform(0, 2*np.pi, n)
    for h in (2e-3, 5e-4, 1e-4, 5e-5, 2.5e-5):
        X, T, f, J, d, F, v, off = tests(nus, 0.0185, ap[n], "A", 0.03, 2, h=h)[:8]
        out.append("  n = %2d  seed %5d  h = %-8g  f_NL = %14.4f  T = %.8f  J = %.8f" % (n, seed, h, f, T, J)); print(out[-1])
open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
