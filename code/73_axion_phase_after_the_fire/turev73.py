"""Paper 73: direct derivative J - 1 = dF/dTheta_i at Theta_i = 0 and pi by central differences (steps 1e-4 and 1e-5),
full potential, energy-conserving matching f = 1, at n = 6, 7, 8, 10; check of the Fourier values of j73.py.
Usage: [J73_RHO=0.01] [J73_B=1e-7] [J73_XS=0.05] python3 turev73.py
"""
import sys; sys.argv = sys.argv[:1]
import numpy as np, j73
out = ["Paper 73, direct derivative, rho_i = %g, B = %g, surface x = %g" % (j73.rho_i, j73.Bv, j73.XS), "    Theta_i   h       surface         free f=1 (inf)   n = 6           n = 7           n = 8           n = 10"]
for th0, nm in ((0.0, "0"), (np.pi, "pi")):
    for h in (1e-4, 1e-5):
        a, b = j73.phase(th0 + h), j73.phase(th0 - h); assert a["E"][0] and b["E"][0]
        d = lambda fa, fb: (fa - fb)/(2*h)
        row = [d(a["Fs"], b["Fs"]), d(a["Fs"] + a["C"][4][0], b["Fs"] + b["C"][4][0])] + [d(a["Fs"] + a["E"][3][i][0], b["Fs"] + b["E"][3][i][0]) for i in range(4)]
        out.append("    %-8s  %.0e  " % (nm, h) + "  ".join("%+.7e" % v for v in row))
print("\n".join(out)); open("turev73_%s_cikti.txt" % j73.TAG, "w").write("\n".join(out) + "\n")
