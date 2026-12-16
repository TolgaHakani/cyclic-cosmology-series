# Paper 64, summary: additivity test. From the scans of dizi64.py (parts c and i): coherent coefficients against n times
# the one-event coefficient at the same release scale, and the rms over independent phases against sqrt(n/2) times it.
import numpy as np, ast, os
B = os.path.dirname(os.path.abspath(__file__))
def load(tag):
    z = np.load(os.path.join(B, "dizi64_%s_tarama.npz" % tag)); return [(ast.literal_eval(k), v) for k, v in zip(z["key"], z["val"])]
C = load("c"); I = load("i"); out = []
def p_(s=""):
    print(s); out.append(s)
NS = (1, 2, 4, 7, 13, 25, 49); AP = {}
for k, v in C:
    if k[3] == 2e-5 and k[1] > 1: AP[k[1]] = k[2]
AP[1] = 2.87
def lin(var, n, a_p):
    r0 = [v for k, v in C if k[:4] == (var, n, a_p, 2e-5) and k[5] == 0.0][0]; r1 = [v for k, v in C if k[:4] == (var, n, a_p, 2e-5) and k[5] != 0.0][0]
    return (r0[3]-1)/2e-5, (r1[1]-1)/2e-5
p_("Additivity at fixed total dilution (linear regime). kD1, kT1: one event at the release scale a_p(n).")
p_("coherent: kD = n kD1, kT = n kT1;  independent phases: rms(J-1)/eta = sqrt(n/2) kD1, rms(T-1)/eta = sqrt(n/2) kT1 (48 draws, eta = 2e-4)")
p_("  var   n    kD/(n kD1)  kT/(n kT1) |  rms J   sqrt(n/2) kD1   ratio |  rms T   sqrt(n/2) kT1   ratio")
for var in "AB":
    for n in NS:
        kD, kT = lin(var, n, AP[n]); kD1, kT1 = lin(var, 1, AP[n])
        if n == 1: p_("  %s    %2d     %6.3f      %6.3f   |" % (var, n, 1, 1)); continue
        S = np.array([v for k, v in I if k[:2] == (var, n) and k[3] == 2e-4]); rJ = np.sqrt(np.mean((S[:, 3]-1)**2))/2e-4; rT = np.sqrt(np.mean((S[:, 1]-1)**2))/2e-4
        pJ = np.sqrt(n/2)*kD1; pT = np.sqrt(n/2)*kT1
        p_("  %s    %2d     %6.3f      %6.3f   | %7.3f   %7.3f       %5.2f  | %6.3f    %6.3f        %5.2f" % (var, n, kD/(n*kD1), kT/(n*kT1), rJ, pJ, rJ/pJ, rT, pT, rT/pT))
p_()
p_("Sampling error of an rms from 48 draws of a sinusoid-like variable: about 7-10 per cent.")
open(os.path.join(B, "ozet64_cikti.txt"), "w").write("\n".join(out) + "\n")
