# Paper 65: linear coefficients against the travel speed omega (a_p = 2.87), from symmetric differences in eta = +-2e-7:
# k_D = dJ/d eta at Delta_0 = 0 and k_T = dT/d eta at Delta_0 = pi/2, for the matchings M1 (axion velocity continuous) and
# M2 (the whole shift charge to the axion; the free drift after the absorption is absent). Variant B is compared with
# k_D(M2) = 2/(5 f_alpha^2 omega^2) = 7.2/omega^2, the displacement gained along the path y = 1 - z^2, W = 4 z^2 (1 - z^2).
# Last columns: rms of F_iso - 1 over independent uniform phases, sqrt(((k_T+k_D)^2 + k_D^2)/2), in units of eta.
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import olay65 as o
out = []
def p_(s=""):
    print(s); out.append(s); sys.stdout.flush()
if __name__ == "__main__":
    e = 2e-7; ap = 2.87
    p_("Linear coefficients against the travel speed, a_p = 2.87, eta = +-2e-7")
    p_("   var  r      omega   k_D(M1)      k_D(M2)       ratio     omega^2 k_D(M2)   k_T(M1)     k_T(M2)     rms M1     rms M2    ratio")
    for var in "AB":
        for r in (1.0, 0.03):
            for om in (10.0, 30.0, 100.0, 300.0):
                Jp = o.event(0.0, e, ap, om, var, r)["J"]; Jm = o.event(0.0, -e, ap, om, var, r)["J"]; kD = (Jp - Jm)/(2*e)
                Lp = o.event(np.pi/2, e, ap, om, var, r)["dL"]; Lm = o.event(np.pi/2, -e, ap, om, var, r)["dL"]; kT = (Lp - Lm)/(2*e)/(4*o.NP)
                rm = np.sqrt(((kT + kD)**2 + kD**2)/2)
                p_("   %s    %-5g  %-5g  %10.6f   %11.7f   %8.3f   %-8s         %9.6f   %9.6f   %8.5f   %8.5f   %.3f" % (var, r, om, kD[1], kD[2], kD[1]/kD[2], ("%.4f" % (om*om*kD[2])) if var == "B" else "-", kT[1], kT[2], rm[1], rm[2], rm[1]/rm[2]))
    p_("   analytic, variant B: omega^2 k_D(M2) -> 2/(5 f_alpha^2) = %.4f" % (2/(5*o.F2)))
    open(__file__.replace(".py", "_cikti.txt"), "w").write("\n".join(out) + "\n")
