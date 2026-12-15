# isaret60e.py -- "exact critical exponents, running amplitude" tested on the two-field solution and on the spectral index
#
# Fields: s = exp(sqrt2 phi1), t = exp(sqrt(2/3) phi2);  V = A s^-n t^-m = A exp(-c.phi), c = (sqrt2 n, sqrt(2/3) m), c^2 = 2 eps_c.
# Per e-fold N = ln a:  x_i = phi_i'/sqrt6,  y = V/(3H^2) = 1 - |x|^2,  eps = 3|x|^2,
#   x_i' = y ( -3 x_i + (sqrt6/2) c_i ).            Contraction: N decreases; u = -N.
# Spectator: axion of S, kinetic term ~ (d sigma)^2 / s^2, z = a/s:
#   sigma_uu + (eps - 3 + 2 dlns/dN) sigma_u + kappa^2 sigma = 0,  kappa = k/(a|H|),  dlns/dN = 2 sqrt3 x_1.
import math, cmath
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
def cvec(n,m): return (math.sqrt(2)*n, math.sqrt(2/3)*m)
def rhs_bg(x,c):
    y = 1 - x[0]**2 - x[1]**2
    return [y*(-3*x[0] + math.sqrt(6)/2*c[0]), y*(-3*x[1] + math.sqrt(6)/2*c[1])]
def step_bg(x,c,h):                       # h is the step in N (negative in contraction)
    k1 = rhs_bg(x,c); k2 = rhs_bg([x[i]+h*k1[i]/2 for i in (0,1)],c)
    k3 = rhs_bg([x[i]+h*k2[i]/2 for i in (0,1)],c); k4 = rhs_bg([x[i]+h*k3[i] for i in (0,1)],c)
    return [x[i]+h*(k1[i]+2*k2[i]+2*k3[i]+k4[i])/6 for i in (0,1)]

# ---------- 1. alignment: is the marginal mode reached when the velocity is not along the gradient? ----------
P("1. exact (3/2,3/2), contraction, negative potential; alpha = angle between the field velocity and the gradient of V")
c = cvec(1.5,1.5); cn = math.hypot(*c); ch = (c[0]/cn, c[1]/cn)
for y0,ratio in ((-0.01,0.25),(-0.01,0.8),(-0.01,1.25),(-0.01,4.0)):
    al = math.sqrt(ratio*abs(y0)); r = math.sqrt(1-y0)
    x = [r*(ch[0]*math.cos(al)-ch[1]*math.sin(al)), r*(ch[1]*math.cos(al)+ch[0]*math.sin(al))]
    for _ in range(int(400/1e-3)): x = step_bg(x,c,-1e-3)
    y = 1-x[0]**2-x[1]**2; r = math.hypot(*x); a = math.acos(max(-1,min(1,(x[0]*ch[0]+x[1]*ch[1])/r)))
    P("   alpha0^2/|y0| = %-5s after 400 e-folds: eps-3 = %+.2e   alpha = %.4f   (1/400 = %.2e)  -> %s"
      % (ratio, -3*y, a, 1/400, "aligned, running amplitude" if -3*y > 1e-4 else "potential has died out, direction frozen"))

# ---------- 2. spectral index of the S-axion from the mode equation ----------
def ns_numeric(n,m,y0,u_pre=0.0):
    """background starts aligned with V/3H^2 = y0 (or on the scaling solution if eps_c>3 and y0 is None)"""
    c = cvec(n,m); cn = math.hypot(*c); ch = (c[0]/cn,c[1]/cn); epsc = cn*cn/2
    r = math.sqrt(epsc/3) if y0 is None else math.sqrt(1-y0)
    x = [r*ch[0], r*ch[1]]
    h = 2e-4; lnaH = 0.0; lnz = 0.0; u = 0.0
    ks = [50*math.exp(0.3+0.5*j) for j in range(7)]              # k in units of the initial a|H|; every mode starts at kappa = 50
    modes = {}; res = {}
    def coeffs(x):
        eps = 3*(x[0]**2+x[1]**2); dls = 2*math.sqrt(3)*x[0]
        return eps, dls
    u_end = math.log(ks[-1]*100)/2 + 1.0
    while u < u_end:
        eps, dls = coeffs(x)
        for k in ks:                                              # start a mode when kappa = 50
            if k not in modes and k/math.exp(lnaH) <= 50:
                kap = k/math.exp(lnaH); sig = cmath.exp(-lnz)/math.sqrt(2*k)
                modes[k] = [sig, (-1j*kap - (-1+dls))*sig]         # sigma_u = (-i kappa - z_u/z) sigma, z_u/z = -1 + dlns/dN
        def f(sig,v,x_,lnaH_,k):
            e_,d_ = coeffs(x_); kap = k/math.exp(lnaH_)
            return v, -(e_-3+2*d_)*v - kap*kap*sig
        x2 = step_bg(x,c,-h/2); x3 = step_bg(x,c,-h)
        e2,_ = coeffs(x2); la2 = lnaH + (eps-1)*h/2; la3 = lnaH + (eps-1)*h/2 + (e2-1)*h/2
        for k,(sig,v) in modes.items():
            a1,b1 = f(sig,v,x,lnaH,k); a2,b2 = f(sig+h*a1/2,v+h*b1/2,x2,la2,k)
            a3,b3 = f(sig+h*a2/2,v+h*b2/2,x2,la2,k); a4,b4 = f(sig+h*a3,v+h*b3,x3,la3,k)
            modes[k] = [sig+h*(a1+2*a2+2*a3+a4)/6, v+h*(b1+2*b2+2*b3+b4)/6]
        _,d2 = coeffs(x2); lnz += (-1 + d2)*h                    # ln z = ln a - ln s: d/du = -1 + dlns/dN
        lnaH = la3; x = x3; u += h
    pts = [(math.log(k), math.log(k**3*abs(modes[k][0])**2)) for k in ks]
    n_ = len(pts); mx = sum(p[0] for p in pts)/n_; my = sum(p[1] for p in pts)/n_
    slope = sum((p[0]-mx)*(p[1]-my) for p in pts)/sum((p[0]-mx)**2 for p in pts)
    return 1+slope, 3*(x[0]**2+x[1]**2)-3
P("2. spectral index of the S-axion, mode equation integrated for seven wavenumbers")
ncrit = lambda ns: (4-ns)/2
cases = [("fixed point, (3/2,3/2) limit check: n=1.5168, m=1.4503 (series corner), scaling solution", 1.5168,1.4503,None),
         ("exact (3/2,3/2), running amplitude, V/3H^2 = -0.002 at start", 1.5,1.5,-0.002),
         ("exact (3/2,3/2), running amplitude, V/3H^2 = -0.01 at start", 1.5,1.5,-0.01),
         ("on the critical circle, n=1.5175, m=sqrt(3(3-n^2)), V/3H^2 = -0.002", 1.5175,math.sqrt(3*(3-1.5175**2)),-0.002)]
for lab,n,m,y0 in cases:
    ns,de = ns_numeric(n,m,y0)
    epsc = n*n+m*m/3
    pred = 3 + (2 - 4*n)/(epsc-1) if y0 is None else 4 - 2*n + (2*n/3 - 0.5)*(-3*y0)
    P("   %-88s n_s = %.4f   (formula %.4f)   eps-3 at the end = %+.4f" % (lab, ns, pred, de))
P("   formulas: scaling solution n_s = 3 + (2-4n)/(eps-1); critical circle with running amplitude n_s = 4 - 2n + (2n/3 - 1/2)(eps-3), with eps-3 at the start of the run")
P("   n needed for n_s = 0.965 on the critical circle: n = %.4f, m = %.4f" % (ncrit(0.965), math.sqrt(3*(3-ncrit(0.965)**2))))
open(__file__.replace(".py","_cikti.txt"),"w").write("\n".join(out)+"\n")
