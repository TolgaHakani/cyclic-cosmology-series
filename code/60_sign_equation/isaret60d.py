# isaret60d.py -- is the reflection dressed with (-1)^f_L a consistent Z2 orbifold of type 0B on T6?
#
# Untwisted sector with h inserted, h = R x (sign x_O on the O8 class), NS-NS part (the RR part vanishes identically,
# because the reflected Ramond zero modes give theta_1 = 0):
#   W(tau) = (1/(tau2 |eta|^4)) |2 eta/theta2|^6 [ x_O |O2O6 - V2V6|^2 + |V2O6 - O2V6|^2 ]
# with O2O6 - V2V6 = th3 th4 (th3^2 + th4^2)/(2 eta^4),  V2O6 - O2V6 = th3 th4 (th4^2 - th3^2)/(2 eta^4).
# Twisted sector: Z10(tau) = W(-1/tau); twisted sector with h inserted: Z11(tau) = Z10(tau+1).
# A Z2 orbifold needs Z10(tau+2) = Z10(tau) (level matching) and Z11(-1/tau) = Z11(tau).
import cmath, math
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
def th(tau):
    e = lambda x: cmath.exp(1j*math.pi*tau*x)
    N = range(-60,61)
    th2 = sum(e((n+0.5)**2) for n in N); th3 = sum(e(n*n) for n in N); th4 = sum((-1)**n*e(n*n) for n in N)
    eta = cmath.exp(1j*math.pi*tau/12)
    for n in range(1,400): eta *= (1-cmath.exp(2j*math.pi*tau*n))
    return th2,th3,th4,eta
def W(tau,xO):
    th2,th3,th4,eta = th(tau)
    a = th3*th4*(th3**2+th4**2)/(2*eta**4); b = th3*th4*(th4**2-th3**2)/(2*eta**4)
    return (xO*abs(a)**2 + abs(b)**2)*abs(2*eta/th2)**6/(tau.imag*abs(eta)**4)
Z10 = lambda tau,xO: W(-1/tau,xO)
Z11 = lambda tau,xO: Z10(tau+1,xO)
pts = [0.13+0.9j, -0.31+1.2j, 0.42+0.75j]
P("sanity: theta identity th3^4 - th4^4 - th2^4 = 0:", "%.1e" % max(abs(th(t)[1]**4-th(t)[2]**4-th(t)[0]**4) for t in pts))
for name,xO in (("h = R or R(-1)^F_L         (x_O = +1)",1), ("h = R(-1)^f_L or R(-1)^(F_L+f_L)  (x_O = -1)",-1)):
    P(name)
    for t in pts:
        r1 = W(t+1,xO)/W(t,xO); r2 = Z10(t+2,xO)/Z10(t,xO); r3 = Z11(-1/t,xO)/Z11(t,xO)
        P("   tau=%-14s W(tau+1)/W(tau)=%+.6f   Z10(tau+2)/Z10(tau)=%+.6f   Z11(-1/tau)/Z11(tau)=%+.6f" % (t,r1.real,r2.real,r3.real))
# spins in the twisted sector: leading terms of Z10 behave as q^a qbar^b; read a-b from the phase under tau -> tau+1 applied twice
P("reading: Z10(tau+2) = -Z10(tau) means every twisted state has L0 - L0bar in 1/4 + Z/2: no level-matched states,")
P("         the Z2 cannot be gauged (anomalous).  x_O = -1 is forced by the factor (-1)^f_L, whatever the Ramond signs.")
# analytic form (pointed out by Astra/ChatGPT): the x_O = -1 block is proportional, after S, to -4 Re(th3^2 conj(th2^2)) times
# modular-invariant absolute values; th3(tau+2) = th3(tau), th2(tau+2) = i th2(tau), so th2^2 -> -th2^2 and Z10(tau+2) = -Z10(tau).
P("analytic check: Re(th3^2 conj(th2^2)) changes sign under tau -> tau+2:",
  all(abs((th(t+2)[1]**2*(th(t+2)[0]**2).conjugate()).real + (th(t)[1]**2*(th(t)[0]**2).conjugate()).real) < 1e-9*abs(th(t)[1]**2*th(t)[0]**2) for t in pts))
open(__file__.replace(".py","_cikti.txt"),"w").write("\n".join(out)+"\n")
