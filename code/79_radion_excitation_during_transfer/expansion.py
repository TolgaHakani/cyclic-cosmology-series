"""Slow endpoint expansion with conservative residual bound in the projected model."""
import sympy as s
from response import data,OUT,write,csv,hypot,sqrt,exp
from scipy.optimize import brentq
H,G,R=s.symbols('H G R')
def derivative(f):
    return s.expand(-(3+R)*H**2*f.diff(H)/2+(1-R)*(G-H*R)*f.diff(R)-(G+3*H/2)*f)
def step(f):
    return s.expand(-derivative(derivative(f))-3*H**2*R*f/4)
f=s.S.One
p=f
for _ in range(4):
    f=step(f)
    p+=f
F=s.lambdify((H,G),(p.subs(R,0),derivative(p).subs(R,0)),'math')
terms=s.Poly(step(f),H,G,R).terms()
