from scipy.integrate import solve_ivp,quad
from scipy.special import jv,yv,jvp,yvp
import numpy as np, csv
from math import sqrt,exp,pi,hypot
def data(h):
    c=1.5*h
    return [quad(lambda u:exp(-u)*(-c*u)**j/(1+(c*u)**2),0,80,epsabs=2e-15,epsrel=1e-13)[0] for j in [0,1]]
def project(H):
    z=.5/H
    M=sqrt(pi*z/2)*np.array([[jv(.25,z),yv(.25,z)],[jvp(.25,z)+jv(.25,z)/(2*z),yvp(.25,z)+yv(.25,z)/(2*z)]])
    assert abs(np.linalg.det(M)-1)<1e-9
    return np.linalg.inv(M)
