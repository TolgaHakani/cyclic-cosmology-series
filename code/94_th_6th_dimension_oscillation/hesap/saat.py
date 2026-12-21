from kip import *
from scipy.optimize import brentq
def ratio(d,n,alt=False):
    m=tune(d)
    T=integral(lambda t:m.pro(t)[0]*m.e/(m.pro(t)[1]**4+m.r))
    l=solve(n,d,.2,alt)[0][0].real
    return T*np.sqrt(l)/(2*pi),T,2*pi/np.sqrt(l),m
def get(periods,n=32,alt=False):
    a,b=[(-.014,0),(.02,.032)][int(periods==4)]
    d=brentq(lambda dd:ratio(dd,n,alt)[0]-{1:1/3,4:4/9}[periods],a,b,xtol=2e-13)
    return d,*ratio(d,n,alt)
if __name__=='__main__':
    rows=[]
    for nu in [1,4]:
        for N,alt in [(16,False),(24,True),(32,False),(40,True)]:
            d,g,T,P,m=get(nu,N,alt)
            q={1:3,4:9}[nu];row=[nu,q,N,int(alt),d,m.r,m.e,m.j,T,P,q*g,q*m.turn]
            print(*row)
            rows.append(row)
    table('uyum','geomCycles orbitCycles N alternate delta r e j Tt Tgeom clock_turn phi_turn',rows)
