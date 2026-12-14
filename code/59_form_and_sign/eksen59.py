# eksen59.py -- axion dependence of a monomial F-term potential, K = -ln(S+Sb) - 3 ln(T+Tb), W = S^p T^q
# V/e^G = 1 + (n^2-1) x + ((m^2-9)/3) y,  x = s^2/|S|^2, y = t^2/|T|^2,  n = 1-2p, m = 3-2q
import sympy as sp, random
S,Sb,T,Tb=sp.symbols('S Sb T Tb')
X=S+Sb;Y=T+Tb;K=-sp.log(X)-3*sp.log(Y)
def ratio(n,m,sg,ta):
    p=(1-n)/2;q=(3-m)/2
    W=S**p*T**q;Wb=Sb**p*Tb**q
    DS=sp.diff(W,S)+sp.diff(K,S)*W;DSb=sp.diff(Wb,Sb)+sp.diff(K,Sb)*Wb
    DT=sp.diff(W,T)+sp.diff(K,T)*W;DTb=sp.diff(Wb,Tb)+sp.diff(K,Tb)*Wb
    V=(X**2*DS*DSb+Y**2/3*DT*DTb-3*W*Wb)/(W*Wb)
    return complex(sp.N(V.subs({S:1+sp.I*sg,Sb:1-sp.I*sg,T:1+sp.I*ta,Tb:1-sp.I*ta}))).real
random.seed(59)
for _ in range(5):
    n=random.uniform(0.5,2.5);m=random.uniform(0.5,4);sg=random.uniform(0,2);ta=random.uniform(0,2)
    x=1/(1+sg**2);y=1/(1+ta**2)
    print("n=%.3f m=%.3f  numeric=%+.8f  formula=%+.8f"%(n,m,ratio(n,m,sg,ta),1+(n*n-1)*x+(m*m-9)/3*y))
