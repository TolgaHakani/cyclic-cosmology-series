from response import *
def solve(h,g,s,tol):
    def rhs(t,u):
        x,l,q,v=u
        P=(exp(-g*t)-g*s*exp(-t/s))/(1-g*s) if s else exp(-g*t)
        d=P/x**3
        return l*x,-2*l*l+h*h*d/2,v,d-q-3*l*v
    a,b=data(h)
    sol=solve_ivp(rhs,[0,32/g],[1,h,a,b-1.5*h*a],method='DOP853',rtol=tol,atol=tol*1e-4)
    assert sol.success
    x,l,q,v=sol.y[:,-1]
    return x**1.5*hypot(*(project(l)@[q,v+1.5*l*q]))
rows=[]
for d in csv.DictReader((OUT/'geometry.csv').open()):
    h=.01/sqrt(float(d['lambda0']))
    g=.1
    for s in [0,1,3,6,9]:
        A=solve(h,g,s,1e-12)
        B=solve(h,g,s,1e-10)
        if not s:base=A
        assert abs(B/A-1)<1e-7
        rows.append(dict(r=d['r'],gamma=g,s=s,A_U=A,relative=A/base,flat=1/sqrt(1+s*s),change=abs(B/A-1)))
write('smooth.csv',rows)
