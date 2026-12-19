from geometry import *
from expansion import F,terms,data
rows=[]
for d in csv.DictReader((OUT/'geometry.csv').open()):
    r,D,I,l0=map(float,[d[k] for k in ['r','D','I','lambda0']])
    b=lambda u:np.cosh(u)+r*np.sinh(u)
    p=lambda u:(np.sinh(u)+r*np.cosh(u))/b(u)
    def mode(l):
        return ivp(lambda u,y:(y[1],(2-l)*y[0]-p(u)*y[1],b(u)**-3),D,[1,-l/100,0],dense_output=True)
    def res(l):
        a,v,_=mode(l).y[:,-1]
        return v-l*a/100
    grid=np.linspace(2,2+2*pi*pi/D**2,81)
    j=next(i for i in range(1,len(grid)) if res(grid[i])>0)
    l=brentq(res,grid[j-1],grid[j])
    m0=mode(l0).sol
    m=mode(l).sol
    u=np.linspace(0,D,1001)
    assert np.count_nonzero(np.diff(np.sign(m(u)[0])))==1
    def integ(fn):return quad(fn,0,D,epsabs=2e-12,epsrel=1e-12)[0]
    def norm(y,z):return integ(lambda u:b(u)*(y(u)[0]*z(u)[0]+y(u)[1]*z(u)[1]/2))
    J=norm(m,m)
    orth=norm(m,m0)/sqrt(J*norm(m0,m0))
    def projection(y):
        def term(u):
            f,v,i=y(u)
            return f/b(u)+b(u)**2*i*(2*p(u)*f+v)
        return abs(integ(term)-I*y(D)[0]/w**2)
    def boundary(y,l):
        vals=[]
        for u,sign in [(0,1),(D,-1)]:
            f,v,_=y(u)
            vals.extend([abs(v+sign*l*f/100),abs(-l*f-sign*100*v)])
        return max(vals)
    bc=max(boundary(m,l),boundary(m0,l0))
    err=max(projection(m),projection(m0))
    assert abs(orth)<1e-9 and bc<1e-7 and err<1e-9
    h=.01/sqrt(l)
    g=.1*sqrt(l0/l)
    a,c=data(h)
    q,v=F(h,g)
    E=sum(float(abs(co))*h**i*g**j*min(1/g,1/((i-1)*1.5*h) if i>1 else 1/g) for (i,j,k),co in terms)
    bound=np.exp(h/4)*(np.hypot(a-q,c-v)+E)
    U=abs(I*m(D)[0]/(w*w*J))*h*h
    rows.append(dict(r=r,m1=sqrt(l),gamma1=g,U1=U,relative_bound=bound,A1_bound=bound*U,orth=orth,bc=bc,projection=err))
write('tower.csv',rows)
