from expansion import *
rows=[]
for d in csv.DictReader((OUT/'geometry.csv').open()):
    h=.01/sqrt(float(d['lambda0']))
    a,b=data(h)
    lim=float(d['threshold'])
    def bound(g):
        q,v=F(h,g)
        norm=hypot(a-q,b-v)
        E=sum(float(abs(c))*h**i*g**j*min(1/g,1/((i-1)*1.5*h) if i>1 else 1/g) for (i,j,k),c in terms)
        return norm, E,exp(-h/4)*norm-E*exp(h/4),exp(h/4)*(norm+E)
    roots=[brentq(lambda g:bound(g)[j]-lim,.9*lim,1.1*lim,xtol=1e-17) for j in [3,0,2]]
    rows.append(dict(r=d['r'],flat=lim/sqrt(1-lim**2),below_test=roots[0],estimate=roots[1],above_test=roots[2],residual=bound(roots[1])[1],rest_limit=hypot(1-a,1.5*h-b),track_limit=hypot(1-a,-1.5*h-b)))
    print(rows[-1])
write('slow.csv',rows)
# Uniform sufficient interval, triangle inequality for nonconstant terms.
for row in rows:
    h=.01/sqrt(float(next(d for d in list(csv.DictReader((OUT/'geometry.csv').open())) if d['r']==row['r'])['lambda0']))
    a,b=data(h)
    lo=.99*row['flat']
    def major(poly,base):
        terms1=s.Poly(poly.subs(R,0),G)
        return abs(base-float(terms1.nth(0).subs(H,h)))+sum(abs(float(terms1.nth(i).subs(H,h)))*lo**i for i in range(1,terms1.degree()+1))
    rem=sum(float(abs(c))*h**i*(lo**j/((i-1)*1.5*h) if i>1 else lo**(j-1)) for (i,j,k),c in terms)
    upper=exp(h/4)*(rem+hypot(major(p,a),major(derivative(p),b)))
    assert upper<row['flat']/sqrt(1+row['flat']**2)
    row.update(safe_gamma=lo,safe_upper=upper)
write('slow.csv',rows)
