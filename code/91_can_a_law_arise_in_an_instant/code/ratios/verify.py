"""Exploratory appendix. Compute the positive roots independently of the manuscript.
Python 3.12, standard library only. All probabilities are theoretical.
"""
from decimal import Decimal as D, getcontext
from itertools import product
getcontext().prec=52
one=D(1)
a=D('.10')
b=D('.15')
pi=D('3.14159265358979323846264338327950288419716939937510')
phi=(one+D(5).sqrt())/2
def survival(j,g):return (-g*j).exp()
def score(j,g):
    x=survival(j,g)
    return 2*x*(1-x)
def root(f):
    lo,hi=D('.00000001'),D('20')
    assert f(lo)<0<f(hi)
    for _ in range(155):
        mid=(hi+lo)/2
        if f(mid)<0: lo=mid
        else: hi=mid
    return (lo+hi)/2
def inverse(t):return (1+t).ln()/(1+1/t).ln()
def equal(x,y):assert abs(x-y)<D('1e-42'),(x,y)
print('Rate ratio  J*  survivor ratio  c*')
for r in (D('1.5'),D('2'),inverse(pi)):
    j=root(lambda t:score(t,a)-score(t,r*a))
    xa=survival(j,a);xb=survival(j,r*a)
    t=xa/xb
    equal(xa+xb,one)
    equal(inverse(t),r)
    if r==D('1.5'):equal(t**3,t+1)
    elif r==D(2):equal(t,phi)
    else:equal(t,pi)
    print(*(f'{u:.16f}' for u in (r,j,t,xb)))
print('Common label flip, margin relative to true margin')
u=D(14)/3
x=score(u,a); y=score(u,b)
for e in map(D,['0','.1','.5','.75']):
    obs=lambda q:e+(1-2*e)*q
    equal((obs(y)-obs(x))/(y-x),1-2*e)
    print(e,1-2*e)
d=D('.1')
j=root(lambda t:score(t,a)-(1-d)*score(t,b))
print('B-only loss: J*, observed crossing survivor ratio',j,((b-a)*j).exp())
print('X=V(A), Y=V(B), observed B, threshold, corrected B',x,y,(1-d)*y,1-x/y,(1-d)*y/(1-d))
assert (1-d)*y<x<y
# A true lower value, with a clean channel, can match the same numbers.
alternative=(x,(1-d)*y)
assert alternative[0]>alternative[1] and x<y
print('J loss goal (0 different/1 same) truth reported calibrated')
def best(pair,g):
    return 'AB'[int((1-2*g)*(pair[1]-pair[0])>0)]
total=[0,0,0]
for t,d,g in product((D(14)/3,D('7.5')),(D(0),D('.10')),(0,1)):
    actual=score(t,a),score(t,b)
    reported=actual[0],(1-d)*actual[1]
    corrected=reported[0],reported[1]/(1-d)
    truth=best(actual,g)
    obs=best(reported,g)
    cal=best(corrected,g)
    assert truth==cal
    print(f'{t:.8f}',d,g,truth,obs,cal)
    total[0]+=obs==truth
    total[1]+=cal==truth
    total[2]+=best((score(t,a),score(t,b)),g)==truth
assert total==[6,8,8]
print('Counts out of 8: raw, calibrated, direct model',*total)
