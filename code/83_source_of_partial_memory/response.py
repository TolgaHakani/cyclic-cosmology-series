"""Analytic moments, monotone inverse, independent Fourier recursion."""
from tools83 import *
def root(w,target):
    if not (moments(w,0)[1]<target<moments(w,1)[1]): return ''
    l,u=0.,1.
    for _ in range(60):
        a=(l+u)/2
        if moments(w,a)[1]>target:u=a
        else:l=a
    return (l+u)/2
def fourier(w,r):
    # f[j,k] = E[partial_sum**j * exp(i*k*current_phase)].
    # Truncate on j+abs(k)<=4, which contains all inputs needed by (4,0).
    f={(0,0):1.0}
    for x in w:
        g={}
        for j in range(5):
            for k in range(j-4,5-j):
                value=0.
                for h in range(j+1):
                    for m in range(h+1):
                        t=k+2*m-h
                        eig=1 if t==0 else (r if t%2==0 else 0)
                        value+=math.comb(j,h)*(x/2)**h*math.comb(h,m)*eig*f.get((j-h,t),0)
                g[j,k]=value
        f=g
    return f[2,0],f[4,0]/f[2,0]**2
rows=[];check=[]
for n,w in groups():
    rows.append([n,sum(w),math.sqrt(moments(w,0)[0]),*(moments(w,r)[1] for r in (0,.5,.8,1)),root(w,3)])
    for r in [0.,.2,.5,.8,.95,1.]:
        v,k=moments(w,r)
        a,b=fourier(w,r)
        assert abs(v-a)<1e-10 and abs(k-b)<1e-11
        check.append([n,r,v,k,a,b])
save('moments','n sum_w rms K0 K05 K08 K1 r_at_3',rows)
save('fourier','n r V K V_recurrence K_recurrence',check)
