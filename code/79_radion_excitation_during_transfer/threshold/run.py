import subprocess as sp, csv, math, concurrent.futures as cf
from scipy.integrate import quad
sp.run(['g++','-O3','-std=c++17','full.cpp','-o','full'],check=True)
def calc(arg):
    r,rate,step,end=arg
    lam,lim,est,safe=params[r]
    h=.01/math.sqrt(lam)
    p=1.5*h
    a,b=[quad(lambda z:math.exp(-z)*(-p*z)**i/(1+(p*z)**2),0,80,epsabs=1e-15,epsrel=2e-14)[0] for i in range(2)]
    return sp.check_output(['./full',*map(str,[h,[est,safe][rate],lim,a,b,step,end,str(r)+'_'+['estimate','safe'][rate]])],text=True)
params={}
with open('input.csv') as f:
 for r,*row in list(csv.reader(f))[1:]:params[int(r)]=list(map(float,row))
print("case,gamma,step,Gamma_t,H_over_m,comoving_error,matter_fraction,Arem_over_Qstar")
with cf.ThreadPoolExecutor(6) as pool:
 for line in pool.map(calc,[(r,j,s,e) for r in params for s,e in [(2,30),(1.5,32)] for j in range(2)]):
    print(line,end='',flush=True)
