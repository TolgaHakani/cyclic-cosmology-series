"""Two-time inverse problem. Mode amplitudes are normalized by the known response."""
import csv,math
import numpy as np
from itertools import groupby
def save(name,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
def recover(x,y):
    # y=(measured response)^(-2). Absolute two-mode calibration.
    u=(y[:2]-1)/x[:2]
    B=(u[1]-u[0])/(x[1]-x[0]); A=u[0]-x[0]*B
    disc=A*A-4*B
    err=(1+A*x[2]+B*x[2]**2)/y[2]-1
    if disc<0 or A<=0 or B<0:return A,B,disc,err,None,None
    L=(A+math.sqrt(disc))/2
    return A,B,disc,err,1/math.sqrt(L),math.sqrt(B/L)
def responses(x,b,s):
    return ((1+x/b**2)*(1+x*s**2))**(-.5)
def main():
    rows=[];noisy=[];fit={}
    data=csv.DictReader(open('input80.csv'))
    for (r,b,s),group in groupby(data,lambda row:(int(row['r']),float(row['beta']),float(row['width']))):
        v=list(group)
        assert [int(t['mode']) for t in v]==[0,1,2,3]
        x=np.square([float(t['freq']) for t in v])
        R=np.array([float(t['pulse'])/float(t['weight']) for t in v])
        assert np.max(abs(R-[float(t['amp']) for t in v]))<1e-12
        Q=responses(x,b,s); A,B,D,err,bb,ss=recover(x,1/R**2)
        a0,b0,d0,e0,_,_=recover(x,1/Q**2)
        assert abs(a0/(s*s+1/b**2)-1)<1e-10 and abs(b0-(s/b)**2)<1e-9 and abs(e0)<1e-10
        if r==1:fit[b,s]=(A,B)
        aa,bb0=fit[b,s]
        across=max(abs((1+aa*x+bb0*x*x)*R**2-1))
        err3=(1+A*x[3]+B*x[3]**2)*R[3]**2-1
        rows.append(dict(check3=err3,across=across,r=r,beta=b,s=s,x1=x[1],x2=x[2],R0=R[0],R1=R[1],R2=R[2],A=A,B=B,disc=D,holdout=err,beta_fit=bb,s_fit=ss,pulse_ratio=float(v[1]['pulse'])/float(v[0]['pulse'])))
        if r==1 and b==.1:
            for delta in [-.01,-.001,0,.001,.01]:
                q=Q.copy();q[1]*=1+delta
                a,bq,d,e,beta,sw=recover(x,1/q**2)
                noisy.append(dict(s=s,delta=delta,A=a,B=bq,disc=d,holdout=e,beta_fit=beta,s_fit=sw))
    assert len(rows)==24
    save('inverse',rows);save('perturb',noisy)
if __name__=='__main__':main()
