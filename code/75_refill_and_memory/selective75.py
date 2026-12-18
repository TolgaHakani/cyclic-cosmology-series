"""Selective withdrawal in Paper 75. Python 3, NumPy, SciPy.
Standalone check using piecewise integration of two compositions and their log contrast.
"""
from math import exp, sin, cos, pi, sqrt, log, atan, acos
import csv
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

def evolve(k, stages, method="DOP853"):
    # z contains F_a, F_b, log(D/D0), integrated q_+ / R, integrated m q_- / R
    z=np.array([0.6,0.4,0.,0.,0.])
    for u,v,rate in stages:
        def rhs(x,z):
            F=z[:2]
            den=1+(k-1)*F
            m=k/(den[0]*den[1])
            h=rate(x)
            hp,hm=max(h,0.),max(-h,0.)
            slope=hp*(.5-F)+hm*(F-k*F/den)
            return [*slope,-hp+hm*(1-m),hp,hm*m]
        sol=solve_ivp(rhs,(u,v),z,rtol=1e-12,atol=2e-14,method=method,max_step=(v-u)/32)
        assert sol.success and np.all((sol.y[:2]>=0)&(sol.y[:2]<=1))
        z=sol.y[:,-1]
    a,b,ld,K,I=z
    response=(a-b)/.2
    assert abs(response-exp(ld))<1e-11
    return a,b,response,exp(-K),I

def case(w):
    P=2*pi/w
    rate=lambda x:3+.5*w*cos(w*x)/(1+.5*sin(w*x))
    center=(pi+atan(3/w))/w
    edges=[0.,P]
    if w==8:
        edges[1:1]=[brentq(rate,0,center),brentq(rate,center,P)]
    stages=[(l,r,rate) for l,r in zip(edges,edges[1:])]
    peak=brentq(lambda x:rate(x)-4,0,P/2)
    trough=brentq(lambda x:rate(x)-4,P/2,P)
    R=lambda x:exp(-x)*(1+.5*sin(w*x))
    partial=R(peak)-1
    jump=R(peak+P)-R(trough)
    total=jump**2/(1-exp(-2*P))
    L=sqrt(1+w*w)/2-1
    bound=L*(4+2*w/(1+w*w))/2
    count=1+int(log(jump/.01)/P)
    assert total+partial**2<bound and (partial>jump)==(w==4)
    assert count+int(partial>=.01)==(3 if w==4 else 6)
    part_bound=exp(-4*peak)/R(peak)
    # R'=0 iff w*cos(w*x)-sin(w*x)=2. Check first peak analytically.
    analytical_peak=(acos(2/sqrt(1+w*w))-atan(1/w))/w
    independent_rhs=exp(-3*analytical_peak)/(1+sin(w*analytical_peak)/2)
    assert abs(peak-analytical_peak)<1e-11 and abs(part_bound-independent_rhs)<1e-11
    expected={4:(.204843,.396156),8:(.149469,.435861)}
    assert (round(peak,6),round(part_bound,6))==expected[w]
    print('first peak, partial-event RHS (13)',analytical_peak,independent_rhs)
    print('model',w,'partial, full, squares, bound, counts',partial,jump,total,bound,count,count+1)
    print('partial event bound, whole period bound',part_bound,exp(-3*P))
    return stages,exp(-3*P)

if __name__=='__main__':
    with open('selective75.csv','w',newline='') as out:
        tab=csv.writer(out)
        tab.writerow(['case','k','F_a_end','F_b_end','D_over_D0','exp_minus_K','integral_m_qminus_over_R','whole_interval_bound','event_only_rhs_13'])
        for w in (4,8,0):
            if w:
                stages,upper=case(w)
                # The first full rise ends after P. No complete event at P.
                event=1.
            else:
                stages=[(0.,.1,lambda x:-1.),(.1,.2,lambda x:5.)]
                upper=exp(-.4)
                event=exp(-.5)
            for k in (1.,3.,.3):
                values=evolve(k,stages)
                repeat=evolve(k,stages,'RK45')
                assert max(abs(a-b) for a,b in zip(values,repeat))<1e-10
                a,b,ratio,ref,I=values
                assert abs(ratio-upper*exp(-I))<1e-11
                assert ratio<=upper+1e-11
                if k==1 or w==4:
                    assert abs(ratio-ref)<1e-11
                else:
                    assert ratio>ref
                if w==0 and k!=1: assert ratio>event
                label={0:'two-stage',4:'A',8:'B'}[w]
                print(label,k,'ratio',ratio,'nonselective',ref,'whole bound',upper,'event RHS',event)
                tab.writerow([label,k,*values,upper,event])
    print('all checks passed')
