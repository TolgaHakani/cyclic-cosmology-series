"""Separate the indicated time, elapsed time, and a change of rate.
The manual jump is instantaneous. All rates away from it are unchanged.
"""
from scales import ds,save
import numpy as np
def main():
    # Start at 03:00. At elapsed hour 4 move only the display back by one hour.
    stamps=[]
    for t in [0,1,2,3,4,5,6,7,8]:
        ca=3+t; cb=ca-int(t>=4)
        stamps.append([t,ca,cb,ca-cb,1,1,'manual_jump' if t==4 else 'none'])
    save('dial','elapsed_h reference_h adjusted_h offset_h rate_before rate_after event',stamps)
    def disp(t):return 3+t-int(t>=4)
    windows=[]
    for a,b in [(0,3),(3,4),(3,5),(4,5),(5,7),(4,8)]:
        naive=(disp(b)-disp(a))/(b-a)
        corrected=(disp(b)-disp(a)+int(a<4<=b))/(b-a)
        assert corrected==1
        windows.append([a,b,b-a,disp(b)-disp(a),naive,corrected])
    save('windows','start_h end_h elapsed_h displayed_change_h naive_rate corrected_rate',windows)
    # Additional phase-clock control, no random resets or velocity changes.
    # Exact equally weighted +/- pairs make odd cross terms cancel.
    q=.8
    N=32768
    u=2*np.pi*((np.arange(N)+.5)/N-.5)
    om=2*np.arctan((1-q)/(1+q)*np.tan(u/2))
    shift=np.pi/6
    rows=[]
    for d in ds:
        g=16
        for event,when in [('none',np.inf),('middle',d+8),('first',1)]:
            def phi(t):return om*t-shift*int(t>=when)
            L=phi(d)-phi(0)
            M=phi(2*d+g)-phi(d+g)
            D=.5*np.mean(np.sin(L)*np.sin(M))
            B=.5*np.mean(np.cos(L)*np.cos(M))
            baseD=(1-q**(2*d))/4
            baseB=(1+q**(2*d))/4
            factor=np.cos(shift) if event=='first' else 1.
            assert max(abs(D-factor*baseD),abs(B-factor*baseB))<1e-12
            rows.append([d,g,event,baseD,D,D/baseD,baseB,B,B/baseB,factor])
    save('dial_phase','d g move D_ref D_observed ratio_D B_ref B_observed ratio_B prediction',rows)
    print('Clock-only control: fixed rates. All 12 phase-window checks passed.')
if __name__=='__main__':main()
