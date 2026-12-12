import numpy as np
from multiprocessing import Pool
from modlar import spektrum, uydur
EPS = 0.01
def one(om):
    b = 1-0.75*EPS; w = 2*om/b
    per = 2*np.pi/w; span = max(6.0, 5*per)
    n = int(30*span/per)+80
    L = np.linspace(4, 4+span, n)
    P = spektrum(L, EPS, om, 0.4)
    r = uydur(L, P, w)
    return om, w, r['A']/(3*EPS/(4*om*b)), r['w'], r['rms']
if __name__ == '__main__':
    oms = np.array([0.05,0.1,0.15,0.25,0.35,0.5,0.7,1.0,1.4,2.0,2.8,4.0,5.5,7.5,10.0,14.0])
    with Pool(2) as p: R = np.array(p.map(one, oms))
    np.save('transfer.npy', R)
    for om,W,T,wf,rms in R: print(f"om={om:6.3f} Omega={W:7.3f} T={T:.4f} T*sqrt(Om)={T*np.sqrt(W):.4f} wfit={wf:.3f} rms={rms:.1e}")
