import numpy as np, sys
from multiprocessing import Pool
from modlar import spektrum, uydur
def one(args):
    eps, om = args
    w = 2*om/(1-0.75*eps)
    span = max(6.0, 4*2*np.pi/w)            # en az 4 tam salınım
    L = np.linspace(4, 4+span, int(40*span/ (2*np.pi/w))+60)
    P = spektrum(L, eps, om, 0.4)
    r = uydur(L, P, w)
    return eps, om, r['w'], r['A'], r['tilt'], r['rms']
if __name__ == '__main__':
    jobs = [(0.03, om) for om in (0.25,0.5,0.75,1.0,1.5,2.0,3.0,4.0,6.0,8.0)] + [(0.01,2.0),(0.1,2.0),(0.3,2.0),(0.1,0.5),(0.3,3.58)]
    with Pool(2) as p: R = p.map(one, jobs)
    np.save('tarama.npy', np.array(R))
    for e,o,w,A,t,rms in R:
        print(f"eps={e:<5} om={o:<5} w={w:.4f} (2om/b={2*o/(1-.75*e):.4f})  A={A:.5f}  A/naive={A/(3*e/(4*o)):.4f}  tilt={t:+.4f} (-1.5eps={-1.5*e:+.4f}) rms={rms:.1e}")
