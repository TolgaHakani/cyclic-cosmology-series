"""At the symmetric initial slice test differentiated mean work and momentum.
Usage: python3 start.py IX_DIRECTORY DENSITY_DIRECTORY (after freedom.py).
"""
import sys, os, csv
from pathlib import Path
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
sys.dont_write_bytecode=True
ix, density = [Path(arg).resolve() for arg in sys.argv[1:]]
sys.path.insert(0,str(ix/'h96d_balance'))
from balance import Ground,np
from scipy.special import roots_legendre
from ellipsoid import geom
with (density/'freedom.csv').open() as f:
    records = {r['run']:r for r in csv.DictReader(f) if int(r['tau'])==0}
rows=[]
for tag,degree,n in [('k32',150,384),('k32fine',196,512)]:
    model=Ground(s=.5,k=32,N=degree,n=n)
    m=model.f.m
    y=np.load(ix/'h96f_32/audit'/(tag+'.npz'))['Y24'][0]
    assert np.max(abs(y[33:]))==0
    U,grad,gam,G,_,_,J,r,L,curv,H,v=model.props(y)
    acc=model.rhs(0,y)[34:]
    assert np.max(abs(G@acc+grad+r*model.g+L*model.l))<1.e-15
    q=model.q+y[1:33]
    p,dp,ddp,u,du,nu,dnu,ddnu,X,dX=m.H@q
    pt,dpt,_,ut,_,nut,dnut,_,Xt,_=m.H@acc
    f=np.arccos(m.z)+X/m.L
    df=(1+dX-X*m.Lchi/m.L**2)/m.L
    F,Js=geom(np.cos(f),8.,.2)[4:8:3]
    B=F*Js**2
    sigma=B*df*Xt/m.L
    geometric=-3*dpt-dnut+(3*ut+nut)*(m.A+dp)+(ut-nut)*(m.D+dnu)
    dD=geometric-sigma
    norm=lambda v:np.sqrt(m.w@(v*v))
    # Integrate from z=-1, matching freedom.py.
    z,wz=roots_legendre(n)
    V=np.polynomial.legendre.legvander(z,n)
    ints=np.empty((n,n));ints[:,0]=z+1
    ints[:,1:]=(V[:,2:]-V[:,:-2])/(2*np.arange(1,n)+1)
    I=ints@((np.arange(n)+.5)[:,None]*V[:,:n].T*wz[None,:])
    A=(m.W*np.exp(p))**2
    nz=-(m.A+dp)*m.L/np.sqrt(1-z**2)
    op=m.H[0].T*m.w
    b=2*op@(1/A); ba=b@acc
    Y=np.load(density/('profiles_'+tag+'.npz'))['Y'][0]
    rec=records[tag]
    Yr=V[:,:97]@np.array([float(rec['c'+str(i)]) for i in range(97)])
    assert max(abs(m.w@Yr-r),abs(m.w@(Y-Yr)-L))<1.e-12
    constants=[]; err=[]; forces=[]
    for src,c,target in [(Yr,3,r*model.g),(Y-Yr,4,L*model.l)]:
        P0=-c*(I@(A*src*nz))/A
        C=(target@acc-m.w@((c*src+2*P0)*pt))/ba
        P=P0+C/A
        forces.append(op@(c*src+2*P))
        err.append(abs(forces[-1]@acc-target@acc));constants.append(C)
    totals=r*model.g+L*model.l
    row=dict(run=tag,b_dot_acc=ba,C_r=constants[0],C_L=constants[1],
             old_sum=float(rec['rC'])+float(rec['LC']),new_sum=sum(constants),
             force_rel=np.linalg.norm(sum(forces)-totals)/np.linalg.norm(totals),
             max_work_deriv_err=max(err),ddotp_span=np.ptp(pt),dD_rms=norm(dD),
             dsigma_rms=norm(sigma),ratio=norm(dD)/norm(sigma),
             dD_max=np.max(abs(dD)))
    print(row,flush=True)
    rows.append(row)
with Path(__file__).with_name('start.csv').open('w',newline='') as fp:
    writer=csv.DictWriter(fp,fieldnames=list(rows[0]))
    writer.writeheader();writer.writerows(rows)
