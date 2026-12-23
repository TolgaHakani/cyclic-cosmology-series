"""Extract homogeneous rest data for a freely evolved angular grid from H96 IX."""
from pathlib import Path
import os,sys
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
sys.dont_write_bytecode=True
root=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(root/'h96d_balance'))
from balance import Ground,np
here=Path(__file__).resolve().parent
for tag,N,n in [('k32',150,384),('k32fine',196,512)]:
 b=Ground(s=.5,k=32,N=N,n=n)
 y=np.load(root/'h96f_32/audit'/(tag+'.npz'))['Y24'][0]
 assert max(abs(y[33:]))==0
 q=b.q+y[1:33]
 *_,J,r,L,K,H,v=b.props(y)
 par=np.array([r,L,K,b.T,b.a*np.exp(y[0])])
 print(tag,par)
 np.savez(here/(tag+'.npz'),coeff=b.f.m.U@q,params=par)

