"""Alan denklemlerine farklı bir ağda doğrudan geri koyma ve açı frekansı."""
import numpy as np
import harmonik as h
from dinamik_tarama import write, shootN, so, fl
def reindex(x,n,m):
    y=np.zeros(5*m+5)
    for j in range(3):
        y[j*(m+1):j*(m+1)+n+1]=x[j*(n+1):(j+1)*(n+1)]
    y[3*m+3:3*m+3+n-1]=x[3*n+3:4*n+2]
    y[4*m+2:4*m+2+n]=x[4*n+2:5*n+2]
    return y
if __name__=='__main__':
    aout=[];errs=[]
    for n,r,kr,order in [(26,.060,10,5),(32,.040,10,5),(36,.065,10,5),(28,.03,2,3),(28,.03,30,3),(28,.008,800,5),(32,.009,800,5)]:
        os,a,pa,C=h.advance(n,kr,r,order,checks=False)
        L=os[0];f=os[2]/(2*L)
        sig=np.array([1+0*np.arange(n+1),(-1.)**np.arange(n+1)])
        poles=f-sig@C[2,0][:n+1]-(sig@h.E1[:n+1])**2/4
        aout.append([n,kr,r,order,f,(os[4]/(2*L)-.5*f**2) if order>3 else '',*poles,*pa[2],*(pa[4] if order>3 else ['','',''])])
        m=n+7;h.setup(m,kr);h.t=(np.arange(33)+.187)[:,None]*2*np.pi/33
        forms={key:h.form(reindex(v,n,m),key[1]) for key,v in C.items()}
        for alpha in ([.04,.02,.01,.005,.001] if kr<=30 else [.004,.002,.001,.0005]):
            Z=sum(alpha**j*val for (j,i),val in forms.items())
            par=sum(alpha**j*val for j,val in pa.items())
            m2=sum(alpha**j*val for j,val in os.items())
            residual=np.max(abs(h.eq(Z,par,m2)),axis=(1,2))
            errs.append([n,kr,order,alpha,*residual,max(residual),2*np.pi/np.sqrt(m2)])
    write('harmonik_sonuc','N K_over_mu radius order freq2 freq4 north2 south2 K2 cw2 Lambda2 K4 cw4 Lambda4',aout)
    write('harmonik_hata','N K_over_mu order alpha tt ext chi phi tchi_reduced sigma max period',errs)
    for row in aout:print(row)
    def detp(k,l):
        return np.linalg.det(fl(shootN(1,k),l)[1]+np.eye(4))
    table=[]
    for l,k in [(58,812.6),(59,785.7)]:
        lo=so.brentq(lambda r:detp(r,l),k-1.,k)
        hi=so.brentq(lambda r:detp(r,l),k,k+1.)
        p=shootN(1,k)
        table.append([l,lo,k,hi,fl(p,l)[0],fl(p,l,method='Radau',tol=2e-10,indep=True)[0]])
    write('yakinbant','ell lower sample upper gain radau',table)

