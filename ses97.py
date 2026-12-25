# ozgun fon muzigi: yavas akorlar, yumusak can sesleri, gecis esintileri
import numpy as np
from scipy.signal import butter,sosfilt,fftconvolve
from scipy.io import wavfile
R=48000;N=40*R;t=np.arange(N)/R;rg=np.random.default_rng(97);o=np.zeros((N,2))
f=lambda m:440*2**((m-69)/12)
def env(a,b,g,c):return np.clip((t-a)/g,0,1)**1.5*np.clip((b-t)/c,0,1)**1.5
ak=[(0,7.6,(38,50,57,62,65)),(6.2,14.2,(34,46,53,58,62)),(12.8,21.2,(41,48,53,57,64)),(19.8,28.4,(43,50,55,58,65)),(27,34.6,(36,48,55,60,64)),(33.2,40,(38,50,57,62,66))]
for a,b,ns in ak:
    e=env(a,b,1.8,1.9)
    for i,m in enumerate(ns):
        for d,pn in((-.0022,.25),(.0022,.75),(0,.5)):
            p=2*np.pi*f(m)*(1+d)*t+rg.uniform(0,6);w=np.sin(p)+.28*np.sin(2*p)*(.6+.4*np.sin(.7*t+i))+.10*np.sin(3*p);g=e*w*(.055 if i else .10);o[:,0]+=g*(1-pn);o[:,1]+=g*pn
for x,m in((.4,74),(2.2,77),(3.9,81),(6.7,82),(8.4,77),(10.6,74),(13.3,76),(15.2,81),(17.6,84),(20.3,79),(22.4,82),(25.1,77),(27.5,76),(29.6,79),(31.7,84),(33.7,78),(35.6,81),(37.2,86)):
    u=np.clip(t-x,0,None);e=(t>=x)*np.exp(-u*1.5)*(1-np.exp(-u*160));w=sum(q*np.sin(2*np.pi*f(m)*h*u)*np.exp(-u*(h-1)*.9) for h,q in((1,1),(2.01,.35),(3.02,.13)));p=rg.uniform(.25,.75);o[:,0]+=.06*e*w*(1-p);o[:,1]+=.06*e*w*p
for x in(6.6,13.2,20.2,27.4,33.6):
    for c in(0,1):
        n=sosfilt(butter(2,[500,5200],'band',fs=R,output='sos'),rg.normal(size=N));o[:,c]+=.018*n*np.exp(-((t-x)/.55)**2)
L=int(2.6*R);k=np.arange(L)/R
for c in(0,1):
    ir=rg.normal(size=L)*np.exp(-k*2.3);ir=sosfilt(butter(1,3800,'low',fs=R,output='sos'),ir);ir/=np.sqrt((ir**2).sum());o[:,c]=.72*o[:,c]+.42*fftconvolve(o[:,c],ir)[:N]
o*=np.clip(t/.5,0,1)[:,None]*np.clip((40-t)/2.2,0,1)[:,None];o=np.tanh(o/abs(o).max()*1.1);o*=.36/abs(o).max();wavfile.write('ses.wav',R,(o*32767).astype(np.int16));print('rms dB',20*np.log10(np.sqrt((o**2).mean())))
