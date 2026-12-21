"""Thirty-second original instrumental cue. No external samples."""
import wave
import numpy as np
R=48000
N=30*R
x=np.zeros((N,2))
def note(t,m,v,pan=0,kind=0):
    n=int(t*R)
    s=np.arange(min(N-n,int(R*(6 if kind==0 else 3.7))))/R
    f=440*2**((m-69)/12)
    a=2*np.pi*s*f
    if kind==0:
        y=(np.sin(a)+.34*np.sin(a*1.002)+.17*np.sin(2*a+.4*np.sin(3*s))+.076*np.sin(3*a))*(1-np.exp(-s*3))*np.exp(-s*.64)
    else:
        y=(np.sin(a)+.36*np.sin(a*2.002)*np.exp(-2*s)+.12*np.sin(a*4.018)*np.exp(-4*s)+.045*np.sin(a*7.07)*np.exp(-8*s))*(1-np.exp(-s*120))*np.exp(-s*1.66)
    y*=np.clip((s[-1]-s)*3,0,1)
    x[n:n+len(s)]+=v*y[:,None]*np.sqrt(np.array([1-pan,1+pan]))
chords=[[38,45,53,60,64],[34,41,50,57,60],[41,48,55,57,64],[36,43,52,55,62],[34,41,53,57,62],[38,45,53,60,64]]
for i,ch in enumerate(chords):
    for j,m in enumerate(ch):
        note(i*5+j*.04,m,.092 if j<2 else .045,(j-2)*.25)
        if j<2:note(i*5+2.47+j*.03,m,.047,.17)
    if i<5:
        for j,k in enumerate([0,1,2,3,4,3,2,1]):
            note(5*i+.3125+j*.625,ch[k]+12,.045,-.39 if j%2 else .39,1)
for i,mel in enumerate([[69,72,76,74],[69,65,69,72],[72,76,79,81],[76,74,72,67],[65,69,72,76],[74,69,65,62]]):
    for j,n in enumerate(mel):note(i*5+[.06,1.31,2.55,3.18][j],n,[.115,.08,.086,.09][j],(.20 if j%2 else -.2),1)
for d,amp in [(0.313,.12),(.469,.09),(.64,.08),(.891,.055),(1.113,.047)]:
    k=int(d*R);x[k:]+=amp*x[:-k,::-1]
t=np.arange(N)/R
x*=np.minimum(1,t/.12)[:,None]*np.clip((30-t)/1.95,0,1)[:,None]**1.4
x=np.tanh(2.05*x);x*=.83/np.max(np.abs(x))
with wave.open('score92.wav','wb') as f:
    f.setparams((2,2,R,N,'NONE','NONE'));f.writeframes((32767*x).astype('<i2').tobytes())
