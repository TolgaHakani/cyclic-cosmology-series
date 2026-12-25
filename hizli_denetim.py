"""Makaledeki sayıların kayıtlı veriden hızlı denetimi (birkaç dakika). / Quick check of the paper's numbers from the stored data."""
import subprocess,sys,re
from pathlib import Path
W=Path(__file__).resolve().parent
def kos(*a):
    r=subprocess.run([sys.executable,'-B',*a],cwd=W,capture_output=True,text=True);assert r.returncode==0,r.stderr[-1500:];return r.stdout
def den(ad,ok):print(('TAMAM ' if ok else 'HATA  ')+ad,flush=True);assert ok,ad
s=kos('04_rezonans.py');x=[float(v) for v in re.findall(r"en kucuk \(np\.float64\(([-0-9.e]+)\)",s)];den('Tablo 1 / Table 1 %s'%x,abs(x[0]-9.0025e-3)<1e-6 and abs(x[1]-2.6781e-3)<1e-6 and abs(x[2]-9.0939e-6)<1e-9 and abs(x[3]-1.23818e-5)<1e-9)
s=kos('04b_burulma_karsilastirma.py');den('Burulma / Twist 1.3015, 1.3034','1.3015' in s and '1.3034' in s)
s=kos('02b_enerji_isareti.py');den('Tek negatif enerjili kip / Single negative-energy mode','negatif enerjili kip [8]' in s)
s=kos('07_karsilastirma.py');e=[float(v) for l in s.split('\n') if l.startswith('B+') for v in re.search(r'kayma ([0-9.]+) ([0-9.]+)',l).groups()];den('Tam denklem - model / Full equations - model, max %.3f'%max(e),len(e)==32 and max(e)<=.066)
t={}
for l in open(W/'veri/kaos_taramasi.txt'):
    if l.startswith('SONUC'):
        a=l.split('|');h=a[0].split()
        if h[3]=='1':t.setdefault(float(h[1]),[]).extend(float(q) for q in a[1].split())
n={d:(sum(v<=8 for v in x),sum(8<v<=20 for v in x),sum(v>20 for v in x)) for d,x in sorted(t.items())};den('Kaos taramasi / Chaos scan %s'%n,n=={.05:(32,0,0),.1:(32,0,0),.15:(27,3,2),.2:(30,1,1),.3:(22,6,4),.4:(15,6,11)})
s=kos('11_kaos_taramasi.py','0.4','0','1','2e4');den('Kisa kaos kosusu calisti / Short chaos run works','SONUC' in s)
print('BUTUN DENETIMLER TAMAM / ALL CHECKS PASSED')
