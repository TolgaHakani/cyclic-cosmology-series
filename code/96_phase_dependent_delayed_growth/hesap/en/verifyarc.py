from pathlib import Path
import hashlib,zipfile,posixpath
def files():
 for n in 'Ilk Ikinci Ucuncu Dorduncu Besinci Altinci Yedinci Sekizinci Dokuzuncu'.split():
  yield next(f for a in ['Hesaplar','output','.'] for f in (Path(__file__).resolve().parent.parent/a).glob('H96_'+n+'_Hesap*.zip'))
if __name__=='__main__':
 for f in files():
  with zipfile.ZipFile(f) as z:
   m=[n for n in z.namelist() if n.upper().split('/')[-1].startswith('SHA256')];ok=0;bad=[]
   for manifest in m:
    for line in z.read(manifest).decode().strip().splitlines():
     if not line.strip():continue
     h,s=line.split(maxsplit=1)
     n=posixpath.normpath(posixpath.join(posixpath.dirname(manifest),s.lstrip('*')))
     if n in z.namelist() and hashlib.sha256(z.read(n)).hexdigest()==h:ok+=1
     else:bad.append(n)
   if not m or bad or not ok or z.testzip() is not None:
    raise ValueError((f.name, "Eksik liste veya farklı dosya",bad))
   print(f.name, "✓",ok,"SHA-256 kaydı doğrulandı.")
