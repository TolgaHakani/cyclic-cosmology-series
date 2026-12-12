"""5B: KMA ile uyumlu fiziksel cozumun var oldugu en buyuk h, ve ayna-bos cozumun kapali bicimi."""
import json, numpy as np
import importlib.util, sys
spec = importlib.util.spec_from_file_location('bk', 'bulk.py')
src = open('bulk.py').read().split("OUT = {}")[0]; ns = {}; exec(src, ns); kur = ns['kur']
def var(h):
    for mu in np.linspace(0.05, 0.6, 221):
        r = kur(mu, h)
        if r and r['am'] > 0 and r['ap'] > 0 and r['oran'] < 0.045: return True
    return False
lo, hi = 0.1, 0.2
for _ in range(10):
    m = (lo+hi)/2; lo, hi = (m, hi) if var(m) else (lo, m)
print(f'KMA uyumlu 5B cozum icin h_max ~ {lo:.4f}  ->  c*l < {2*np.sqrt(lo):.3f}')
# ayna-bos cozum: negatif brane kirilmadan gecer, bulk kutlesi degismez
rows = []
for h in (1e-4, 1e-3, 0.01, 0.05, 0.1, lo):
    f = 1/(4*h) - 1; ap = np.sqrt(f)*np.sinh(3*np.arcsinh(1/np.sqrt(f)))
    rows.append(dict(h=h, ap=ap, q=(ap+1)/2, g=(ap-1)/2))
    print(f'  h={h:.4f}: ayna bos -> a+\' = {ap:.4f} (4B limiti 3), q = {(ap+1)/2:.4f}, g = {(ap-1)/2:.4f}')
json.dump(dict(h_max=lo, ayna_bos=rows), open('bulk_esik.json', 'w'), indent=1)
