"""B1 ek: kutle taramasi (konformal skaler ve Dirac), q = 2 ve q = 2.5."""
import json, numpy as np
import b1_alanlar as B
ks = np.geomspace(0.5, 60, 16)
OUT = {}
for q in (2.0, 2.5):
    print(f'q = {q}  (oncu mertebe {((q-2)/(q+2))**2:.4f})')
    for m in (0.25, 1.0, 4.0, 12.0):
        row = {}
        for ad, f in [('konformal skaler', lambda k, sg: B.skaler(k, m, 1/6, sg, q)), ('Dirac', lambda k, sg: B.dirac(k, m, sg, q))]:
            E = {}
            for sg in (+1, -1):
                b = np.array([f(k, sg) for k in ks]); E[sg] = np.trapezoid(ks**2*b[:, 0]*b[:, 1], ks)
            row[ad] = E[-1]/E[+1]
        OUT[f'{q}_{m}'] = row
        print(f'  m={m:5.2f}: konformal skaler N-/N+ = {row["konformal skaler"]:.4f}   Dirac N-/N+ = {row["Dirac"]:.4f}')
json.dump(OUT, open('b1_kutle.json', 'w'), indent=1)
