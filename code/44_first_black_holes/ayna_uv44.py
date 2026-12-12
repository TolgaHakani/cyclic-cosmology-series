"""Makale 44 surum 2 / Paper 44 version 2 — ayna pozitif gerilimli (UV) branda.
Makale 45 (H45, doi:10.5281/zenodo.24969486) aynayi pozitif gerilimli brana yerlestirir. Makale 44'un
paylasilan ufuk muhasebesi (Lin; G_a = a^2 G, M_a = M/a, dT_a = a dt) a'nin her degeri icin gecerlidir;
ayna icin a = w yerine a = 1/w alinir. Kendi Eddington hizinin s kesriyle yigan ayna, bizim Eddington
buyume hizimiza f = a^3 s = s / w^3 ekler.
H45'te w'nin alt siniri yoktur; ust sinir Standart Model kopyasi ayna icin w < 0.347 (2026, C = 7.40).
Cikti: ayna_uv44_cikti.txt
"""
import sys
sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from super_eddington import G_req, OBJ

out = []
p = out.append
p("Ayna katkisi f = s / w^3 (s = 1: aynanin kendi Eddington hizi)")
for w in (0.15, 0.21, 0.25, 0.30, 0.347):
    p(f"  w={w:<6} f(s=1) = {1/w**3:7.1f}")
p("\nBosluk k - 1'i (bizim sektor Eddington'da, k = 1) aynanin tek basina kapatmasi icin gereken s = (k - 1) w^3")
for name, z, M in OBJ:
    for seed, Ms, zs in (("100 Msun z=25", 100.0, 25.0), ("1e5 Msun z=20", 1e5, 20.0)):
        k = G_req(z, M, Ms, zs)/9
        if k <= 1:
            p(f"  {name:11s} {seed:14s}: k = {k:.2f} <= 1, bosluk yok"); continue
        p(f"  {name:11s} {seed:14s}: k = {k:.2f};  s = " + ", ".join(f"{(k-1)*w**3:.4f} (w={w})" for w in (0.21, 0.30, 0.347)))
open("ayna_uv44_cikti.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
